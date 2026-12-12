"""Cores and memory of a step (Linux).

cores: auto takes 80 % of the CPUs the machine leaves idle, max(1, floor(0.8 x (CPUs - 1-minute load average))), so
that a shared machine keeps room for others; a number in the configuration is used as given.  Work that runs in
parallel is also limited so that its estimated memory stays within half of the available memory.
"""

import contextlib
import math
import os
import signal

CORE_FRACTION = 0.8
MEMORY_FRACTION = 0.5


def usable_cpus():
    n = os.cpu_count() or 1
    try:
        n = min(n, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        pass
    return n


def cores(value="auto"):
    """-> (number of cores, how it was chosen)."""
    if value != "auto":
        n = int(value)
        if n < 1:
            raise ValueError("cores must be auto or a positive number")
        return n, "as configured"
    cpus = usable_cpus()
    try:
        load = os.getloadavg()[0]
    except OSError:
        load = 0.0
    n = max(1, int(math.floor(CORE_FRACTION * (cpus - load))))
    return n, "auto: 80 %% of the idle CPUs (%d CPUs, load %.1f)" % (cpus, load)


def available_memory():
    """MemAvailable of /proc/meminfo in bytes (None when unknown)."""
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except OSError:
        pass
    return None


def parallel(n_tasks, n_cores, bytes_per_task=None):
    """How many tasks run at once: at most the cores and the tasks, and within MEMORY_FRACTION of the memory."""
    n = max(1, min(n_tasks, n_cores))
    mem = available_memory()
    if bytes_per_task and mem:
        n = max(1, min(n, int(MEMORY_FRACTION * mem // bytes_per_task)))
    return n


def limit_threads(n=1):
    """Worker processes: BLAS and OpenMP libraries use n threads each (the processes share the cores).  Through
    threadpoolctl: a forked worker has inherited the libraries already loaded, and they no longer read the environment
    (OPENBLAS_NUM_THREADS set in the worker left a matrix product on 26 of 40 cores).  Numba's thread count is set
    with numba.set_num_threads."""
    from threadpoolctl import threadpool_limits

    threadpool_limits(n)


def _worker_start(initializer, initargs):
    """A worker leaves interrupts to the main process, which stops the workers (processes)."""
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    if initializer is not None:
        initializer(*initargs)


@contextlib.contextmanager
def processes(n, initializer=None, initargs=()):
    """n worker processes (concurrent.futures).  A worker that dies (killed, out of memory) raises BrokenProcessPool
    in the main process, where multiprocessing.Pool waits for its task for ever; when the step stops (an error, an
    interrupt) the workers are stopped at once instead of finishing their tasks."""
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    from concurrent.futures.process import BrokenProcessPool

    ex = ProcessPoolExecutor(
        n, mp_context=multiprocessing.get_context("fork"), initializer=_worker_start, initargs=(initializer, initargs)
    )
    try:
        yield ex
    except BaseException as exc:
        for proc in list(ex._processes.values()):  # Python < 3.14 has no terminate_workers()
            proc.terminate()
        ex.shutdown(wait=False, cancel_futures=True)
        if isinstance(exc, BrokenProcessPool):
            raise RuntimeError(
                "a worker process died (killed by the system, often for lack of memory: run with fewer cores)"
            ) from exc
        raise
    ex.shutdown()
