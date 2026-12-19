"""Phase and group velocity maps of the fundamental and first higher Rayleigh mode of the 3-D model (model3d.py),
computed with Computer Programs in Seismology on every column; kept as maps_3d.npz so that the correlations of the
3-D model can be made without CPS.

    python mode_maps.py CPS_BIN [--cores 8]      -> maps_3d.npz

maps_3d.npz: x (km, the grid in x and in y, 0.2 km apart), freqs (Hz, model3d.FREQS), c and u [mode, freq, ix, iy]
(phase and group velocity, km/s, NaN where the mode does not exist); bg_c, bg_u, bg_ar [mode, freq] of the column
without structures.
"""

import argparse
import os
import time
from functools import partial
from multiprocessing import Pool

import model3d as D
import numpy as np

GRID_L, GRID_DX = 9.0, 0.2  # km: the maps cover both arrays and the structures


def _velocities(layers, cps_bin):
    return D.column_modes(layers, cps_bin)[:2]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("cps_bin", help="folder of the CPS programs (sprep96, sdisp96, sregn96, sdpder96)")
    ap.add_argument("--cores", type=int, default=os.cpu_count())
    a = ap.parse_args()
    t0 = time.time()
    x = np.arange(-GRID_L, GRID_L + GRID_DX / 2, GRID_DX)
    cols = [D.column_layers(p, q) for p in x for q in x]
    keys = [c.tobytes() for c in cols]
    uniq = dict(zip(keys, cols))
    print("%d columns, %d different" % (len(cols), len(uniq)), flush=True)
    with Pool(a.cores) as pool:
        res = dict(zip(uniq, pool.map(partial(_velocities, cps_bin=a.cps_bin), list(uniq.values()), chunksize=4)))
    c, u = np.stack([res[k] for k in keys], axis=-1).reshape(2, D.NMOD, D.FREQS.size, x.size, x.size)
    bg = D.column_layers(25.0, -25.0)  # far from every structure
    bg_c, bg_u, bg_ar = D.column_modes(bg, a.cps_bin)
    path = os.path.join(D.M.HERE, "maps_3d.npz")
    np.savez_compressed(
        path, x=x, freqs=D.FREQS, c=c.astype(np.float32), u=u.astype(np.float32), bg_c=bg_c, bg_u=bg_u, bg_ar=bg_ar
    )
    print("written %s (%.0f s)" % (path, time.time() - t0))


if __name__ == "__main__":
    main()
