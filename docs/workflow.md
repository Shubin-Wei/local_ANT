# Workflow

[中文](workflow.zh.md) | English

The diagram below summarises the full `lant` processing chain from continuous vertical-component records to a 3-D shear-velocity model and its checkerboard resolution test.

![local_ANT workflow](figures/workflow.svg)

Each step runs as a separate command (`lant clean`, `lant cc`, `lant disp`, `lant inv`, `lant lcurve`, `lant checker`) and writes its own folder under `output_dir`:

- `params.yaml`: the exact configuration used for that step, together with the values derived by `lant` and their rules.
- `log.txt`: everything printed during the run, ending with the summary numbers.
- `data/`: the outputs passed to the next step (HDF5 for large arrays, CSV for tables; `4_inv/data/dsurftomo/` is a project in DSurfTomo format).
- `figures/`: the figures to inspect before moving on (described in [tutorial](tutorial.md)).

To regenerate both `figures/workflow.svg` and `figures/workflow.zh.svg` from source:

```bash
python docs/figures/make_workflow.py
```
