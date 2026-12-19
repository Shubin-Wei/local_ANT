#!/bin/bash
# Areal array: 100 stations, a 10 x 10 grid 1.5 km apart with each node moved at random.  The synthetic example in
# two parts, then its five figures (README.md):
#
#   bash run.sh WORK [CORES]       WORK: a new folder for the data and results (about 2 GB); CORES: default 8
#
# Part 1, the layered model (velocity changing with depth only): 48 h of noise records from point sources
#         (scripts/make_waveforms.py) -> lant init, clean, cc, disp
# Part 2, the model with a basin, a fault zone and a buried pluton: the correlations of the same pairs computed from
#         theory (scripts/make_ccfs.py; raw records through this model would need a 3-D wavefield simulation)
#         -> lant disp, inv, checker
# Figures: WORK/figures (scripts/chain_figures.py); the step folders keep lant's own figures.  Accuracy against the
# known answer: WORK/score.txt (scripts/score.py; the numbers of docs/methods.md, section 9).
set -e
[ -n "$1" ] || { echo "Usage: bash run.sh WORK [CORES]   (WORK: a new folder for the data and results)" >&2; exit 2; }
HERE=$(cd "$(dirname "$0")" && pwd)
S=$HERE/../scripts
W=$(mkdir -p "$1" && cd "$1" && pwd)
N=${2:-8}

# Part 1: records -> lant init (suggested settings) -> clean -> cc -> disp
python "$S/make_waveforms.py" areal "$W/part1" --cores $N
cd "$W/part1"
lant init -o config.yaml --raw raw --stations stations.txt --out output --velocity 0.8 3.4
python "$S/set_config.py" config.yaml "$HERE/settings.yaml" cores=$N
lant clean -c config.yaml
lant cc -c config.yaml
lant disp -c config.yaml

# Part 2: correlations through the model with structures, for the same pairs -> disp -> inv -> checker
python "$S/make_ccfs.py" "$W/part1/config.yaml" "$W/part2"
cd "$W/part2"
lant disp -c config.yaml
lant inv -c config.yaml
lant checker -c config.yaml --size 2.5

python "$S/chain_figures.py" areal "$W/part1/config.yaml" "$W/part2/config.yaml" "$W/figures"
python "$S/score.py" "$W/part1/config.yaml" > "$W/score.txt"  # the accuracy against the known answer
python "$S/score.py" "$W/part2/config.yaml" >> "$W/score.txt"
echo "figures: $W/figures"
