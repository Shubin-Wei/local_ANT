"""Figures of step 1 (1_clean/figures):

stations.png      the stations with cleaned data
"""

from .. import stations as ST
from . import maps, style


def make(cfg, step):
    style.apply()
    sta = ST.read_csv(step.path("stations_used.csv"))
    try:
        maps.station_map(cfg, sta, step.fig("stations"), step.say)
    except Exception as exc:  # a missing map must not stop the step: the numbers are written
        step.say("  stations map not drawn: %s" % exc)
