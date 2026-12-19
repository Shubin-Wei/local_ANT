"""Station layouts of the synthetic examples, in km east and north of the array centre (LON0, LAT0).

areal  100 stations: 10 x 10 nodes 1.5 km apart, each moved at random by up to 0.45 km (~14 x 14 km)
line   81 stations 0.20 km apart along y = -1.5 km from x = -8.0 to 8.0 km, each moved at random by up to 20 m across
       the line; in the 3-D model it crosses the sedimentary basin and the fault zone (model3d.py)
"""

import numpy as np

LON0, LAT0, KM = 105.0, 35.0, 111.195
LINE_Y = -1.5


def stations(kind):
    """-> (xy [n, 2] km, names)."""
    if kind == "areal":
        rng = np.random.default_rng(1)
        g = (np.arange(10) - 4.5) * 1.5
        X, Y = np.meshgrid(g, g)
        xy = np.c_[X.ravel(), Y.ravel()] + rng.uniform(-0.45, 0.45, (100, 2))
        return xy, ["S%03d" % (k + 1) for k in range(len(xy))]
    rng = np.random.default_rng(5)
    x = (np.arange(81) - 40) * 0.20
    return np.c_[x, LINE_Y + rng.uniform(-0.02, 0.02, x.size)], ["L%03d" % (k + 1) for k in range(x.size)]


def to_lonlat(xy):
    return LON0 + xy[:, 0] / (KM * np.cos(np.radians(LAT0))), LAT0 + xy[:, 1] / KM


def to_xy(lon, lat):
    return np.c_[(lon - LON0) * KM * np.cos(np.radians(LAT0)), (lat - LAT0) * KM]
