"""Metric basis at fixed azimuth."""
from functools import lru_cache
from geom import empty, s, der
from kerr_waves import H

@lru_cache(None)
def signed_shape(kind, l, m):
    """Regge-Wheeler angular gauge, signed m."""
    hm = H(l, m)
    g0, b0 = empty()
    if kind in (0, 1, 2):
        i, j = ((0, 0), (0, 1), (1, 1))[kind]
        g0[i][j] = g0[j][i] = hm
    elif kind == 3:
        g0[2][2], g0[3][3] = hm / s, -hm * s
    else:
        assert kind in (4, 5)
        ax = [m * hm / s, s * der(hm, 0, 2, m)]
        for i in (0, 1):
            g0[2 + i][kind - 4] = g0[kind - 4][2 + i] = ax[i].norm()
    return g0, b0
