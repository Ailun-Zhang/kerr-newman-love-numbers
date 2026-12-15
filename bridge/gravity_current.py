"""Direct stationary Iyer-Wald flux in the normalized ingoing frame.
The 16-pi action factor is removed. Both fields use the same raw Hertz sign.
"""
from pathlib import Path
import sys
sys.dont_write_bytecode = True
BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / 'quadratic' / 'general'))
from null_frame import *
import itertools, json


def raw(st, sf):
    _, T, _, _, CT = leg(0, st)
    _, Fh, _, _, CF = leg(1, sf)
    v = (Sig * sum((ev[k][1] * (T[i][j] * CF[k][i][j] - Fh[i][j] * CT[k][i][j]) for i, j, k in product(ix, repeat=3)))).norm()
    # The labels in the public field definitions are m, n. Here the test is −m.
    sy = list(C.gens())
    sy[6] = -ZZ[3]
    sy[7] = ZZ[3]
    return F(v.p.compose(*sy), v.a, v.b, v.c).norm()
