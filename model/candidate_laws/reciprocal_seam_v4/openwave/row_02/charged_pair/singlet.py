"""Bound the other colour-singlet way to carry charge minus one on eight sites."""

from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix, diags, eye
from scipy.sparse.linalg import eigsh, expm_multiply

from . import formation as m


def layouts():
    for low in combinations(range(8), 2):
        for colour in combinations([i for i in range(8) if i not in low], 3):
            yield tuple(5 if i in low else 1 if i in colour else 0 for i in range(8))


WORDS = sorted(layouts())
SIZE = len(WORDS)
SHARP = (5, 1, 0, 1, 0, 1, 5, 0)
GRID = 10**8
PI_FLOOR = 3141592653589793


def operators(f):
    """The three ordered colours carry the normalized alternating tensor."""
    index = {x: j for j, x in enumerate(WORDS)}
    base = m.preparation(f, -3-f)[1][0][8:]
    fields = []
    for x in WORDS:
        flow = np.cumsum([m.CHARGE_THIRDS[i] for i in x])+3
        assert flow[-1] == 0
        fields.append(np.array(base)+flow[:-1])
    swaps = []
    for k in range(7):
        cols, values = [], []
        for j, x in enumerate(WORDS):
            t = m.swap_term(x[k], x[k+1], int(fields[j][k]))
            i = index[x[:k]+(t.left, t.right)+x[k+2:]]
            assert t.flux == fields[i][k]
            cols.append(i)
            values.append(-1 if x[k] == x[k+1] == 1 else 1)
        swaps.append(csr_matrix((values, (range(SIZE), cols)), shape=(SIZE, SIZE)))
    # Subtract the same sharp-wait mean as in the one-lower experiment.
    price = 2*np.sum(np.square(fields), axis=1)-7*(f*f+(3+f)**2)
    return price, swaps


def certify(price, lap, vector, limits):
    """Integer row bounds on Hx/x using a positive trial. H = price/216 + πL/8."""
    low, high = limits
    x = np.asarray(vector, dtype=np.int64)
    if x.shape != (SIZE,) or x.min() <= 0 or x.max() > 10**14:
        raise ValueError("Invalid trial")
    for e, v, r in zip(price, x, lap @ x, strict=True):
        # The integer sparse product has absolute row sums at most fourteen.
        den = 216*10**15*int(v)
        a = int(e)*10**15*int(v)+27*PI_FLOOR*int(r)
        b = a+27*int(r)
        if not (low*den < GRID*min(a, b) and GRID*max(a, b) < high*den):
            raise ValueError("Unresolved singlet price")


def threshold(price, swaps):
    lap = 7*eye(SIZE, dtype=np.int64, format="csr")-sum(swaps)
    _, vectors = eigsh(diags(price/216)+np.pi/8*lap, k=1, which="SA", v0=np.ones(SIZE))
    v = abs(vectors[:, 0])
    x = np.rint(10**14*v/max(v)).astype(np.int64)
    mid = int(round(GRID*np.mean(price/216+np.pi/8*(lap @ x)/x)))
    bounds = [mid-1, mid+1]
    certify(price, lap, x, bounds)
    return bounds


def measure(price, swaps, gain):
    """Sharp charge word, retaining both odd answers on every active link."""
    v = np.zeros(SIZE)
    v[WORDS.index(SHARP)] = 1.
    rows = []
    for p in (0, 1):
        active = swaps[p::2]
        odd = [(1-np.vdot(v, s @ v).real)/2 for s in active]
        electric = float(abs(v)**2 @ price)/216
        rows.append(dict(electric=round(electric, 10), odd=np.round(odd, 10).tolist()))
        if p == 0:
            h = diags(price/216)+gain*(len(active)*eye(SIZE)-sum(active))
            v = expm_multiply(-1j*h, v)
    total = sum(r["electric"]+2*gain*sum(r["odd"]) for r in rows)/2
    return dict(visits=rows, response=round(total, 9))


def read(mounted=False):
    layers = m.visits(m.waves.wiring(mounted))
    panels = []
    for f in (-1, -2, 0, -3):
        price, swaps = operators(f)
        panels.append(dict(field=f, floor=threshold(price, swaps),
                           least_electric_numerator=int(min(price)),
                           registered=measure(price, swaps, m.RATE),
                           slow=measure(price, swaps, m.RATE/16)))
    return dict(manifest_sha256=m.step.PIN, archive_sha256=m.step.DIGEST,
                holders=list(m.PATH), visits=layers, sharp=list(SHARP), grid=GRID,
                panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    m.cli(read, __file__)
