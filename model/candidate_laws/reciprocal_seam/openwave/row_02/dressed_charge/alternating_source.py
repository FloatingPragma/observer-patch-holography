"""Charged lower transport over a staggered set of fixed Level 4 returns."""

from cmath import exp
from fractions import Fraction
from functools import cache
from itertools import cycle
import json
from math import sin, sqrt
from operator import index

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import fork

U, L = 4, 5
PATH = (
    2661, 2663, 2660, 3736, 3760, 3763, 3762, 3717, 3725, 3722, 3723, 3721, 4870, 4871, 4869,
    4877, 4874, 4921, 4923, 4922, 4901, 4909, 4911, 4908, 4897, 4899, 4896, 5088, 5008, 5011,
    5010, 5022, 5017, 5019, 5016, 5040, 4996, 1288, 1291, 1290, 1337, 1342, 1330, 1331, 1329,
    1306, 1307, 1305, 1310, 1298, 417, 419, 418, 465, 467, 466, 337, 348, 351, 349, 346, 369,
    371, 370, 325, 333,
)
BRANCHES = (
    (2669,), (2662,), (2680, 2683, 2681), (3739,), (3716, 2632, 2635), (3761,),
    (3774, 3775, 3773), (3719,), (3727, 3724, 3718), (3769,), (3720, 3768, 3771), (3726,),
    (4876, 4865, 4867), (4868,), (4914, 4915, 4913), (4879,), (4875, 4873, 4878), (4926,),
    (4920, 4872, 1412), (4925,), (4903, 4900, 1432), (4906,), (4910, 4905, 4907), (4902,),
    (1426, 1438, 1439), (4898,), (1424, 1427, 1425), (5091,), (1312, 1504, 1507), (5009,),
    (1313, 1315, 1314), (5023,), (1318, 1324, 1327), (5018,), (1316, 1319, 1317), (5043,),
    (4999, 4997, 5005), (1336,), (1289, 1294, 1282), (1293,), (1339, 1338, 1341), (1343,),
    (1285, 1287, 1286), (1328,), (1340, 1334, 1301), (1309,), (1304, 420, 440), (422,),
    (1311, 1308, 1302), (1299,), (428, 431, 429), (416,), (430, 425, 427), (476,),
    (464, 336, 1376), (478,), (339, 338, 1377), (342,), (350, 345, 1382), (341,),
    (347, 344, 1380), (380,), (368, 324, 1352), (382,), (327, 326, 332), (330, 331),
)
END_PATH = (10, 11, 9, 262, 263, 261, 269, 266, 313)
END_BRANCHES = ((57, 62), (8, 56, 36, 39), (14, 2, 257), (268,), (260, 304, 280),
                (306,), (271, 270, 265), (267, 264, 312, 292), (315, 314))


@cache
def archive():
    wiring, _ = fork.source()
    with np.load(fork.JOURNAL, allow_pickle=False) as journal:
        rows, electric = journal["primary_rows"], journal["electric"]
        for (i, j), inputs, outputs in ((PATH[:2], (0, 2), (0, -3)),
                                       (END_PATH[:2], (2, 0), (-3, 0))):
            s = int(np.flatnonzero(wiring["peers"][i] == j).item())
            slots = [s, int(wiring["back"][i, s])]
            np.testing.assert_array_equal(rows[[i, j], 0], inputs)
            np.testing.assert_array_equal(rows[[i, j], 1], [1, 1])
            np.testing.assert_array_equal(rows[[i, j], np.array(slots)+4] >> 4, [1, 1])
            np.testing.assert_array_equal(electric[[i, j], 5], outputs)
            np.testing.assert_array_equal(electric[[i, j], 6], outputs)
            np.testing.assert_array_equal(electric[[i, j], slots], [0, 0])
    return wiring


def links(path, branches):
    chains = [path]+[(start, *branch) for start, branch in zip(path, branches, strict=True)]
    return tuple(edge for chain in chains for edge in zip(chain, chain[1:]))


@cache
def shutters(path, branches):
    """Check all retained edges and return closed chords and exterior contacts."""
    w = archive()
    sites, keep = {path[0]}, set()
    for i, j in links(path, branches):
        if i not in sites or j in sites or j not in w["peers"][i, w["enrolled"][i]]:
            raise ValueError("The route must be an enrolled tree with disjoint branches")
        sites.add(j)
        keep.add(tuple(sorted((i, j))))
    closed = {tuple(sorted((i, int(j)))) for i in sites
              for j in w["peers"][i, w["enrolled"][i]]}-keep
    inside = {e for e in closed if set(e) <= sites}
    return tuple(sorted(inside)), tuple(sorted(closed-inside))


def source(length=None):
    """The main open chain, with the terminal charge restored after truncation."""
    n = len(PATH) if length is None else index(length)
    if not 2 <= n <= len(PATH):
        raise ValueError("Expected 2 to 66 mobile sites")
    if n == len(PATH):
        last = BRANCHES[-1]
    elif n % 2:
        last = BRANCHES[n-1][:1]
    else:
        last = PATH[n:n+2]
    arms = BRANCHES[:n-1]+(last,)
    shutters(PATH[:n], arms)
    return PATH[:n], arms


def terminated():
    """Distinct nine-owner path with modified charges at both ends."""
    shutters(END_PATH, END_BRANCHES)
    return END_PATH, END_BRANCHES


def preparation(path, branches):
    """Supply the double, vacancy, neutral upper medium and fixed branches."""
    stocks = dict.fromkeys(path, U)
    stocks[path[0]], stocks[path[1]] = (6, 0) if path == END_PATH else (0, 6)
    colors = cycle((1, 2, 3))
    for branch in branches:
        negative = len(branch) == 3 or (len(branch) == 2 and path == END_PATH)
        for k, site in enumerate(branch):
            stocks[site] = L if negative and k == 0 else next(colors)
    return stocks


def field(edges, stocks):
    """Exact outward thirds along the rooted tree."""
    q = {s: CHARGE_THIRDS[v] for s, v in stocks.items()}
    f = {}
    for i, j in reversed(edges):
        f[i, j] = -q[j]
        q[i] += q[j]
    if q[edges[0][0]]:
        raise ValueError("The fixed branches must return one positive unit")
    return f


@cache
def verify(path, branches):
    """Replay both strict outputs, then move one lower through every registered cut."""
    shutters(path, branches)
    edges = links(path, branches)
    labels = preparation(path, branches)
    f = field(edges, labels)
    totals = [sum(CHARGE_THIRDS[labels[s]] for s in b) for b in branches]
    prefix = tuple(map(int, np.cumsum(totals)[:-1]))
    a, b = path[:2]
    terms = repair_terms(labels[a], labels[b], f[a, b])
    contrast = 2 if labels[a] == 6 else -2
    if len(terms) != 4:
        raise ValueError("Incomplete strict column")
    origins = {}
    for t in terms:
        word, incoming = labels.copy(), f.copy()
        word[a], word[b], incoming[a, b] = t.left, t.right, t.flux
        if (incoming != field(edges, word) or {t.left, t.right} != {U, L}
                or t.collar not in ((0, contrast), (1, contrast))
                or Fraction(t.amplitude) != Fraction(1 if t.right == L else -1, 2)):
            raise ValueError("The strict outcomes, charges, signs or collars changed")
        origins[t.collar[0], int(t.right == L)] = (word, incoming)
    for k in (0, 1):
        if origins[0, k] != origins[1, k]:
            raise ValueError("The collar left a record of the launch assignment")
    word, current = (v.copy() for v in origins[0, 0])
    squares = []
    for k, i in enumerate(path):
        if current != field(edges, word) or (k == 1 and (word, current) != origins[0, 1]):
            raise ValueError("An exchange did not restore the expected joint word")
        expected = tuple(x-3*int(k <= n) for n, x in enumerate(prefix))
        if tuple(current[e] for e in edges[:len(prefix)]) != expected:
            raise ValueError("The field differs from the signed prefix readings")
        squares.append(sum(x*x for x in current.values()))
        if k+1 < len(path):
            j = path[k+1]
            t = swap_term(word[i], word[j], current[i, j])
            if (t.left, t.right, t.flux-current[i, j]) != (U, L, 3):
                raise ValueError("The mobile charge changed")
            word[i], word[j], current[i, j] = t.left, t.right, t.flux
    return tuple(totals), prefix, tuple(squares)


def static_squares(length=None):
    """Sum the support squares and the unshifted main-link prefix squares."""
    path, branches = source(length)
    _, prefix, squares = verify(path, branches)
    if prefix != tuple(1+i % 2 for i in range(len(path)-1)):
        raise ValueError("Expected alternating unit and double thirds")
    return squares[-1]


def offset(length=None):
    """Midpoint energy of the two electric readings in the main chain."""
    path, branches = source(length)
    s = static_squares(length)
    midpoint = Fraction(2*s+3*(-1)**len(path), 72)
    squares = verify(path, branches)[2]
    if any(Fraction(x, 36) != midpoint+Fraction((-1)**i, 24) for i, x in enumerate(squares)):
        raise ValueError("The staggered electric energies changed")
    return midpoint


def terminated_squares():
    return verify(*terminated())[2]


def launch(squares):
    # The strict comparison is followed by one c4 step with h=1/3, kappa=18.
    return tuple(sign*exp(-1j*x/108)/sqrt(2) for sign, x in zip((-1, 1), squares[:2]))


def load(length=None):
    """Normalized amplitudes for L at the first and second sites in either collar."""
    return launch(verify(*source(length))[2])


def terminated_load():
    return launch(terminated_squares())


def clock(delta, gain):
    """Single active contact for one commissioned 1/3 exposure."""
    rate = sqrt(gain**2+float(delta)**2)
    return (gain/rate*sin(rate/6))**2


def report(path, branches):
    totals, prefix, squares = verify(path, branches)
    inside, outside = shutters(path, branches)
    a, b = launch(squares)
    return dict(path=path, branches=branches, closed_chords=inside, closed_exits=outside,
                branch_thirds=totals, prefix_thirds=prefix, squares=squares,
                launch=[[x.real, x.imag] for x in (a, b)],
                signed_meters=[float(.5-(a.conjugate()*b*exp(1j*n*(squares[0]-squares[1])/108)).real)
                               for n in (0, 56)],
                neutral_dimer=clock(0, 1), first_transfer=[
                    clock(Fraction(squares[0]-squares[1], 36), gain) for gain in (1, .5)])


if __name__ == "__main__":
    print(json.dumps(dict(journal_sha256=fork.JOURNAL_SHA, main=report(*source()),
                          midpoint=str(offset()), terminated=report(*terminated())),
                     indent=2, allow_nan=False))
