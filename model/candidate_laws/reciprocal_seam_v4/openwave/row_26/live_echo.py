"""A five-holder echo. Exact integer pullbacks and direct forward tests."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ... import source
from ..consensus import volume_response as v
from . import overlap_reference as refs

OUT = Path(__file__).with_suffix(".json")
PATH = (12, 16, 0, 4, 8)
WORDS = np.arange(243).reshape((3,) * 5)
SWAPS = [WORDS.swapaxes(j, j + 1).reshape(-1) for j in range(4)]
ROWS = [np.moveaxis(WORDS, j, 0).reshape(3, 81) for j in range(5)]
PAIRS = [(a, b) for a in range(5) for b in range(5) if abs(a - b) == 2]
UNIT = 36**2 * 4**5
EYE = np.eye(81, dtype=complex)


def pull(a, sequence):
    # Integer numerator for conjugation. Denominator four per visit.
    for layer in reversed(sequence):
        for k in (layer, layer + 2):
            u = SWAPS[k]
            a = a + 1j * a[:, u]
            a = a - 1j * a[u]
    return a


def tag(i, j, after, sequence, with_blank=False):
    """Pull through a tag reset at i and hit at j. The receiver is traced out."""
    x, y = ROWS[i], ROWS[j]
    result = np.zeros_like(EYE)
    blank = np.zeros_like(EYE)
    for c, d in product(range(3), repeat=2):
        z = np.zeros((243, 243), complex)
        z[np.ix_(y[c], y[d])] = after
        z = pull(z, sequence)
        result += 3 * z[np.ix_(x[c], x[d])]
        if c == d:
            for block in x:
                blank += z[np.ix_(block, block)]
    result -= blank
    return (result, 4 * blank) if with_blank else result


def roundtrip(i, j, wait, with_blank=False):
    layer = (i - (i > j)) % 2
    path = [layer, 1 - layer]
    if not wait:
        back = tag(j, i, EYE, path + [layer])
    else:
        # The hit is a full projector. After one visit before the
        # reply, its own site has dropped out of the returning effect.
        later = tag(j, i, EYE, path[::-1])
        z = np.zeros((243, 243), complex)
        for indices in ROWS[j]:
            z[np.ix_(indices, indices)] = later
        z = pull(z, [layer])
        back = z[np.ix_(ROWS[j][0], ROWS[j][0])]
        for c, d in product(range(3), repeat=2):
            assert np.array_equal(z[np.ix_(ROWS[j][c], ROWS[j][d])], (c == d) * back)
    return tag(i, j, back, path, with_blank)


def psd(matrix):
    """Exact Schur complements on the blocks with fixed colour totals."""
    assert np.array_equal(matrix, matrix.conj().T)
    assert np.array_equal(matrix, matrix.round())
    totals = np.array(
        [np.bincount(row, minlength=3) for row in product(range(3), repeat=4)]
    )
    i, j = np.nonzero(matrix)
    assert np.array_equal(totals[i], totals[j])
    rank = 0
    for counts in np.unique(totals, axis=0):
        mask = (totals == counts).all(axis=1)
        z = matrix[np.ix_(mask, mask)]
        A = (
            np.block([[z.real, -z.imag], [z.imag, z.real]])
            .astype(np.int64)
            .astype(object)
        )
        prev = 1
        while A.size:
            pivot = A[0, 0]
            if pivot == 0:
                assert not A[0].any()
                A = A[1:, 1:]
                continue
            assert pivot > 0
            tmp = pivot * A[1:, 1:] - A[1:, :1] * A[:1, 1:]
            assert not (tmp % prev).any()
            A = tmp // prev
            prev = pivot
            rank += 1
    assert rank % 2 == 0
    return rank // 2


def wiring():
    chart = source.check_chart()
    index = json.loads((source.RUNS / "manifest.json").read_bytes())
    row = next(
        r for r in index["runs"] if r["level"] == 1 and r["seed"] == chart["seed"]
    )
    with np.load(source.RUNS / row["archive"], allow_pickle=False) as data:
        raw = data["primary_rows"]
        ports, _ = source.native_inputs(data["neighbors"], data["reverse"], raw)
    depth = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = [
        {peer: int(depth[i, slot]) for slot, peer in p} for i, p in enumerate(ports)
    ]
    priorities = []
    for i, j in zip(PATH, PATH[1:]):
        assert links[i][j] == links[j][i]
        priorities.append(links[i][j])
    assert priorities == [6, 25, 24, 27]
    # Feasible exterior example. Colours 1..3 have one third charge each.
    exterior = [[0, 3, 2], [3, 1, -1], [8, 11, 3]]
    fields = [[i, j, e] for i, j, e in zip(PATH, PATH[1:], [1, 2, 1, 2])]
    outward = [0] * len(links)
    for i, j, e in fields + exterior:
        assert i in links[j] and j in links[i]
        outward[i] += e
        outward[j] -= e
    assert {i: y for i, y in enumerate(outward) if y} == {
        **dict.fromkeys(PATH, 1),
        1: 1,
        3: -3,
        11: -3,
    }
    return dict(
        source=chart,
        path=list(PATH),
        priorities=priorities,
        optional_flux_thirds=fields + exterior,
    )


def witness(i, j):
    """Three launch controls supplied at the instant of the first replacement."""
    v = np.zeros(81, complex)
    if i in (0, 4):
        v[[4, 10]] = [1, -2j]
    elif i in (1, 3):
        v[10] = 1
    else:
        v[0] = 1
    if i > j and i != 2:
        v = v.reshape((3,) * 4).T.ravel()
    return v


def reductions(i, first):
    states, (a, _) = refs.model()
    for rho in states:
        if first:
            rho = a @ rho @ a.conj().T
        yield sum(rho[np.ix_(block, block)] for block in ROWS[i])


def joint(rho, hit, m, b):
    response = np.trace(rho @ m).real / UNIT
    blank = np.trace(rho @ b).real / UNIT
    first = np.trace(rho @ hit).real / (36 * 16)
    rates = np.array(
        [
            [1 / 9, 1 / 9 + blank],
            [1 / 9 + first / 3, 1 / 9 + first / 3 + blank + response],
        ]
    )
    assert response > 0.0127
    return np.rint(rates * 10**12).astype(int).tolist()


def read():
    chart = wiring()
    assert (
        tuple(chart["path"]) == refs.PATH
        and tuple(chart["priorities"]) == refs.PRIORITIES
    )
    for i in range(4):
        for a, b in [(i, i + 1), (i + 1, i)]:
            assert np.array_equal(tag(a, b, EYE, [i % 2]), 48 * EYE)
    cases = []
    for i, j in PAIRS:
        first = (i - (i > j)) % 2
        hit = tag(i, j, EYE, [first, 1 - first])
        assert np.array_equal((hit - 48 * EYE) @ (hit - 192 * EYE), np.zeros_like(hit))
        controls = []
        cases_rho = list(reductions(i, first))
        u = witness(i, j)
        for wait in (0, 1):
            m, b = roundtrip(i, j, wait, True)
            born = int(np.vdot(u, u).real)
            val = int(np.vdot(u, m @ u).real)
            if wait or i == 2:
                rank = psd(m - 3456 * EYE)
            else:
                assert val < 0 and m[0, 0].real > 0
                rank = None
            controls.append(
                dict(
                    visits_before_reply=wait,
                    hit_and_match=[joint(rho, hit, m, b) for rho in cases_rho],
                    rank_above_common_floor=rank,
                    first_word=str(F(int(m[0, 0].real), UNIT)),
                    control=str(F(val, UNIT * born)),
                    maximally_mixed=str(F(int(np.trace(m).real), 81 * UNIT)),
                )
            )
        cases.append(
            dict(sender=PATH[i], responder=PATH[j], launch=first, controls=controls)
        )
    return dict(
        **chart,
        overlap_reference_sha256=sha256(refs.OUT.read_bytes()).hexdigest(),
        preparations=["reference", "uniform", "same_triples"],
        joint_unit=10**12,
        direct="1/3",
        forward_lower="1/12",
        guaranteed_after_one_wait="1/384",
        elapsed=5,
        cases=cases,
        measured_travel_time=None,
    )


def simulate(i, j, w, wait):
    """Check with twelve actual launch and twelve response settings."""

    def place(k, pair, one):
        order = np.argsort(ROWS[k].ravel())
        return np.kron(one, pair)[np.ix_(order, order)]

    def advance(rho, n):
        first = i if i < j else i - 1
        for k in [(first + n) % 2, (first + n) % 2 + 2]:
            u = SWAPS[k]
            rho = rho + 1j * rho[u]
            rho = (rho - 1j * rho[:, u]) / 2
        return rho

    def rest(rho, k):
        return sum(rho[np.ix_(m, m)] for m in ROWS[k])

    def reduced(rho, k):
        idx = ROWS[k].ravel()
        return np.trace(rho[np.ix_(idx, idx)].reshape(3, 81, 3, 81), axis1=1, axis2=3)

    shots = list(v.settings())
    if w.ndim == 1:
        w = np.outer(w, w.conj()) / np.vdot(w, w)
    probs = np.zeros((2, 2, 4 - wait))
    for arm in range(2):
        # Unnormalized hit. Drop no branch when computing a denominator.
        kept = 0
        for x in shots:
            rho = place(i, w, x if arm else v.MIXED)
            rho = advance(advance(rho, 0), 1)
            ids = ROWS[j].ravel()
            r = rho[np.ix_(ids, ids)].reshape(3, 81, 3, 81)
            hit = np.einsum("ac,cfag->fg", x, r)
            kept += place(j, hit, x) / 12
        if wait:
            kept = advance(kept, 2)
        others = rest(kept, j)
        for y in shots:
            for reply, tagged in enumerate((v.MIXED, y)):
                rho = place(j, others, tagged)
                for t in range(4 - wait):
                    probs[arm, reply, t] += np.trace(y @ reduced(rho, i)).real / 12
                    if t < 3 - wait:
                        rho = advance(rho, 2 + wait + t)
    return probs


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
