"""Check all source states for close joint arrival at each local record count."""

from functools import lru_cache

from flint import acb, arb, ctx
import numpy as np
from scipy.linalg import expm

from .. import charge, records
from . import branches, guides, trees, walk


@lru_cache(maxsize=None)
def amplitude(d, e, code, neutral):
    """Enclose one exact entry. d and e are total squared fields, before and after a hop."""
    with ctx.workprec(100):
        z = walk.angle(-arb(d)/108)
        if code >= 0:
            z *= walk.gate(arb(e-d)/216)[code][0]
        if neutral >= 0:
            z *= acb(1, 2*neutral-1)/2
        approx = complex(z)
        if not abs(z-acb(approx)) < arb("1e-14"):
            raise ArithmeticError("entry enclosure")
        return approx


def check_entries(release, group, gate):
    """Derive every allowed destination and its amplitude without factorizing by link."""
    n = release.n
    x, y = guides.placements(n)
    pos = x*n+y
    e = np.sum(release.flux**2, axis=1).tolist()
    swap = list(range(n))
    for k in group:
        a, b = release.parents[k], k+1
        assert swap[a] == a and swap[b] == b
        swap[a], swap[b] = b, a
    assert gate.has_canonical_format and max(np.diff(gate.indptr)) <= 4
    cols = gate.tocsc()
    for col, (a, b) in enumerate(zip(x.tolist(), y.tolist(), strict=True)):
        c, d = swap[a], swap[b]
        u = [(a, -1)] if a == c else [(a, 0), (c, 1)]
        v = [(b, -1)] if b == d else [(b, 0), (d, 1)]
        expected = {}
        for i, charged in u:
            other = [(a+b-i, -1)] if b == c else v
            for j, neutral in other:
                expected[i*n+j] = amplitude(e[a], e[c], charged, neutral)
        lo, hi = cols.indptr[col:col+2]
        assert hi-lo == len(expected) <= 4
        for k in range(lo, hi):
            assert abs(cols.data[k]-expected.pop(pos[cols.indices[k]])) < 1e-12
        assert not expected


def backward(tree, source, horizon, remainders):
    """Back-propagate individual success rows and sum squared norms on three input spaces."""
    model = tree.release(source)
    gates = model.gates(tree)
    for group, g in zip(tree.groups, gates, strict=True):
        check_entries(model, group, g)
    reverse = [g.conj().T.tocsr() for g in gates]
    x, y = guides.placements(model.n)
    far = np.flatnonzero(branches.questions(tree)["together"])
    assert len(far) == 276 and model.n == 96
    # In ascending x the sites with x < b form an initial segment.
    end = np.maximum(x, y)
    cuts = (16, 32, 40)
    masks = [np.flatnonzero(end < b) for b in cuts]
    total = np.zeros((horizon+1, len(cuts)))
    m = len(gates)
    for rem in remainders:
        for i in range(0, len(far), 24):
            block = far[i:i+24]
            v = np.zeros((len(x), len(block)), complex)
            v[block, np.arange(len(block))] = 1
            for g in reversed(reverse[:rem]):
                v = g @ v
            for count in range(rem, horizon+1, m):
                if count > rem:
                    for g in reversed(reverse):
                        v = g @ v
                p = (v[:40*(model.n-1)].real**2+v[:40*(model.n-1)].imag**2).sum(axis=1)
                for j, mask in enumerate(masks):
                    total[count, j] += p[mask].sum()
    return total


def optimize(tree):
    """A positive control. Design one sender on the short path from the full sector."""
    order = tree.contacts
    n = len(tree.homes)
    assert n == 18
    sector = charge.release.Sector(
        [tree.edges[i] for i in order], {i: (5 if i == 0 else 0 if i == 1 else 4) for i in range(n)},
        [tree.reference[i] for i in order])
    x, y = guides.placements(n)
    idx = np.searchsorted(x*n+y, [v.index(5)*n+v.index(0) for v in sector.words])
    send = np.flatnonzero(np.maximum(x, y) < 8)
    receive = branches.questions(tree)["together"]
    turn = np.eye(len(x), dtype=complex)
    for active in sector.layers:
        k = np.argsort(idx)
        h = sector._generator(active)[k][:, k]
        turn = expm(-1j*h) @ turn
    matrix = np.linalg.matrix_power(turn, 11)[receive][:, send]
    _, s, vh = np.linalg.svd(matrix, full_matrices=False)
    initial = np.zeros(len(x), complex)
    initial[send] = vh[0].conj()
    return initial, s[0]**2


def report():
    small, large = (tree.line() for tree in trees.trees())
    table = backward(large, "deposited", 300, range(5))
    v, optimum = optimize(small)
    results = {}
    for source in branches.SOURCES:
        a = v
        gates = small.release(source).gates(small)
        for _ in range(11):
            for g in gates:
                a = g @ a
        results[source] = round(float(branches.questions(small)["together"] @ abs(a)**2), 9)
    assert abs(results["deposited"]-optimum) < 1e-8
    return dict(short=results, peaks=table.argmax(axis=0).tolist(),
                upper_millionths=np.ceil((np.sqrt(table)+2e-6)**2*1e6).astype(int).tolist())


if __name__ == "__main__":
    result = report()
    records.save("dimer/ceiling.json", result)
    print(result["short"], result["peaks"], np.max(result["upper_millionths"], axis=0))
