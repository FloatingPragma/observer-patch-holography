"""Enclose the two launch laws independently of the binary64 cached powers."""

from itertools import pairwise

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from . import path_volume as pv, probe_rank


def cycle(x, gates):
    for wait, steps in gates:
        x = [[a * z for z in row] for a, row in zip(wait, x, strict=True)]
        for block in steps:
            x = [
                [a * p + b * q for p, q in zip(row, x[j], strict=True)]
                for row, (j, a, b) in zip(x, block, strict=True)
            ]
    return x


def check_skipped_visit(effects, first, hop, guest):
    """Cancel every first position without cancelling a coherent two-cycle return."""
    pairs = [(17, 2), (7, 6), (12, 7), (15, 11), (4, 3), (8, 2), (19, 0)]

    def row(e):
        return [2 * e[i, j].real for i, j in pairs]

    rows = [row(e) for e in effects[:6]]
    mat = arb_mat([r[:6] for r in rows])
    assert not mat.det().contains(0)
    c = mat.solve(arb_mat([[r[6]] for r in rows])).entries()
    assert sum(abs(x) for x in c) < arb("1.7")
    chance = sum(effects[6][j, j].real for j in range(20)) / 20
    assert arb("0.22806") < chance < arb("0.22807")
    left = acb_mat([hop[i] for i in guest])
    right = acb_mat([[r[j] for j in guest] for r in hop])
    h = (left * right) * acb_mat([first[i] for i in guest])
    g = row(h.conjugate().transpose() * h)
    delta = g[6] - sum(t * v for t, v in zip(g[:6], c, strict=True))
    assert delta > arb("0.02084")


def position_effects(first, seats):
    effects = []
    for src in seats:
        x = acb_mat([first[i] for i in src])
        effects.append(x.conjugate().transpose() * x)
    return effects


def check_score_envelope(effects, weights, centre, lo, hi):
    """Sylvester tests on the orthogonal complement of the uniform word sum."""
    q = acb_mat(pv.n.Q.tolist())
    ident = acb_mat(np.eye(20, dtype=int).tolist())
    # Columns e_i - e_19. Centre before compression, since they are not orthonormal.
    basis = acb_mat(np.vstack((np.eye(19, dtype=int), [-1] * 19)).tolist())
    score = acb_mat(20, 20)
    for w, e in zip(weights, effects, strict=True):
        score += w * e
    c = sum(score.entries()).real / 20
    assert abs(c - arb(centre)) < arb("5e-16")
    # The common eigenvector follows from the uniform spectator argument.
    # Overlap with zero here is a consistency check, not a proof of equality.
    x = score - c * ident
    assert all(sum(x[i, j] for j in range(20)).contains(0) for i in range(20))
    for h in (x - arb(lo) * q, arb(hi) * q - x):
        y = basis.transpose() * h * basis
        for k in range(1, 20):
            det = acb_mat([[y[i, j] for j in range(k)] for i in range(k)]).det()
            assert det.real > 0 and det.imag.contains(0)


def certified(sheet):
    sector, cal, start, pos = pv.guide.open_guide(sheet, [3], [1])
    assert len(cal) == 3 and pv.STOPS == (57, 60, 63, 66, 69)
    seats = [np.flatnonzero(row == 1).tolist() for row in pos.T]
    gates = list(probe_rank.updates(sector))
    first = [[acb(int(t)) for t in row] for row in start.real]
    for period in range(1, 20):
        first = cycle(first, gates)
        if period == 6:
            # Separate terminal test at write 18, no intervention on the 57 arm.
            check_score_envelope(
                position_effects(first, seats),
                (0, 1, 1, 1, 1, 0, 1),
                "0.386409805233747",
                ".018",
                ".178",
            )
    unit = [[acb(int(i == j)) for j in range(140)] for i in range(140)]
    hop = cycle(unit, gates)
    block = {}
    for i, src in enumerate(seats):
        for j, dst in enumerate(seats):
            rows = [[hop[d][s] for s in src] for d in dst]
            if all(x.is_zero() for row in rows for x in row):
                continue
            # Gershgorin bounds every conditional probability, even if the
            # unrecorded neutral state depends on the entire earlier history.
            k = acb_mat(rows)
            gram = k.conjugate().transpose() * k
            centre = gram[0, 0].real
            for a in range(20):
                deviation = sum(
                    abs(gram[a, b] - (centre if a == b else 0)) for b in range(20)
                )
                assert deviation < arb("1e-50")
            block[i, j] = centre + arb("0 +/- 1e-50")
            assert block[i, j] > 0
    paths = [(i,) for i in range(7)]
    for _ in range(4):
        paths = [(*p, j) for p in paths for j in range(7) if (p[-1], j) in block]
    assert len(paths) == 1351
    hull, simplex = pv.volumes(pv.coordinates(sheet), np.array(paths))
    effects = position_effects(first, seats)
    check_skipped_visit(effects, first, hop, seats[6])
    check_score_envelope(
        effects, (195, 0, 23, 15, 16, 55, 4), "14.315988247830769", ".038", "42.64"
    )
    # W is exactly dyadic, so no rounded decimal probabilities enter the proof.
    b = pv.changes()
    w = b["Z2"] + b["D2"] - b["D0"] + b["U"]
    den = 2**16
    z = acb_mat([[acb(int(t.real * den), int(t.imag * den)) for t in row] for row in w])
    assert all(z[i, j] == acb(complex(w[i, j] * den)) for i, j in np.ndindex(w.shape))
    for sign in [1, -1]:
        initial = []
        for e in effects:
            p = sum(e[k, k] for k in range(20)) / 20
            p += (
                sign
                * sum(e[i, j] * z[j, i] for i, j in np.ndindex(w.shape))
                / (160 * den)
            )
            assert p.imag.contains(0)
            assert p.real > 0
            initial.append(p.real)
        law = {}
        for path, i, j in zip(paths, hull, simplex, strict=True):
            p = initial[path[0]]
            for pair in pairwise(path):
                p = p * block[pair]
            law[i, j] = law.get((i, j), arb(0)) + p
        assert len(law) == 10 and sum(law.values()).contains(1)
        yield law


def test_certified_bins():
    sheet = pv.guide.registration()["1235"]
    tables, _, _ = pv.readout(sheet)
    with ctx.workprec(224):
        plus, minus = certified(sheet)
        for bounds, rho in zip((plus, minus), pv.matched(pv.changes()), strict=True):
            actual = pv.record(tables, rho)
            for ij in np.ndindex(actual.shape):
                p = bounds.get(ij, arb(0))
                assert p.rad() < arb("1e-15")
                assert abs(p - arb(float(actual[ij]))) < arb("1e-12")
        for key in plus.keys() - {(0, 0)}:
            assert minus[key] > plus[key] + arb("0.00000716") > 0
