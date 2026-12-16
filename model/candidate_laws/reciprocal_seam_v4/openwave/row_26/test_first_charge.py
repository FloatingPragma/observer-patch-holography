"""Earliest positive Q bounds from a binary terminal position on 1235.

One visitor from X, no earlier measurements, all neutral inputs. We allow
either polarity by testing every subset and its complement. The reference
is forced by the uniform word sum, the unique zero of Q. For a fixed visitor
position the fluxes are fixed on this tree. Each path permutes
the neutral spectators with label-independent coefficients. Both a path
map and its adjoint preserve their uniform sum up to a scalar, so the
position effects share this eigenvector.
"""

from itertools import product

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import path_volume as pv, probe_rank
from .test_path_precision import check_score_envelope, cycle, position_effects


def hidden_input():
    """An exact equal-frequency control with positive Q.

    Undo the first two neutral turns on 45,56 before launch. Through write 2
    they are disjoint from the visitor and its entire reachable branch, so
    this input is exactly a sign on letter 6 applied AFTER write 2 to the
    uniform launch. Its influence stays at 6 until 56 at write 5. Seat 6
    has no incoming visitor amplitude before that gate, so each output
    charge probability on 56 is a fixed fraction of the incoming 5 rate,
    independent of the spectator. Neither seat moves at 6, nor seat 6 at 7.
    To affect seat 2 the influence needs 65,54,43,32 at 5,7,9,11. Electric
    phases do not transmit a neutral sign since each tree flux is determined
    by which side holds the single visitor.
    """
    phase = np.array([1 if word[-1] == 4 else -1 for word in pv.n.WORDS])
    x = pv.n.T[3].conj().T @ pv.n.T[4].conj().T @ phase
    # Exact dyadic entries. Omit the common 1/sqrt(20).
    assert np.vdot(x, x) == 20 and np.vdot(x, pv.n.Q @ x) == 48
    return acb_mat([[complex(z)] for z in x])


def check_subsets(t, effects, hidden):
    ident = acb_mat(np.eye(20, dtype=int).tolist())
    centred = [e - (sum(e.entries()).real / 20) * ident for e in effects]
    # Consistency checks for the analytic equalities in hidden_input.
    blind = range(7) if t <= 6 else {7: [5], 9: [1], 10: [1]}.get(t, [])
    for j in blind:
        assert (hidden.conjugate().transpose() * centred[j] * hidden)[0, 0].contains(0)
    if t <= 6:
        return
    # Constant bits fail immediately. At 12 the one positive orientation
    # is checked separately. The blind exceptions include both polarities.
    approx = np.array([a.tolist() for a in centred], dtype=complex)
    for bits in product((0, 1), repeat=7):
        if sum(bits) in (0, 7):
            continue
        if all(bits[j] == bits[0] for j in range(7) if j not in blind):
            continue
        if t == 12 and bits == (0, 0, 1, 0, 1, 0, 0):
            continue
        # Floating point only proposes an integer witness. Its strict
        # negative quadratic form is certified on the interval effects.
        _, vectors = np.linalg.eigh(np.einsum("i,ijk->jk", bits, approx))
        v = acb_mat([[complex(z)] for z in np.round(64 * vectors[:, 0])])
        score = sum(
            (e for b, e in zip(bits, centred, strict=True) if b), acb_mat(20, 20)
        )
        assert (v.conjugate().transpose() * score * v)[0, 0].real < 0, (t, bits)


def test_first_terminal_charge():
    s, cal, start, pos = pv.guide.open_guide(pv.guide.registration()["1235"], [3], [1])
    assert cal == [[(4, 5), (3, 0)], [(5, 6), (2, 3)], [(3, 4), (1, 2)]]
    seats = [np.flatnonzero(row == 1).tolist() for row in pos.T]
    with ctx.workprec(180):
        gates = list(probe_rank.updates(s))
        state = [[acb(int(t)) for t in row] for row in start.real]
        hidden = hidden_input()
        for t in range(1, 15):
            state = cycle(state, [gates[(t - 1) % 3]])
            effects = position_effects(state, seats)
            if t < 14:
                check_subsets(t, effects, hidden)
            if t in (12, 14):
                bits, ref, lo, hi = {
                    12: (
                        (0, 0, 1, 0, 1, 0, 0),
                        "0.04237540461889960487",
                        ".00098",
                        ".096",
                    ),
                    14: (
                        (0, 0, 1, 0, 0, 0, 0),
                        "0.03292620571331174712",
                        ".0028",
                        ".098",
                    ),
                }[t]
                c = (
                    sum(
                        sum(e.entries()).real
                        for b, e in zip(bits, effects, strict=True)
                        if b
                    )
                    / 20
                )
                assert abs(c - arb(ref)) < arb("5e-21")
                check_score_envelope(effects, bits, ref, lo, hi)


def test_calibrations_and_witnesses():
    import json
    from . import first_charge as fc

    report = fc.report()
    saved = json.loads(fc.OUT.read_text())
    assert report["manifest"] == saved["manifest"] and report["order"] == saved["order"]
    assert report["exchange"]["uniform"] == 0
    assert report["exchange"].keys() == saved["exchange"].keys()
    for arm, q in report["exchange"].items():
        assert abs(q - saved["exchange"][arm]) < 1e-13
    for t, row in report["stops"].items():
        old = saved["stops"][t]
        assert list(row["weights"]) == old["weights"] and row["bounds"] == old["bounds"]
        np.testing.assert_allclose(row["extrema"], old["extrema"], atol=1e-10, rtol=0)
        assert abs(row["centre"] - old["centre"]) < 2e-12
        for key, obs in row["readings"].items():
            for label, value in obs.items():
                assert abs(value - old["readings"][key][label]) < 2e-10
    assert abs(report["exchange"]["blank"] - 4.8) < 1e-13
    p = report["stops"]["18"]["readings"]
    assert p["U_plus"]["mean"] > p["U_minus"]["mean"] + 0.0028
    assert p["blank"]["lower"] > 1.56
