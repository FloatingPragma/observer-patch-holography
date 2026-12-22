import json

import numpy as np

from . import __main__ as x


def test_donor_unitary_conserves_marks_and_reverses_all_three_ladders():
    ladder = x.LADDER
    d = x.root_positive(x.EYE - ladder.T @ ladder)
    e = x.root_positive(x.EYE - ladder @ ladder.T)
    unitary = np.block([[d, -ladder.T], [ladder, e]])
    np.testing.assert_allclose(unitary.conj().T @ unitary, np.eye(16), atol=2e-14)
    charge = np.diag(np.r_[x.K + 1, x.K])
    np.testing.assert_allclose(unitary @ charge, charge @ unitary, atol=2e-13)
    jplus = 2 * ladder
    jminus = jplus.T
    jz = np.diag(x.K - 1.5)
    np.testing.assert_allclose(jplus @ jminus - jminus @ jplus, 2 * jz)
    casimir = jz @ jz + (jplus @ jminus + jminus @ jplus) / 2
    np.testing.assert_allclose(casimir, 0.75 * x.MIXED + 3.75 * x.S, atol=2e-15)
    for idx in (1, 2, 3):
        dst = idx + 3
        amp = 1 if idx == 1 else -0.5
        np.testing.assert_allclose(
            ladder @ x.PERM[:, idx], amp * x.PERM[:, dst], atol=2e-15
        )
        np.testing.assert_allclose(
            ladder.T @ x.PERM[:, dst], amp * x.PERM[:, idx], atol=2e-15
        )
    for name in ("native uncoupled", "coherent", "which site", "swapped partner"):
        for sign in (-1, 1):
            ops = x.instrument(name, sign)
            np.testing.assert_allclose(
                sum(op.conj().T @ op for _, op in ops), x.EYE, atol=2e-14
            )


def test_permutation_projection_and_native_trace_on_fully_joint_stock():
    stock = json.loads((x.release.HERE / "bookings.json").read_bytes())
    cases = x.release.gateway.paths(stock["gateway_preparation"])
    for total in (1, 2):
        _, sites, word, stocks = cases[total]
        source = x.EYE[:, int("".join(map(str, word)), 2)]
        fp, v = x.project_input(source, "mixed")
        np.testing.assert_allclose(fp, 2 / 3)
        colour, survival = x.release.gateway.alternating(
            x.release.measure.tensor(stocks).reshape((3,) * 3), 12
        )
        colour = colour.ravel() / np.sqrt(survival[-1])
        components = x.branches(v, colour, stock, sites, True)
        # Apply the actual local sector record as three successive independent
        # two-outcome pinches in full mark / colour space. Build its controlled
        # native forward and compensated return from different column paths.
        full = np.kron(v, colour)
        rho = np.outer(full, full.conj()).reshape(8, 27, 8, 27)
        for bit in (1, 2, 4):
            eq = (np.arange(8)[:, None] & bit) == (np.arange(8)[None, :] & bit)
            rho = rho * eq[:, None, :, None]
        for j in range(8):
            jm, fm = x.release.sequence(
                x.release.challenge(stock, sites, tuple(map(int, f"{j:03b}")))
            )
            block = rho[j, :, j, :]
            rho[j, :, j, :] = fm.conj().T @ jm @ block @ jm.conj().T @ fm
        rebuilt = sum(
            np.outer(np.kron(tag, c), np.kron(tag, c).conj()) for tag, c in components
        )
        np.testing.assert_allclose(rebuilt, rho.reshape(216, 216), atol=2e-13)
        assert np.allclose(np.diag(x.MIXED)[x.K == total], 2 / 3)
        s = x.probabilities(components, "coherent", 3 - 2 * total, "permutation")
        np.testing.assert_allclose(s[1].sum(), 0.5)
        assert np.isclose(s[1, 5 if total == 1 else 2].sum(), 0.125)


def test_opposite_word_fringe_and_orthogonal_daughter():
    for total, source, target in [(1, 4, 3), (2, 3, 4)]:
        sign = 3 - 2 * total
        v = x.EYE[:, source]
        _, mixed = x.project_input(v, "mixed")
        for z in (0, 0.27, np.pi / 2, np.pi):
            coherent = x.probabilities([(v, x.D)], "coherent", sign, "words", z)
            which = x.probabilities([(v, x.D)], "which site", sign, "words", z)
            assert np.isclose(coherent[1, target].sum(), 4 * np.sin(z / 2) ** 2 / 9)
            assert np.isclose(which[1, target].sum(), 2 * np.sin(z / 2) ** 2 / 9)
        for comp, tag in (
            ("coherent", 5 if total == 1 else 2),
            ("swapped partner", 6 if total == 1 else 3),
        ):
            hist = x.probabilities([(mixed, x.D)], comp, sign, "permutation")
            assert np.isclose(hist[1, tag, 0], 0.25)
            assert np.isclose(hist[1].sum(), 0.25)
            assert np.isclose(
                x.probabilities([(mixed, x.D)], comp, -sign, "words")[1].sum(), 0
            )


def test_both_labs_keep_all_denominators_and_distinguish_controls():
    a = json.loads((x.HERE / "results.json").read_bytes())
    for name, record in a["targets"].items():
        for lab in record["labs"]:
            for sel, arms in lab["inputs"].items():
                for name2, op in arms.items():
                    for direction, frames in op.items():
                        for frame, r in frames.items():
                            entry = r["first_formation_refusals_then_accepted"]
                            ref, acc = r["filter_refusal_accept"]
                            h = np.array(r["donor_transfer_tag_colour"])
                            assert sum(entry) == x.SHOTS and ref + acc == entry[-1]
                            assert h.shape == (2, 8, 2) and h.sum() == acc
                            assert r["wrong_total"] == 0
                            if name2 == "native uncoupled":
                                assert h[1].sum() == 0
                            if sel == "mixed" and name2 in (
                                "coherent",
                                "swapped partner",
                            ):
                                ratio = 0 if direction == "outward" else 0.25
                                lo, hi = r["transfer"]["interval"]
                                assert lo <= ratio <= hi

            r = lab["inputs"]["mixed"]["coherent"]["inward"]["permutation"]
            assert r["any_colour_pass"]["interval"][0] > 0.9998
            assert r["target_transfer_and_colour"]["count"] > 38_000
            for op, rates in (
                ("coherent", [0, 2 / 9, 4 / 9]),
                ("which site", [0, 1 / 9, 2 / 9]),
            ):
                data = lab["opposite_original_word_after_mixed_phase"][op]
                for k, p in zip(("zero", "quarter", "half"), rates, strict=True):
                    lo, hi = data[k]["target_and_transfer"]["interval"]
                    assert lo <= p <= hi
