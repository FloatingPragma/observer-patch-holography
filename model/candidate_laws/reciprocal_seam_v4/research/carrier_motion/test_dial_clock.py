"""Forward checks are deliberately independent of the 43-line inversion."""

import json

import numpy as np
import pytest
from flint import acb, acb_mat, arb, ctx

from . import dial_clock as d

c = d.c
OUT = json.loads((c.w.HERE / "dial_clock.json").read_bytes())


def test_all_homes():
    rebuilt = d.generate()
    assert rebuilt["source"] == OUT["source"]
    np.testing.assert_allclose(rebuilt["common"], OUT["common"], rtol=0, atol=1e-8)
    for report in rebuilt["reports"]:
        assert sorted(report["offsets"].values()) == list(c.MARKS)
        assert report["accepted"] == 50
        assert report["rejected_margin"] > 0.037
        assert report["triangle_margin"] > 1.45e-5
        assert report["runner_up_lower"] > 1.633
        assert report["forecast"][-1][1] < 3e-5
        assert abs(report["monitored_at_19"] - report["held"][1]) > 0.012
        if report["early_max_error"] is not None:
            assert report["early_max_error"] > 0.032
        assert not report["common_possible"] and not report["own_possible"]


def test_anonymous_counts_only():
    census = d.cuts(OUT["reports"])
    assert census == OUT["joint_census"]
    assert census["all_contact_margin"] > 0.027
    assert census["rejected"] == 22 and census["least_rejected"] > 0.333
    assert [r["choices"] for r in census["passing"]] == [
        [1, 2, 2, 1, 2, 1, 1],
        [1, 2, 3, 2, 2, 1, 1],
    ]
    assert sum(len(v) for r in OUT["reports"] for v in r["counts"].values()) == d.COUNT
    for report in OUT["reports"]:
        word = report["contact_word"]
        # Neither the holder names nor the appointment codes carry information.
        tags = list(reversed(report["counts"]))
        counts = {i: np.asarray(report["counts"][k]) for i, k in enumerate(tags)}
        names = list(range(len(word))) * d.WIDTH
        assert d.synchronize(names, counts)["offsets"] == {
            i: report["offsets"][k] for i, k in enumerate(tags)
        }
        counts[1] = counts[0]
        with pytest.raises(ValueError, match="Ambiguous"):
            d.synchronize(names, counts)


def test_degenerate_frequencies():
    # An accidental relation is a reason to abstain.
    f = np.arange(1, 22) * 0.01
    with pytest.raises(ValueError, match="resonance"):
        d.identify(f, 1e-8)


def test_two_census_cuts():
    flags = (c.w.apparatus()[3] == 1).astype(int)
    third, fourth = flags[:, 2], flags[:, 3]
    _, middle, last = c.taps.native()

    def change(mask, gate):
        return np.linalg.norm(gate * mask[None, :] - gate * mask[:, None])

    assert change(fourth, middle) < 1e-12
    assert change(third + fourth, last) < 1e-12
    assert min(change(third, last), change(fourth, last)) > 1


def reduced():
    _, s, _, labels = c.w.apparatus()
    pos = (labels == 1).argmax(1)
    cost = (np.asarray(s.fluxes, dtype=int) ** 2).sum(1)
    reps = [np.flatnonzero(pos == i)[0] for i in range(7)]
    assert np.array_equal(cost, cost[reps][pos])
    U = acb_mat(np.eye(7, dtype=int).tolist())
    matrices = [U]
    for layer in s.layers:
        H = acb_mat(7, 7)
        for i, r in enumerate(reps):
            H[i, i] = acb(0, -arb(int(cost[r])) / 108)
            for gate in layer:
                j = int(pos[s.swaps[gate][r]])
                assert all(pos[s.swaps[gate][x]] == j for x in np.flatnonzero(pos == i))
                H[i, i] -= acb(0, arb.pi() / 4)
                H[i, j] += acb(0, arb.pi() / 4)
        U = H.exp() * U
    matrices.append(U)
    for t in range(2, c.FUTURE + 1):
        matrices.append(matrices[t // 2] * matrices[t - t // 2])
    return matrices


def test_input_enclosures():
    panels = d.inputs()[1]
    with ctx.workprec(140):
        M = reduced()
        for site, (_, _, (series, hit, joint), _, held, _, _) in enumerate(panels):
            p = abs(M[2][site, 6]) ** 2
            assert abs(p - arb(hit) / c.SCALE) < d.RATE
            assert all(
                abs(abs(M[n][site, 6]) ** 2 - arb(int(y)) / c.SCALE) < d.RATE
                for n, y in enumerate(series, c.WAIT)
            )
            assert all(
                abs(p * abs(M[n][site, site]) ** 2 - arb(int(y)) / c.SCALE) < d.RATE
                for n, y in enumerate(joint, c.WAIT)
            )
            assert all(
                abs(abs(M[n][site, 6]) ** 2 - arb(int(y)) / c.SCALE) < c.EPS
                for n, y in zip([19, 20, 21, 22, 23, c.FUTURE], held, strict=True)
            )


def test_forward_clocks_and_lifts():
    with ctx.workprec(140):
        z, R = reduced()[1].eig(right=True)
        q = [sum(abs(R[t, i]) ** 2 for t in range(7)) for i in range(7)]
        order = sorted(range(7), key=lambda i: abs(R[6, i]) ** 2 / q[i], reverse=True)
        phases = sorted(x.arg() for x in z)

        def std(x):
            return (sum((x[i] - x[j]) ** 2 for i, j in d.PAIRS)).sqrt() / 7

        length = min(
            std(phases[i:] + [a + 2 * arb.pi() for a in phases[:i]]) for i in range(7)
        )
        durations = []
        for h, r in enumerate(OUT["reports"]):
            weight = [abs(R[h, j]) ** 2 / q[j] for j in order]
            log_w = [a.log() for a in weight]
            t = length / std(log_w)
            durations.append(t)
            lo, hi = r["own_hit_reference"]
            assert lo < t < hi

            # Two gaps suffice with the independent forward enclosures.
            def aliases(j, log_w=log_w):
                phase = abs((z[order[0]] / z[order[j]]).arg())
                gap = abs(log_w[0] - log_w[j])
                assert 0 < gap < 4
                return [
                    x
                    for n in range(66)
                    for sign in (-1, 1)
                    if not (
                        (x := (2 * n * arb.pi() + sign * phase) / gap) < 0 or x > d.CAP
                    )
                ]

            assert all(not x.overlaps(y) for x in aliases(1) for y in aliases(2))
        assert OUT["common"][0] < durations[6] < OUT["common"][1]
        for (i, j), (lo, hi) in zip(d.PAIRS, OUT["own_ratios_i_over_j"], strict=True):
            assert lo < durations[i] / durations[j] < hi
            assert hi < 1 or lo > 1
