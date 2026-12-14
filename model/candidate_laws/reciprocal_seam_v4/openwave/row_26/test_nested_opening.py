"""Check the projection, contact gains and the signed-source escape separately."""

from collections import Counter
import json
from math import log

from ....reciprocal_seam.electric import swap_term
from . import nested_opening as n

Q = n.Q


def test_nested_receipt_and_erasure():
    r = n.run()
    assert r == json.loads(n.OUT.read_bytes())
    assert r["release"] == "20261203-electric-seams-v1"
    entries = [data["multiplicities"] for data in r["records"].values()]
    # At fixed first orientation: a guard extreme forces the second orientation.
    a, b, c = entries
    assert list(a.values()) == [24, 240, 240, 24]
    assert Counter(b.values()) == {24: 2, 120: 4}
    assert Counter(c.values()) == {4: 2, 20: 6, 100: 4}
    assert all(sum(table.values()) == 528 for table in entries)
    erased = r["three_erase_second_opening"]
    for i, count in a.items():
        assert count == erased[i] * (2 if i[2] == "1" else 1)
    for data, divisor in zip(r["records"].values(), (10, 5, 5), strict=True):
        assert abs(data["modular_change"] - log(divisor) / 264) < 1e-12
        assert 0 < data["entropy_change"] < data["modular_change"]
        assert (
            abs(
                data["modular_change"]
                - data["entropy_change"]
                - data["relative_entropy"]
            )
            < 2e-12
        )


def test_two_guard_signs_all_eleven_transfers():
    r = n.run()
    records = r["records"]
    # Each guard is paired with a separate upper pilot, before any free release.
    odd = []
    for load in n.OPTIONS:
        same = sum(swap_term(s, 4).left == s for s in load)
        odd.append((1 - Q(same, len(load))) / 2)
    assert odd == [Q(1, 2), Q(2, 5), Q(1, 2)]
    for w in records["6"]["multiplicities"]:
        shared, private = [10 * (odd[int(w[i])] - odd[1]) for i in (3, 5)]
        assert shared in (0, 1) and private in (0, 1)
        for code, cut, predicted in zip(
            ("3", "5", "6"),
            n.CUTS,
            (
                24 * 10 ** (1 - int(shared)),
                24 * 5 ** (1 - int(shared)),
                4 * 5 ** (2 - int(shared + private)),
            ),
            strict=True,
        ):
            word = "".join(w[i] for i in cut)
            assert records[code]["multiplicities"][word] == predicted
    # A transfer of one guard extreme at fixed first and second signs
    # can change both smaller readings while total guard energy agrees.
    assert (
        records["6"]["multiplicities"]["020120"]
        == records["6"]["multiplicities"]["020021"]
    )
    assert (
        records["3"]["multiplicities"]["021"]
        == 10 * records["3"]["multiplicities"]["020"]
    )


def test_nonnegative_material_and_signed_escape():
    r = n.run()
    assert r["changes_extreme_guard"] == ["1/264", "0"]
    assert set(r["positive_bond_changes_from_1597173357"].values()) == {"27/880"}
    # ln 2 > 2(1/3 + 1/81 + 1/1215), from its positive atanh series.
    assert (
        2 * (Q(1, 3) + Q(1, 81) + Q(1, 1215)) / 264 > Q(262, 100000) > 2 * Q(13, 10000)
    )
    # Diagnostic flat balls with R=1,2,3. Supports at radii 0,1,2
    # use w=(R^2-u^2)/R for u<R and absorb the common gain.
    a, b = log(10) / 264, log(5) / 264
    terms = (a, (b - 2 * a) * 2 / 3)
    weights = [*terms, (b - 3 * a - Q(8, 3) * terms[1]) * 3 / 5]
    assert weights[1] < 0
    for radius, target in zip((1, 2, 3), (a, b, b), strict=True):
        value = sum(
            max(radius**2 - u**2, 0) * v / radius for u, v in enumerate(weights)
        )
        assert abs(value - target) < 1e-15


def test_private_guard_positive_shell():
    # Reweight a single opening pair. Both signs and both inner laws agree.
    words = n.run()["records"]["6"]["multiplicities"]
    counts = {tuple(map(int, k)): v for k, v in words.items()}
    start = n.trial(counts, n.REFERENCE)
    stop = dict(start)
    stop[0, 2, 0, 1, 2, 1] -= Q(1, 264)
    stop[0, 2, 0, 1, 2, 0] += Q(1, 264)
    assert min(stop.values()) > 0
    for cut in n.CUTS[:2]:
        assert n.marginal(start, cut) == n.marginal(stop, cut)
    contrast = n.response(counts, start, stop)["modular_change"]
    weight = log(5) / 264 * 3 / 5
    assert weight > 0
    assert abs(contrast - weight * (3**2 - 2**2) / 3) < 1e-12


def test_retained_outcome_and_conditional_arms():
    receipt = n.run()
    c = receipt["retained_centres"]
    assert (c["partitions"], c["match_five"], c["match_six"]) == (2**2 * 15**2, 4, 1)
    counts = {
        tuple(map(int, w)): z
        for w, z in receipt["records"]["6"]["multiplicities"].items()
    }
    ref = n.trial(counts, n.REFERENCE)
    held = n.trial(counts, n.HELD)

    def entropy(p):
        return -sum(v * log(v) for v in p.values())

    def conditional(p):
        parts = []
        for y in (0, 2):
            reduced = n.marginal({w: v for w, v in p.items() if w[2] == y}, n.CUTS[0])
            z = sum(reduced.values())
            parts.append((float(z), entropy({x: v / z for x, v in reduced.items()})))
        return parts

    # The orientation is an outcome. Changing its odds while retaining
    # conditional laws changes the bulk entropy by a second-order term.
    bias = {w: v * (Q(3, 2) if w[2] else Q(1, 2)) for w, v in ref.items()}
    assert sum(bias.values()) == 1
    assert [s for _, s in conditional(bias)] == [s for _, s in conditional(ref)]
    assert (
        abs(
            entropy(n.marginal(ref, n.CUTS[1]))
            - entropy(n.marginal(bias, n.CUTS[1]))
            - c["biased_y_bulk_loss"]
        )
        < 1e-12
    )

    def change(p):
        return entropy(n.marginal(p, n.CUTS[1])) - entropy(n.marginal(ref, n.CUTS[1]))

    assert abs(conditional(held)[0][1] - conditional(ref)[0][1] - change(held)) < 1e-14
    # Fixed sign weights. One conditional reading changes twice as much
    # as the combined record, the opposite arm cannot resolve this transfer.
    asym = ref.copy()
    asym[0, 2, 0, 1, 2, 1] -= Q(1, 264)
    asym[0, 2, 0, 0, 2, 1] += Q(1, 264)
    assert change(asym) > 0.005
    assert conditional(asym)[1] == conditional(ref)[1]
    assert (
        abs(conditional(asym)[0][1] - conditional(ref)[0][1] - 2 * change(asym)) < 1e-14
    )

    # At the ordinary reference verify all elementary transfers via
    # the normalized conditional derivative within each arm.
    mass = n.marginal(ref, (2,))
    assert mass == {(0,): Q(1, 2), (2,): Q(1, 2)}
    for w in counts:
        if w == next(iter(counts)):
            continue
        delta = {u: int(u == w) - int(u == next(iter(counts))) for u in counts}
        slopes = []
        for y in (0, 2):
            sector = {u for u in ref if u[2] == y}
            rate = sum(delta[u] for u in sector)
            grad = n.marginal(
                {u: 2 * delta[u] - 4 * ref[u] * rate for u in sector}, n.CUTS[0]
            )
            sub = n.marginal({u: 2 * ref[u] for u in sector}, n.CUTS[0])
            slopes.append(-sum(grad[x] * log(sub[x]) for x in grad))
        pred = log(5) * sum(d * (u[3] != 1) for u, d in delta.items())
        assert abs(sum(slopes) / 2 - pred) < 1e-14
