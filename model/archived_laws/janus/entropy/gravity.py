"""Audit a shared entropy contrast and separately test the historical strength formula."""

from collections import Counter
from math import log, log2, pi
import json

from .check import ARMS, ROOT, D, load, reduce_words, scaled, plus, entropy, R

DATA = ROOT / "entropy"


def native_views():
    """Join digests of the second execution across opening arms."""
    receipts = {s: json.loads((DATA / f"views{s}.json").read_text()) for s in ARMS}
    ref = receipts["00"]
    assert len(set(ref["public"].values())) == 64
    for arm, doc in receipts.items():
        assert doc["arm"] == arm
        assert set(doc["public"]) == set(load(arm)[0])
        assert all(ref["public"][w] == h for w, h in doc["public"].items())
    rows = ref["masks"]
    assert len(rows) == 20 and all(len(row) == 9 for row in rows)
    assert Counter(x for row in rows for x in row) == ref["histogram"]
    assert rows[1][:4] == ["B", "BC", "BC", "ABC"]
    assert [
        (h, v + 1) for h, row in enumerate(rows) for v, s in enumerate(row) if s == "AB"
    ] == [(4, 5), (12, 6)]
    return rows


def contrast():
    """Vary only the correlation of the first two verdicts by changing opening probabilities."""
    arms = {s: load(s)[0] for s in ARMS[1:]}
    base = {}
    velocity = {}
    for s, table in arms.items():
        for w, p in table.items():
            assert w not in base
            # Denominator 8 * D. r = 1/2 - t. The equal-verdict arms each have weight 3/8 - t/4.
            equal = s[0] == s[1]
            base[w] = scaled(3 if equal else 1, p)
            velocity[w] = scaled(-2 if equal else 2, p)
    assert len(base) == 64 and plus(*base.values()) == (8 * D, 0)
    marginal = {}
    for mask in sorted(set(x for row in native_views() for x in row)):

        def label(w, slots=mask):
            return "".join(
                w[i : i + 3]
                for k, i in zip("ABC", (0, 3, 6), strict=True)
                if k in slots
            )

        p = reduce_words(base, label)
        v = reduce_words(velocity, label)
        sizes = Counter(map(label, base))
        assert len(set(sizes.values())) == 1
        if "AB" in mask:
            # For an arbitrary mixture, the arm is known from the verdicts.
            # Every arm leaves exactly the same conditional entropy on this view.
            per_arm = [reduce_words(table, label) for table in arms.values()]
            assert sum(map(len, per_arm)) == len(p)
            assert all(
                sorted(x.values()) == sorted(per_arm[0].values()) for x in per_arm
            )
            if mask == "AB":
                assert len(per_arm[0]) == 4 and set(per_arm[0].values()) == {
                    (D // 4, 0)
                }
        if "A" not in mask or "B" not in mask:
            assert set(v.values()) == {(0, 0)}

        def real(x):
            return (x[0] + R * x[1]) / (8 * D)

        slope = -sum(real(v[i]) * log(real(x)) for i, x in p.items())
        expected = log(3) / 2 if "AB" in mask else 0
        assert abs(slope - expected) < 1e-12
        initial = entropy(real(x) for x in p.values())
        end = entropy(real(plus(scaled(2, x), v[i])) / 2 for i, x in p.items())
        delta = end - initial
        assert abs(delta - (0.75 * log(3) - log(2) if "AB" in mask else 0)) < 1e-12
        marginal[mask] = dict(
            words=len(p),
            completions_per_word=next(iter(sizes.values())),
            entropy_slope=round(slope, 12) or 0.0,
            entropy_change_to_zero_correlation=round(delta, 12),
        )
    return marginal


def comparison():
    """External comparator only. CODATA 2022 in SI units. No Janus mass or gravitational reading."""
    h, c = 6.62607015e-34, 299792458
    mp, ump = 1.67262192595e-27, 0.00000000052e-27
    g, ug = 6.67430e-11, 0.00015e-11
    scale = h * c / (2 * pi * mp**2)
    raw = 2**127 + 136
    corrected = raw * 209 / 210
    obs = scale / g
    pred = scale / corrected
    # Linear uncertainty sum is a conservative propagation even with unknown covariance.
    u = ug + 2 * pred * ump / mp
    pasts = json.loads((ROOT / "hierarchy" / "pasts.json").read_text())
    counts = {r["home"]: r["rank_R3"] for r in pasts["checks"]}
    assert counts == {8: 127, 79: 124}
    return dict(
        CODATA_2022_inverse_coupling=obs,
        observed_log2=log2(obs),
        historical_inverse_coupling=corrected,
        G_raw_SI=scale / raw,
        G_corrected_SI=pred,
        relative_difference_ppm=(pred / g - 1) * 1e6,
        absolute_difference_over_linear_uncertainty=abs(pred - g) / u,
        ratio_if_local_rank_sets_G79_over_G8=(2 ** counts[8] + 136)
        / (2 ** counts[79] + 136),
        area_per_bit_over_reduced_compton_squared=4 * log(2) / corrected,
        shared_transfer_area_slope_over_reduced_compton_squared=-2 * log(3) / corrected,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(janus=contrast(), external=comparison()), indent=2, sort_keys=True
        )
    )
