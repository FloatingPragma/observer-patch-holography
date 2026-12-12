"""Joint return and sharp exchange certify a colour pair across a booked cut."""

from hashlib import sha256
import json

from mpmath import iv
import numpy as np

from .acquire import HERE, opening

PANEL = HERE / "panel.json"
PANEL_HASH = "71d95f33c5ed6c373d122f914b36b440ebf4d4dd9558e7c71a6199d43007a2ea"


def weights():
    """B = P − I_colour/sqrt(3), with the identity blade omitted."""
    j = opening.j
    perm, words = opening.witness()
    sqrt3 = j.Z**5 + j.Z**-5
    a = -j.FIELD.one / sqrt3
    assert 1 + 3 * a + sqrt3 * (1 + a) == j.FIELD.zero
    shift = a - (7 - sqrt3) / (3 + sqrt3)
    out = []
    for w in words:
        v = list(w)
        for i, k in enumerate([2, 4, 6, 3]):
            v[i] += shift * k / 5
        out.append(v)
    return perm, out


def validate(panel):
    assert panel["manifest_sha256"] == opening.MANIFEST
    original, summary = opening.counts()
    assert panel["files"]["rows.u8"] == summary["rows_sha256"]
    assert panel["release"] == summary["release"]
    assert panel["all_signed"] == summary["held_signed_trials"]
    records = []
    sharp = np.zeros(3, dtype=int)
    for name, batch in panel["by_receiver_load"].items():
        c = np.array(batch["counts"]).reshape(2, 24, 24, 2)
        assert np.all((0 <= c[..., 1]) & (c[..., 1] <= c[..., 0]))
        assert batch["trials"] == c[..., 0].sum() == sum(batch["charge_counts"])
        records.append(c)
        sharp += batch["charge_counts"]
        x = batch["example"]
        a, b = x["left"], x["right"]
        assert a[3] == -b[3] == b[6] - a[6] and a[4] == b[4] == 0
        assert b[6] == {"0": 0, "2": -3}[name]
    pieces = np.zeros((2, *original.shape), dtype=int)
    pieces[..., [0, 2]] = np.array(records)
    assert pieces[..., 0].min() > 0
    counts = pieces.sum(axis=0)
    assert np.all(counts <= original)
    assert np.all(
        counts[..., 0] - counts[..., 2] <= original[..., 0] - original[..., 2]
    )
    assert sharp.sum() + panel["excluded_single_or_halo"] == panel["all_signed"]
    return np.concatenate(pieces), sharp


def record():
    iv.dps = 42
    raw = PANEL.read_bytes()
    assert sha256(raw).hexdigest() == PANEL_HASH
    panel = json.loads(raw)
    y, sharp = validate(panel)
    perm, w = weights()
    score, v = opening.statistic(y, w)
    # Three sharp frequencies (both tails) and a one-sided signed contrast.
    n = int(sharp.sum())
    pad = iv.sqrt(iv.ln(700) / (2 * n))
    rates = [iv.mpf(int(c)) / n for c in sharp]
    lo, hi = rates[0] - pad, rates[0] + pad
    floor = (score - iv.sqrt(v * iv.ln(700) / 2) - iv.mpf("1e-12")) * 15 / 2
    overlap = floor / hi
    assert overlap.a > iv.mpf(2) / 3 and overlap.b < 1
    # The sharp three-level bound is linear in the unconditioned overlap.
    inside = hi * iv.ln(3) - 3 * iv.ln(2) * (hi - floor)
    entropy = iv.mpf(0)
    for rate in rates:
        # Concavity of −p log p puts its minimum at one of the endpoints.
        ends = [-(rate + d) * iv.ln(rate + d) for d in (-pad, pad)]
        small, large = sorted(ends, key=lambda x: float(x.mid))
        assert small.b < large.a
        entropy += small
    assert inside.a > iv.mpf("0.44").b
    # The left and right signs together carry unit contrast weights
    # 2/12 per port. A 53-bit uniform draw changes a mean by ≤ 2^-53.
    l1 = sum(abs(opening.real(c)) for row in w for c in row) / 6
    assert (l1 / 2**53).b < iv.mpf("1e-12").a
    joint = -overlap * iv.ln(overlap) - (1 - overlap) * iv.ln((1 - overlap) / 8)
    gap = iv.ln(3) - joint
    box = opening.enclose
    return dict(
        release=panel["release"],
        manifest_sha256=opening.MANIFEST,
        panel_sha256=PANEL_HASH,
        corrected_ports=list(perm),
        trials=n,
        charges=[1, 0, -3],
        sharp_counts=sharp.tolist(),
        scale="billionths, outward bounds",
        sharp_pad=box(pad),
        signed_score=box(score),
        squared_ranges=box(v),
        colour=[box(lo)[0], box(hi)[1]],
        lower_limits=dict(
            unconditioned_overlap=box(floor),
            conditioned_overlap=box(overlap),
            colour_entropy_contribution_nats=box(inside),
            flux_shannon_nats=box(entropy),
            stock_nats=box(entropy + inside),
            log_dimension_contribution_nats=box(lo * iv.ln(3)),
            projected_entropy_gap_nats=box(gap),
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
