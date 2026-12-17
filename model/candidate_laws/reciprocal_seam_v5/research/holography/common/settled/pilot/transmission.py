"""One supplied charge crossing a neutral v5 fork at matched incident intensity."""

import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx

from ...... import dynamics as law
from ..relay import check

HERE = Path(__file__).resolve().parent
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
FORK = "5cc55fb3b2e8f6fb2c2df29b631fab140f9583c2e4ee43d72348e034eb8ae61a"
A, B, C, D, E = range(5)
EDGES = ((E, A), (A, B), (A, C), (B, D))
LABELS = (1, 5)


def registration():
    meta = json.loads((check.HERE / "receipt.json").read_text())
    assert meta["inputs"]["manifest"] == PIN
    manifest = HERE.parents[4] / "cloud/receipts/level202-r13952/manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == PIN
    rows = np.load(check.HERE / "examples.npz", allow_pickle=False)["fork"]
    assert sha256(rows.tobytes()).hexdigest() == FORK == meta["fork"]["records_sha256"]
    names = set(rows["index"].flatten().tolist())
    extra = set()
    corners = Counter()
    ranks = Counter()
    example = None
    for row in rows:
        cs = [check.contacts(x) for x in row]
        ea, ab, ac = cs[A]
        if ab[3] != 0:
            continue
        assert ab[2] == 1 and check.charge(cs[A][:-1]) == 0
        assert ea[1] not in names and ea[1] >= 0
        extra.add(ea[1])
        assert ea[0] < ab[0] < min(ac[0], cs[B][-1][0])
        assert (
            cs[B][-2][0] == ab[0]
            and cs[C][-1][0] == ac[0]
            and cs[B][-1][0] == cs[D][-1][0]
        )
        ranks[ea[-1]] += 1
        if example is None:
            example = {
                "ABCD": row["joined"]["k"].tolist(),
                "E_joined_index": ea[1],
                "service_order_keys": [ea[0], ab[0], ac[0], cs[B][-1][0]],
            }
        background, name = check.verify("fork", row)
        assert not background
        corners[name] += 1
    assert (
        len(extra) == sum(corners.values()) == 249
        and corners == meta["fork"]["categories"]["0"]
    )
    return {
        "manifest": PIN,
        "fork_rows_sha256": FORK,
        "panels": len(extra),
        "earlier_A_field": {str(k): v for k, v in ranks.items()},
        "archive_corners": dict(corners),
        "first": example,
    }


def coefficients(q):
    # A/B pulse coefficients after removing the common potential of the nearer site.
    g = arb.pi() / 4
    e = arb(q * q) / 108
    w = (g * g + e * e / 4).sqrt()
    f = acb(0, -g - e / 2).exp()
    t = f * acb(0, g * w.sin() / w)
    a = f * acb(w.cos(), e * w.sin() / (2 * w))
    p = abs(t) ** 2
    r = 1 - p
    assert abs(r - abs(a) ** 2) < 1e-44
    incident = [p * r + p * r**3, p * p * r, p * p * r, p**3, r * r + p * p * r * r]
    assert abs(sum(incident) - 1) < 1e-44
    base = p * incident[A] + r * incident[B] + incident[D]
    alpha = acb(1, -1) / 2
    k = (alpha, alpha / 2, alpha, alpha.conjugate())
    c = 2 * p * p * r * r * acb(0, -3 * e).exp() * a.conjugate()
    hit = [base + (c * m).real for m in k]
    assert hit[A] > hit[B] > hit[D] and abs(hit[A] - hit[C]) < 1e-45
    return incident, p * p, base, hit


def protocol(label):
    # The first extra offer sees two singles. All source tapes remain in the
    # registered primary channel, grouped by the neutral terminal only for proof.
    out = law.primary((4, 0, 0, 0, label), EDGES, (0,) * 4)
    unassisted = law.primary((4, 0, 0, 0), EDGES[1:], (0,) * 3)
    groups = {}
    for (word, links, tape), amplitude in out.items():
        assert word[E] == label and links == (0,) * 4 and tape[0][2:4] == (1, 1)
        # Reindex the edge list for the bare comparison. The report does not
        # depend on a global timestamp.
        assert unassisted[word[:4], links[1:], tape[1:]] == amplitude
        assert tape[-1][2:4] == (int(word.index(4) in (B, D)), 0)
        assert abs(abs(amplitude) ** 2 - 0.25) < 1e-14
        groups[word.index(4)] = word
    assert len(groups) == len(out) == len(unassisted) == 4
    return groups


def rounded(x):
    y = round(float(x), 12)
    assert abs(x - arb(str(y))) < arb("1e-12")
    return y


def readings(q):
    incident, first, erased, p = coefficients(q)
    return {
        "prob_before_second_AB_ABCDE": list(map(rounded, incident)),
        "first_BD": rounded(first),
        "second_BD_ABCD": list(map(rounded, p)),
        "second_if_AB_input_marked": rounded(erased),
        "fair_inside_minus_outside": rounded((p[B] + p[D] - p[A] - p[C]) / 2),
        "worst_drop": rounded(p[A] - p[B]),
    }


def run():
    assert __debug__
    reg = registration()
    with ctx.workprec(192):
        q1, q5 = [law.Q[t] for t in LABELS]
        assert (q1, q5) == (1, -3)
        for label in LABELS:
            protocol(label)
        a, b = coefficients(q1)[3], coefficients(q5)[3]
        h = a[B] - a[D]
        k = b[B] - b[D]
        w = k / (h + k)
        hits = [w * (1 - x) + (1 - w) * y for x, y in zip(a, b, strict=True)]
        drop = hits[A] - hits[B]
        assert abs(hits[A] - hits[C]) < 1e-42 and abs(hits[B] - hits[D]) < 1e-42
        assert 0 < w < 1 and drop > arb("0.01034")
        assert a[A] - a[B] > arb("0.03123") and b[A] - b[B] > arb("0.03019")
        return {
            "registration": reg,
            "positive": readings(q1),
            "negative": readings(q5),
            "two_detector_comparison": {
                "weight_positive_outside": rounded(w),
                "conditional_ABCD": list(map(rounded, hits)),
                "response_per_unit_x": rounded(-drop),
                "entropy_slope_over_drop": rounded(arb(2).log() / drop),
            },
        }


if __name__ == "__main__":
    (HERE / "result.json").write_text(json.dumps(run(), indent=2) + "\n")
