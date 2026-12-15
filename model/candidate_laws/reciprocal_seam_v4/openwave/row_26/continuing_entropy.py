"""Sensitivity of tag entropy in one continuing GH preparation, without refreshing GH."""

from fractions import Fraction as F
from math import lcm
from hashlib import sha256
import json
from pathlib import Path

from ..row_27 import live_tags as e

OUT = Path(__file__).with_suffix(".json")
BASE = F(1, 3)


def mix(a, r, other):
    (d, s), (b, t) = r, other
    x, y = F(a).as_integer_ratio()
    common = lcm(s, t)
    out = {}
    for h, (u, v) in d.items():
        e.add(out, h, (common // s) * x * u, (common // s) * x * v)
    for h, (u, v) in b.items():
        e.add(out, h, (common // t) * (y - x) * u, (common // t) * (y - x) * v)
    return e.reduced(out, common * y)


def advance(rho, a):
    """Average over a hidden fresh D label, retain G,H,I between visits."""
    fresh = e.clear(rho, "D")
    rho = e.gate(fresh, "DG")
    rho = e.clear(rho, "D")
    rho = e.gate(rho, "GH")
    # A fixed local channel on H that retains a fraction a of every
    # traceless contrast. The return setting is averaged over.
    rho = mix(a, rho, e.clear(rho, "H"))
    return e.gate(rho, "GI")


def odd(rho, edge):
    d, s = rho
    crossed = ({e.swap(p, edge): v for p, v in d.items()}, s)
    return (e.tr(rho) - e.tr(crossed)) / 2


def probe(rho):
    # Explicitly average a tagged input with its own test via the same
    # second moment as the two-tag experiment. No entropy formula is used.
    tagged = e.label(rho, "D", True)
    return BASE + e.tr(e.hit(e.gate(e.gate(tagged, "DG"), "GH"), "H"))


def follow(a, count):
    lo, hi = e.start(1), e.start(3)
    history = []
    total = F(0)
    for j in range(count):
        x, y = [3 * (odd(hi, k) - odd(lo, k)) for k in ("GH", "GI")]
        f, g = probe(lo), probe(hi)
        assert 6 * (g - f) == x / 2 and f + g == 1
        total += x
        lo, hi = advance(lo, a), advance(hi, a)
        pair = [3 * (odd(hi, k) - odd(lo, k)) for k in ("GH", "GI")]
        rem = pair[0] + a * pair[1] / 2
        assert rem == a * x / 4 + a * y / 2
        assert total * (1 - a / 4) == 1 - rem
        history.append(
            dict(
                turn=5 * j + 2,
                low_match=f,
                high_match=g,
                match_slope_per_s=x / 2,
                GH_at_next_send=pair[0],
                GI_at_next_send=pair[1],
                residual_in_log_two=1 - total / 2,
            )
        )
    return history


def report():
    data = e.OUT.read_bytes()
    tag = json.loads(data)
    assert tag["manifest_sha256"] == e.reg.DIGEST
    rows = []
    for name, a in [
        ("unread", F(1)),
        ("random_basis", F(1, 4)),
        ("reset", F(0)),
        ("traceless_unitary_average", F(-1, 8)),
    ]:
        samples = follow(a, 5)
        if a == 0:
            for n, r in enumerate(samples[:2], 1):
                for key, k in [("low_match", 0), ("high_match", 2)]:
                    assert r[key] == BASE + F(tag["trials"][k]["observed"][f"F{n}"])
        rows.append(
            dict(
                setting=name,
                retention=a,
                readings=samples,
                limiting_residual_in_log_two=1 - 2 / (4 - a),
            )
        )
    return dict(
        scope="Sum of marginal trit entropies. Only the end question is needed on each repeated preparation.",
        manifest_sha256=tag["manifest_sha256"],
        tags_sha256=sha256(data).hexdigest(),
        fresh_source_on_every_send=dict(
            match_slope_per_s="1/2", residual_after_two="0"
        ),
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
