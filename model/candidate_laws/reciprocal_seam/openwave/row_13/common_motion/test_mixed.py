"""Cross-check the public mixed ceilings and their attainable lower ends."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).parent


def test_public_mixtures():
    raw = (ROOT / "result.json").read_bytes()
    base = json.loads(raw)
    mixed = json.loads((ROOT / "mixed.json").read_bytes())
    assert mixed["source_sha256"] == sha256(raw).hexdigest()
    scale = mixed["unit"]
    for name in ("neutral", "positive"):
        a, m = base[name], mixed[name]
        share = F(m["achievable_ppm"], 10**6)
        paid = F(a["apart"]["mean_change_upper"], scale)
        assert share * paid <= F(1, 150) < (share + F(1, 10**6)) * paid
        assert share < F(m["cases"]["budget"]["upper_ppm"], 10**6)
        assert a["apart"]["exchange_deficit_upper"] < scale // 10**6
        for label, c in m["cases"].items():
            penalty = c["penalty"]
            x, y = (F(row[0]) - F(row[1]) / penalty for row in m["minimizing_moments"])
            upper = F(c["upper_ppm"], 10**6)

            def required(p):
                return (
                    (1 - p) * x
                    + p * y
                    - (penalty + y) * F(c["deficit_upper"], 3 * scale)
                )

            assert (
                required(upper - F(1, 10**6))
                < F(c["work_upper"], scale)
                <= required(upper)
            )
            if label == "connected_cost":
                assert c["work_upper"] == a["together"]["released_upper"]
                assert c["deficit_upper"] == a["together"]["exchange_deficit_upper"]
        assert a["together"]["first_transverse_whole_units"] >= 572174
