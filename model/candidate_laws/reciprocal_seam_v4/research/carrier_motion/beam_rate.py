"""From G's first passage to I's timing without identifying anyone's lapse."""

import json
from hashlib import sha256
from math import hypot, pi, sin
from pathlib import Path

HERE = Path(__file__).parent
PASSAGES = HERE / "beam_rate_passages.json"
METER = HERE / "beam_parity_score.json"
PIN = "3fc6c34de9302e5dcc09c9b2fa30809f471f580a9ec600532566168b62988b46"
REMOTE = "3b57543d76e18e79b30a67041e22dc4bd960c0f63e08eeb3920ef3fc506b8038"


def summarize(record, h):
    x = record["first_twelve"]
    assert (
        min(x) >= 0
        and record["later"] >= 0
        and abs(sum(x) + record["later"] - 1) < 1e-12
    )
    start = {"G": 2, "H": 3, "I": 1, "V": 3}[h]
    k = next(j for j, p in enumerate(x) if p)
    assert x[k + 1] > 0
    early = start + 3 * k
    mean = record["first_moment"]
    return {
        "first": early,
        "frequencies": x[k : k + 3],
        "mean": mean,
        "elapsed_spacing_ratio": round((mean - early) / 3, 11),
        "relative_variance": round(
            (record["second_moment"] - mean**2) / (mean - early) ** 2, 9
        ),
    }


def make():
    raw = json.loads(PASSAGES.read_bytes())
    remote = json.loads(METER.read_bytes())
    assert sha256(PASSAGES.read_bytes()).hexdigest() == PIN
    assert sha256(METER.read_bytes()).hexdigest() == REMOTE
    assert raw["plane"] == remote["inputs"]["matched_sources.json"]
    assert raw["probe"] == remote["inputs"]["beam_probe_contact.json"]
    assert raw["manifest_sha256"] == remote["manifest_sha256"]
    rows = raw["readings"]
    arms = {
        a: {h: summarize(x, h) for h, x in rows[a].items()}
        for a in ("selected", "remaining", "blank")
    }
    g = pi / 4
    w = hypot(g, 1 / 216)
    p = (g * sin(w) / w) ** 2
    for arm in arms.values():
        assert abs(arm["G"]["frequencies"][0] - p**2) < 1e-12
        assert abs(arm["H"]["mean"] - 3 / p) < 1e-11
        assert arm["V"]["mean"] == 12

    def slope(h):
        return 6 * (arms["selected"][h]["mean"] - arms["remaining"][h]["mean"])

    assert (
        arms["selected"]["G"]["frequencies"][:2]
        == arms["remaining"]["G"]["frequencies"][:2]
    )
    assert arms["selected"]["G"]["first"] == arms["remaining"]["G"]["first"] == 5
    out = {}
    for tag in ("both", "opposite", "GHI_only", "BFA_only"):

        def delta(h, tag=tag):
            return (
                rows[tag + "+"][h]["first_moment"] - rows[tag + "-"][h]["first_moment"]
            )

        predicted = {}
        for key, r in remote["receivers"].items():
            forecast = (
                slope("G") * r["transfers"][tag]["observed"] / r["switch_coefficient"]
            )
            assert abs(forecast - delta("G")) < 3e-5
            predicted[key] = round(forecast, 10)
        second = delta("G") * slope("I") / slope("G")
        assert abs(second - delta("I")) < 2e-11
        out[tag] = {
            "predicted_G": predicted,
            "measured_G": round(delta("G"), 11),
            "I_from_G": round(second, 12),
            "measured_I": round(delta("I"), 11),
        }
    return {
        "scope": "Single-home first vacancy including all misses. Independent cohorts. Times in continuing local writes. No physical lapse inferred.",
        "manifest_sha256": raw["manifest_sha256"],
        "passages_sha256": PIN,
        "meter_sha256": REMOTE,
        "arrival": arms,
        "mean_per_switch": {h: round(slope(h), 10) for h in "VHGI"},
        "fully_resolved_G": round(9 / p - 4, 10),
        "tail_bound_448": 3 * 64 * 0.0082**7 / (1 - 0.0082),
        "held": out,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
