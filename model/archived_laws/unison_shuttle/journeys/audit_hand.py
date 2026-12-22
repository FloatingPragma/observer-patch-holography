"""Rebuild the non-exchanged clocks from receiver 1279, without link forecasts.

Supply the five survey directories in chronological study order. Comparisons
use the hand.json generated from receiver 0. No private seal outcomes enter.
"""

from hashlib import sha256
import json
from math import cos, fsum, log, sin, sqrt
from pathlib import Path
import sys

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader
from ...unison_spindle import clock
from ..transit import surveys
from . import audit

HERE = Path(__file__).parent


def segments(info):
    """Identify the stationary intervals solely from each home's own words."""
    T = info["passes"]
    words = sphere._codes(info).reshape(-1, T, 3)
    changed = words // 27 != words // 3 % 3
    exchanged = changed & ((words // 27 + words // 9 % 3) % 2 == 1)
    fired = changed.any(-1)
    eligible = fired & ~exchanged.any(-1)
    selected = []
    for home, end in zip(*np.where(eligible), strict=True):
        for k in np.flatnonzero(changed[home, end]):
            word = int(words[home, end, k])
            assert word in (27 * 2 + 4, 9 * 2 + 4)
        first = end
        while first > 0 and not fired[home, first - 1]:
            first -= 1
        assert not changed[home, first:end].any()
        # The last change is 0+2 -> 1+1. A stationary reading cannot
        # coincide with a tracked nonunit on this same closing label.
        assert words[home, end, -1] // 3 % 3 == 1
        selected.append((int(end), int(home), int(first)))
    return sorted(selected), fired.T


def settings(info, tape, selected):
    layout = reader.layout(info)
    sides = {}
    for e, (a, b) in enumerate(layout.pair):
        sides[a, b] = (e, 1)
        sides[b, a] = (e, -1)
    lo, hi = tape["lo"], tape["hi"]
    for end, home, first in selected:
        for t in range(first, end + 1):
            # The previous openings of a home refer to these same three
            # sides, even when its appointments have been reordered.
            turns = []
            samples = []
            for other in tape["lab"][t, home]:
                e, orientation = sides[home, other]
                theta = orientation * (lo[t, e] - hi[t, e]) / sqrt(12)
                H = ports.H[layout.port[e]]
                turns.append(
                    np.eye(5) + 1j * sin(theta) * H + (cos(theta) - 1) * (H @ H)
                )
                for j in range(max(0, t - 8), t):
                    samples.append(((lo[j, e] + hi[j, e]) / 2) ** 2 - 3)
            u = max(0.0, fsum(samples) / len(samples)) if samples else 0.0
            yield (t, home), (u / (u + 3), turns)


def predict(home, steps, uniform):
    h = np.tile(reader.RESET[:, None], (1, 6))
    for x, turns in steps:
        angle = clock.LOW * np.array([1.0, 0.0, 0.5, 1 - x / 2, 1 + x / 2, uniform])
        axis = clock.AXIS @ h[:3]
        h[:3] = axis + (h[:3] - axis) * np.exp(-1j * angle)
        h[3:] *= np.exp(-1j * clock.RHO * angle)
        for turn in turns:
            h = turn @ h
    np.testing.assert_allclose(np.linalg.norm(h, axis=0), 1.0, atol=1e-12, rtol=0)
    phase = -1j if home % 2 else 1
    return (abs(h[0] + phase * h[3]) ** 2 / 2).tolist()


def statistics(p, signs):
    assert np.all((0 < p) & (p < 1))
    logs = np.log(np.where(signs[:, None] == 1, p, 1 - p))
    ratios = [fsum(logs[:, 0] - v) for v in logs.T[1:]]
    q = p[:, 0]
    kl = [
        fsum(q * np.log(q / v) + (1 - q) * np.log((1 - q) / (1 - v))) for v in p.T[1:]
    ]
    count = np.count_nonzero(signs == 1)
    pmf = np.zeros(len(q) + 1)
    pmf[0] = 1
    for j, prob in enumerate(q, 1):
        pmf[1 : j + 1] = pmf[1 : j + 1] * (1 - prob) + pmf[:j] * prob
        pmf[0] *= 1 - prob
    tail = min(1.0, 2 * fsum(pmf[: count + 1]), 2 * fsum(pmf[count:]))
    return dict(ratios=ratios, kl=kl, tail=tail)


def history(root):
    info, tape, digest, hands = surveys.open_survey(root, 1279, with_hands=True)
    selected, fired = segments(info)
    data = dict(settings(info, tape, selected))
    assert len(data) == sum(t - a + 1 for t, _, a in selected)
    uniform = fsum(1 - x / 2 for x, _ in data.values()) / len(data)
    readings = []
    for end, home, first in selected:
        local = (data[j, home] for j in range(first, end + 1))
        readings.append(
            dict(
                label=end + 1,
                home=home,
                first=first + 1,
                p=predict(home, local, uniform),
            )
        )
    np.testing.assert_array_equal(abs(hands), fired)
    for r in readings:
        r["sign"] = int(hands[r["label"] - 1, r["home"]])
    probabilities = np.array([r["p"] for r in readings])
    outcomes = np.array([r["sign"] for r in readings])
    trips = audit.excursions(*audit.reconstruct(info, tape))
    route = {(r["start"] + j, h) for r in trips for j, h in enumerate(r["homes"])}
    times = {t for t, _ in route}
    return dict(
        manifest=digest,
        readings=readings,
        uniform=uniform,
        during=sum(r["label"] in times for r in readings),
        on_path=sum((r["label"], r["home"]) in route for r in readings),
        **statistics(probabilities, outcomes),
    )


def run(*roots):
    rows = {}
    for name, root in zip(audit.SEEDS, roots, strict=True):
        rows[name] = history(root)
        print(
            name,
            len(rows[name]["readings"]),
            "stationary readings",
            file=sys.stderr,
            flush=True,
        )
    return dict(
        plan=sha256((HERE / "HAND_PLAN.md").read_bytes()).hexdigest(), histories=rows
    )


def verify(result):
    other = json.loads((HERE / "hand.json").read_bytes())
    assert (
        result["plan"]
        == other["plan"]
        == sha256((HERE / "HAND_PLAN.md").read_bytes()).hexdigest()
    )
    assert other["survey"] == sha256((HERE / "survey.json").read_bytes()).hexdigest()
    assert set(result["histories"]) == set(other["histories"]) == set(audit.SEEDS)
    assert other["alternatives"] == ["frozen", "half", "slow", "fast", "uniform"]
    threshold = log(25 / 0.01)
    assert other["threshold"] == threshold
    for name, row in result["histories"].items():
        expected = other["histories"][name]
        assert row["on_path"] == 0
        assert row["manifest"] == expected["manifest"]
        assert (
            row["during"] == expected["during"]
            and row["on_path"] == expected["on_route"]
        )
        assert sum(r["home"] == 0 for r in row["readings"]) == expected["home0"]
        p = np.array([r["p"] for r in row["readings"]])
        signs = np.array([r["sign"] for r in row["readings"]])
        assert np.count_nonzero(signs == 1) == expected["plus"]
        independent = statistics(p, signs)
        error = []
        for r, k in zip(row["readings"], expected["readings"], strict=True):
            assert all(
                r[field] == k[field] for field in ("label", "home", "first", "sign")
            )
            error.extend(abs(np.array(r["p"]) - k["p"]))
        error.extend(
            [
                abs(fsum(p[:, 0]) - expected["expected"]),
                abs(row["uniform"] - expected["uniform"]),
            ]
        )
        for key in ("ratios", "kl", "tail"):
            error.extend(np.atleast_1d(abs(np.array(independent[key]) - expected[key])))
            error.extend(np.atleast_1d(abs(np.array(row[key]) - expected[key])))
        for a, b in zip(independent["ratios"], expected["ratios"], strict=True):
            assert (a > threshold, a < -threshold) == (b > threshold, b < -threshold)
        assert (independent["tail"] < 0.01 / 5) == (expected["tail"] < 0.01 / 5)
        assert np.all(np.isfinite(error)) and max(error) < 1e-9
        print(name, "maximum discrepancy", max(error))


if __name__ == "__main__":
    verify(run(*map(Path, sys.argv[1:])))
