"""Extract work contrasts from the saved finite bank before scoring prior predictions."""

import json
import math
import numpy as np

from .bank import ARMS, BASE, HERE, MANIFEST, SCALE, digest

LINKS = np.arange(10)
PREFIX = (LINKS < np.asarray(ARMS)[:, None]).astype(float)
MODES = (
    np.cos(
        2 * np.pi * np.arange(6)[:, None, None] * (LINKS[None, :] - LINKS[:, None]) / 10
    )
    / 10
)


def clock(ref):
    """Read transfer probabilities without using the supplied coefficient."""
    p, q = (np.array(ref[key]) / SCALE for key in ("neutral", "lower"))
    t = 2 * np.arcsin(np.sqrt(p))
    np.testing.assert_allclose(t, [1, 2, 3], atol=1e-10, rtol=0)
    gap = 2 * math.acos(math.sqrt(q[1] / (4 * q[0]))) / t[0]
    detuning = math.sqrt(gap**2 - 1)
    predicted = math.sin(gap * t[2] / 2) ** 2 / gap**2
    assert abs(predicted - q[2]) < 1e-6
    return dict(
        lower=q.tolist(),
        inferred_divisor=round(ref["squared_difference"] / detuning, 9),
        check_third=round(predicted, 10),
    )


def reconstruct(bank, b):
    # A prefix reflected in the opposite turn is a suffix here.
    # Reversing both signs leaves the response unchanged in the weak limit.
    def prefixes(turn, length):
        return bank[turn][ARMS.index(length)]

    p = [np.zeros(10)]
    for j in range(1, 11):
        if j in (1, 2, 4, 5, 7, 10):
            p.append(prefixes(b, j))
        else:
            p.append(prefixes(b, 10) - prefixes(-b, 10 - j)[::-1])
    # Rows now denote input links. The two unused measured routes test linearity.
    transfer = np.diff(p, axis=0)
    residual = float(np.max(abs(PREFIX @ transfer - bank[b])))
    removed = np.einsum("kij,ij->k", MODES, np.eye(10) - transfer)
    assert removed[0] > 0
    half = int(np.flatnonzero(removed[1:] <= removed[0] / 2)[0] + 1)
    return removed, half, residual


def decode(data):
    assert data["inputs"]["manifest_sha256"] == MANIFEST
    assert data["inputs"]["arms"] == ARMS
    assert data["work_scale_x18"] == data["reference_scale"] == SCALE
    clocks = {d: clock(v) for d, v in data["reference"].items()}
    assert set(clocks) == {"18", "36"}
    for d in clocks:
        assert abs(clocks[d]["inferred_divisor"] / int(d) - 1) < 1e-6
    packets = {}
    parked = 0.0
    for h in data["trials"]:
        dose = h["dose"]
        key = h["divisor"], h["cut"], h["turn"], dose
        assert key not in packets
        denom = dose / (2 * SCALE)
        packets[key] = (np.array(h["driven"]) - h["blank"]) * denom
        direct = (np.array(h["parked"]) - h["parked_blank"]) * denom
        parked = max(parked, float(np.max(abs(direct - PREFIX))))
    assert len(packets) == 24 and parked < 1e-6
    results = []
    for div in (18, 36):
        for cut in (24, 32):
            large, small = [
                {b: packets[div, cut, b, d] for b in (-1, 0, 1)} for d in (2000, 4000)
            ]
            extrap = {b: 2 * small[b] - large[b] for b in large}
            for b in large:
                y, k, check = reconstruct(extrap, b)
                assert check < 1e-5
                finite = []
                for raw in (large, small):
                    values, crossed, _ = reconstruct(raw, b)
                    assert crossed == k
                    finite.append(values.round(9).tolist())
                margin = min(abs(y[1 : k + 1] - y[0] / 2))
                results.append(
                    dict(
                        divisor=div,
                        cut=cut,
                        turn=b,
                        half=k,
                        removed=y.round(9).tolist(),
                        finite=finite,
                        half_margin=round(float(margin), 9),
                        held_error=round(check, 10),
                    )
                )
    return dict(reference=clocks, parked_error=round(parked, 10), results=results)


def score(data):
    path = BASE / "exposure.json"
    prior = json.loads(path.read_bytes())
    assert prior["manifest_sha256"] == MANIFEST
    assert (prior["duration"], prior["step"], prior["inverse_rise"]) == (64, 1 / 8, 0.2)
    assert prior["records_sha256"] == digest(BASE / "records.json")
    targets = {
        (int(18 / r["electric_rate"]), r["bias"]): r for r in prior["predictions"]
    }
    arms = {(r["divisor"], r["turn"], r["cut"]): r for r in data["results"]}
    worst = cutoff = 0.0
    for (d, b, cut), r in arms.items():
        goal = targets[d, abs(b)]
        y = np.asarray(r["removed"])
        assert r["half"] == goal["midpoint_half_bin"]
        worst = max(worst, float(np.max(abs(y - goal["midpoint_reduction"]))))
        cutoff = max(cutoff, float(np.max(abs(y - arms[d, b, 32]["removed"]))))
    assert worst < 3e-5 and cutoff < 1e-5
    for d in (18, 36):
        y = arms[d, 0, 32]["removed"]
        assert (y[2] > y[0] / 2) == (d == 18)
    return data | dict(
        manifest_sha256=MANIFEST,
        records_sha256=digest(HERE / "records.json"),
        predictions_sha256=digest(path),
        worst_error=round(worst, 9),
        cut_error=round(cutoff, 9),
    )


def report():
    return score(decode(json.loads((HERE / "records.json").read_bytes())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps(report(), indent=2))
