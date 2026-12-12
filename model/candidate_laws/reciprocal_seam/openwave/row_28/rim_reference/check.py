"""One phase pair at exposure 1/2, exact arithmetic after the sampling allowance."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
ROOT = RS / "openwave/row_26/vacuum_release/resonant"
DIGESTS = {
    "readings.json": "dd3a7cb9f6be9f0aa9049c6fd936d72f61caadb5167bb8401d469ca83177064c",
    "modular/readings.json": "9f8195b69d3f5e971de57b570549fbff4b800e3972698c953316a3903d78ccc5",
    "modular/balance/readings.json": "c2e9130c40035ffd88ad8dfca57b942993d1d650065a209156cccf9ab403baef",
}
S = 2**38
N = 2**32
ERROR = Q(3, 10000)


def archive():
    data = []
    for name, digest in DIGESTS.items():
        b = (ROOT / name).read_bytes()
        assert sha256(b).hexdigest() == digest
        data.append(json.loads(b))
    source, rim, counts = data
    r = counts["run"]
    assert source["run"] == rim["run"] == r
    assert (r["level"], r["seed"], r["release"]) == (
        4,
        2026120113,
        "20261203-electric-seams-v1",
    )
    for path, key in [
        ("manifest.json", "manifest_sha256"),
        ("level4-seed2026120113.npz", "archive_sha256"),
    ]:
        assert sha256((RS / "runs" / path).read_bytes()).hexdigest() == r[key]
    assert counts["times"][0] == 0.5 and counts["shots"] == S and counts["steps"] == N
    bank = rim["rows"]["ordinary"]
    assert bank["joint"] == [[0.2] * 5] * 5 and bank["energy"] == 52
    # Verify multiplicities in each placement, and the phase test on every edge.
    ring = set(range(0, 1280, 256))
    moves = [p for p in source["shell"]["moves"] if set(p["edge"]) <= ring]
    for i in range(10):
        kinds = [
            0 if p["end"] == i else 1 if p["end"] is None else 2
            for p in moves
            if p["start"] == i
        ]
        assert sorted(kinds) == [0, 1, 1, 2, 2]
    for e in range(5):
        edge = {256 * e, 256 * ((e + 1) % 5)}
        flank = {(e - 1) % 5, (e + 2) % 5}
        counts_at_edge = []
        for p in moves:
            if set(p["edge"]) != edge:
                continue
            j, k = divmod(p["start"], 2)
            n = len(flank - {j, (j + 2 + k) % 5})
            assert n == (0 if p["end"] == p["start"] else 1 if p["end"] is None else 2)
            counts_at_edge.append(n)
        assert sorted(counts_at_edge) == [0] * 2 + [1] * 4 + [2] * 4
    lower = [p for p in moves if abs(p["write"]) == 4 and p["end"] is not None]
    assert sorted(p["start"] for p in lower) == list(range(10))
    assert all(
        p["start"] // 2 == p["end"] // 2 and p["start"] != p["end"] for p in lower
    )
    assert len({tuple(p["edge"]) for p in lower}) == 5
    # Smallest squared gap >= 2 F1 F4 (3-sqrt(5))/4.
    c = source["calibration"]
    assert c["one"][0] > 0.997 and c["four"][0] > 0.961
    assert Q(2237, 1000) ** 2 > 5
    assert 2 * Q(997, 1000) * Q(961, 1000) * (3 - Q(2237, 1000)) / 4 > Q(3, 5) ** 2
    return counts


def budget():
    # Two counts per opening. Hoeffding and a rational lower sum for exp(8).
    assert 2 * S * Q(4, 10**6) ** 2 > 8
    assert sum(Q(8**j, factorial(j)) for j in range(15)) > 2400
    t = Q(1, 2)
    release = t * Q(6, 50000) + t / N * (4320 * (2 + 57 * t) + 171 * t)
    monitor = t * Q(5, 100000) + t / N * (1800 * (2 + 8 * t) + Q(29, 2) * t)
    assert monitor < Q(263, 10**7)
    assert 2 * (release + monitor / Q(2, 5)) + Q(81, 10**7) < ERROR
    x, y = Q(3, 10), Q(12, 100)
    # Common inverse temperature log(3/2) > 2/5 in these units.
    assert (x - x**3 / 6) * (y - y**3 / 3) > Q(35, 1000)


def down(value):
    return (value * 10**6 // 1) / 10**6


def check(panel):
    if "projected_retained" in panel:
        assert panel["projected_retained"] > 0.16 and panel["filter_t"] <= 0.5
    _, a, b = panel["plus_counts"][0]
    assert 0 <= a <= S and 0 <= b <= S
    r = Q(a - b, S)
    bias = max(0, Q(8, 7) * (abs(r) - ERROR) - Q(1, 20))
    return dict(
        counts=[a, b],
        contrast=round(float(r), 9),
        shift_direction=("down" if r > 0 else "up") if bias else "unresolved",
        minimum_absolute_shift=down(bias),
        minimum_peak_joint_slope=down(2 * bias),
        minimum_peak_area_residual=down(Q(4, 5) * bias),
    )


def run():
    source = archive()
    budget()
    rows = {name: check(v) for name, v in source["results"].items()}
    assert len(rows) == 6
    assert abs(rows["uniform"]["contrast"]) < 0.000001
    assert rows["quiet_short"]["minimum_absolute_shift"] > 0.185
    assert rows["quiet_long"]["minimum_absolute_shift"] > 0.384
    return dict(
        run=source["run"],
        input_sha256=DIGESTS,
        shots=S,
        exposure="1/2",
        error=".00030",
        results=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions")
    result = json.dumps(run(), indent=1) + "\n"
    if parser.parse_args().verify:
        assert (HERE / "readings.json").read_text() == result
        print("Verified the rim, phase contrasts and entropy slope bounds.")
    else:
        print(result, end="")
