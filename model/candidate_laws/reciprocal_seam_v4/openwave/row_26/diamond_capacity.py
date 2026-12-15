"""Count the entire consultation intervals from observer 0's first receipts."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...source import RUNS

OUT = Path(__file__).with_suffix(".json")
CENTRE = 1200
HALVES = (8, 64, 1024)
FILES = {
    2582: (
        "51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1",
        "17f9af9e78aa88b39f36c959d5cb8cc9c03ea14948d8ddb1e407eda6ee744350",
    ),
    3000: (
        "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
        "678481eca82ea952d3d9fc9c170af75d252f8dd8d711c2205dca4f3813f22318",
    ),
}


def shells(radius):
    directory = RUNS if radius == 2582 else RUNS / "level202-r3000"
    m = json.loads((directory / "level202-central.json").read_bytes())
    assert m["release"] == "20261203-electric-seams-v1" and m["base_seed"] == 2026120202
    assert int(m["observer_native_address"]) - int(m["key_offset_base"]) == 1597151118
    assert m["last_exact_version"] == radius == m["first_halo_version"] - 1
    archive = directory / m["journal"]
    assert (
        sha256(archive.read_bytes()).hexdigest()
        == m["journal_file_sha256"]
        == FILES[radius][1]
    )
    with np.load(archive, allow_pickle=False) as z:
        freq = np.bincount(z["version_delta"].cumsum(dtype=np.int32))
    assert len(freq) == radius + 1 and freq[0] == 1 and min(freq) > 0
    assert freq.sum() == m["origin_count"]
    return freq


def interval(freq, half, centre=CENTRE):
    assert 0 <= centre - half <= centre + half < len(freq)
    return sum(int(freq[d]) * (2 * (half - d) + 1) for d in range(half + 1))


def lower_error(counts):
    """Two disjoint possibilities for the ratio 64 ticks / horizon length."""
    n, m, k = map(F, counts)
    low = 8**4 * F(5, 6)
    high = 16 * F(32 * 6, 5)
    return max(0, min((low * n - m) / (low * n + m), (k - high * m) / (k + high * m)))


def report():
    first, second = map(shells, FILES)
    np.testing.assert_array_equal(first, second[: len(first)])
    counts = [interval(first, s) for s in HALVES]
    return {
        "scope": "Observer 0, inclusive consultation intervals on the common primary",
        "manifest_and_journal_sha256": {
            str(r): list(pair) for r, pair in FILES.items()
        },
        "centre": CENTRE,
        "half_lengths": list(HALVES),
        "events": counts,
        "relative_error_lower_bound": str(lower_error(counts)),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
