"""Read the three-receiver terminal counts without importing the simulation."""

from collections import Counter
import gzip
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check():
    bank = json.loads(gzip.decompress((HERE / "contact_counts.json.gz").read_bytes()))
    archive = json.loads(gzip.decompress((HERE / "formation.json.gz").read_bytes()))
    expected = {
        f"{lev}/{i}/{w.bit_length() - 1}"
        for lev, data in archive["levels"].items()
        for i, w in enumerate(data["initial_words"])
        if w.bit_count() == 1
    }
    assert set(bank["sources"]) == expected and len(expected) == 18
    n = bank["shots"]
    alpha = 0.01
    eps = sqrt(log(2 * 16384 / alpha) / (2 * n))
    complete = (1 - 137 / 65536) ** 3
    conversion = []
    seen = []
    trials = Counter()
    for name, source in bank["sources"].items():
        for arm, study in source["arms"].items():
            tables = study["exact_number_given_idle_active"]
            for stage in tables:
                assert all(p >= 0 for p in stage) and abs(sum(stage) - 1) < 2e-12
            assert tables[0] == [0, 1, 0]
            if arm == "conversion":
                assert tables[1][0] == 0
                conversion.append(tables[1][2])
            elif arm == "reset":
                assert tables[1] == [1, 0, 0]
            else:
                assert tables[1] == [0, 1, 0]
            for counts in study["draws"]:
                assert (
                    len(counts) == 108
                    and sum(counts) == n
                    and all(type(x) is int and x >= 0 for x in counts)
                )
                completed = Counter()
                signs = Counter()
                moved = 0
                for ix, (active, sign, a, b, c) in enumerate(
                    product(range(2), range(2), range(3), range(3), range(3))
                ):
                    if 2 in (a, b, c):
                        continue
                    value = counts[ix]
                    if value:
                        assert a + b + c >= 1
                    completed[active, a + b + c - 1] += value
                    if a != c:
                        moved += value
                    signs[active, sign] += value
                trials[arm] += n
                assert abs(sum(completed.values()) / n - complete) < eps
                for active, r in enumerate(tables):
                    for marks, pr in enumerate(r):
                        assert (
                            abs(completed[active, marks] / n - 0.5 * complete * pr)
                            < eps
                        )
                if arm == "quarter_exchange":
                    assert abs(moved / n - 0.25 * complete) < eps
                if arm == "native":
                    assert moved == 0
                if arm == "conversion":
                    observed = completed[1, 2] / n
                    assert observed - eps > 0
                    seen.append(observed)
    return {
        "active_conversion_range": [min(conversion), max(conversion)],
        "original_start_complete_active_two_range": [min(seen), max(seen)],
        "number_of_sources": len(expected),
        "starts": dict(trials),
        "single_mean_family_radius": eps,
    }


if __name__ == "__main__":
    result = check()
    print(json.dumps(result, sort_keys=True))
