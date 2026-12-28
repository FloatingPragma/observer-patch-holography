"""Read four separated questions and answers on a single direct paid link."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ARCHIVE = (
    HERE.parents[2]
    / "experiments/particle_identification/matter/signed/repeated_incidence/"
    "matched_probe/range_reading"
)
CALLER, REFLECTOR = 33360896, 32674305
RANKS = (1, 4, 10, 15)


def read():
    records_type = runpy.run_path(str(ARCHIVE / "read.py"))["Records"]
    raw = json.loads(gzip.decompress((ARCHIVE / "books.json.gz").read_bytes()))
    expected = [(0, 2), (3, 5), (12, 13), (19, 22)]
    controls = []
    envelopes = {}
    for width in ("5", "9"):
        panels = raw[width]["panels"]
        for panel in panels:
            for dose in (384, 768):
                trial = next(
                    t
                    for t in panel["trials"]
                    if (t["caller"], t["dose"]) == (CALLER, dose)
                )
                rec = records_type(trial["books"], panel["roster"])
                shots = [rec.echo([CALLER, REFLECTOR], k, 1) for k in range(1, 25)]
                delays = Counter(e["end"] - e["start"] for e in shots if e["wait"] == 1)
                key = panel["guide"], panel["priority"]
                assert envelopes.setdefault(key, delays) == delays
        panel = next(p for p in panels if p["guide"] == p["priority"] == 0)
        for dose in (384, 768):
            trial = next(
                t for t in panel["trials"] if (t["caller"], t["dose"]) == (CALLER, dose)
            )
            records = records_type(trial["books"], panel["roster"])
            echo = [records.echo([CALLER, REFLECTOR], k, 1) for k in RANKS]
            assert all(e and e["wait"] == 1 for e in echo)
            assert [(e["start"], e["end"]) for e in echo] == expected
            for first, second in zip(echo, echo[1:]):
                assert (
                    first["legs"][-1]["receiptVersion"]
                    < second["legs"][0]["issueVersion"]
                )
                assert first["legs"][-1]["ordinal"] < second["legs"][-1]["ordinal"]
            controls.append((width, dose))
    assert len(controls) == 4
    s, r = expected[0]
    ratios = [Fraction(y - r, x - s) for x, y in expected[1:]]
    assert ratios == [Fraction(1), Fraction(11, 12), Fraction(20, 19)]
    assert envelopes == {
        (0, 0): {1: 1, 2: 3, 3: 1},
        (0, 1): {1: 2, 2: 4, 3: 3},
        (1, 0): {1: 2, 2: 1},
        (1, 1): {1: 3, 2: 4, 3: 4},
    }
    assert sum(map(lambda bins: sum(bins.values()), envelopes.values())) == 28
    # At fixed unit slope the tightest bound on the changing offset is ±1.
    # For an arbitrary fitted slope use the convex interpolation residual.
    left, right = Fraction(7, 19), Fraction(12, 19)
    gap = left * expected[0][1] + right * expected[3][1] - expected[2][1]
    assert gap == Fraction(31, 19)
    eps = gap / 2
    slope, intercept = Fraction(20, 19), 2 - eps
    assert max(abs(y - (slope * x + intercept)) for x, y in expected) == eps
    return expected, ratios, eps


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    dates, stretches, error = read()
    print("Caller (issue, reply) dates:", dates)
    print("Stretch relative to first pair:", *(str(r) for r in stretches))
    print("Smallest worst residual of any affine fit:", error)
