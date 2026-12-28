"""Acquire one uninterrupted serial bank per frozen source preparation."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "held"))
from acquire import native_open  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402
from predict import DONORS, packed  # noqa: E402


def exposure(cold, donor):
    fund = Counter({0: 162, 1: 25})
    if donor is not None:
        fund[donor] += 1
    bank = reserve(cold, fund)
    cut = (cold.credit + cold.debit)[:38]

    def lengths():
        return ((bank.credit + bank.debit)[:38] - cut).tolist()

    def pulse(who):
        advance_reserved(bank, [who])
        assert bank.settled

    if donor is not None:
        pulse(donor)
    launch = lengths()
    for _ in range(162):
        pulse(0)
    block = lengths()
    for _ in range(25):
        pulse(1)
    assert not bank.remaining
    return {
        "donor": donor,
        "pages": [bank.words(u)[cut[u] :].tobytes().hex() for u in range(38)],
        "admissions": [
            [[int(v), a] for (s, v), a in bank.funding_log.items() if s == h]
            for h in (0, 1)
        ],
        "auditLaunchEnds": launch,
        "auditBlockEnds": block,
    }


def acquire():
    raw = (HERE / "forecasts.json").read_bytes()
    report = json.loads(raw)
    fresh = report["selectedFreshSeeds"]
    settings = {(5007, False): {28, 31, None}}
    settings.update({(s, r): set(DONORS) for s in fresh for r in (False, True)})
    for block in ("prior", "fresh"):
        case = report[block]["latestAt1GivenAll24At0"][1]
        settings.setdefault((case["seed"], case["reverse"]), set()).update(
            case["origins"]
        )
    records = []
    for (seed, rev), subset in sorted(settings.items()):
        which = [d for d in DONORS if d in subset]
        cold = native_open(seed, rev)
        calfolder = "held" if seed < 6000 else "alternating"
        cal = json.loads(
            gzip.decompress(
                (HERE.parent / calfolder / "calibration.json.gz").read_bytes()
            )
        )
        row = next(
            r for r in cal["openings"] if (r["seed"], r["reverse"]) == (seed, rev)
        )
        assert [cold.words(u).tobytes().hex() for u in range(38)] == row["books"]
        records.append(
            {"seed": seed, "reverse": rev, "runs": [exposure(cold, d) for d in which]}
        )
    return {"forecastSHA256": sha256(raw).hexdigest(), "openings": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = packed(acquire())
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Reproduced every selected uninterrupted native bank.")
