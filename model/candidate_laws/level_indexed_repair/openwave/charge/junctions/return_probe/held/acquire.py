"""Calibrate, freeze every directional forecast, and independently run the native trials."""

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from predict import DONORS, N, forecast, packed, read, save  # noqa: E402

sys.path.insert(0, str(HERE.parents[4]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402


def native_open(seed, reverse):
    return Settlement(
        prepare(0, placement=1, seed=seed, stock=4, reverse_priority=reverse)
    ).advance()


def calibrate(seeds=range(5000, 5064)):
    openings, priorities = [], {}
    common = None
    for seed in seeds:
        for reverse in (False, True):
            bank = native_open(seed, reverse)
            assert bank.a.active[:N].all() and not bank.a.active[N:].any()
            near = bank.near[:N].tolist()
            p = bank.priority[:N].tolist()
            if common is None:
                common = near
            else:
                assert near == common
            assert priorities.setdefault(reverse, p) == p
            openings.append(
                dict(
                    seed=seed,
                    reverse=reverse,
                    books=[bank.words(u).tobytes().hex() for u in range(N)],
                )
            )
    return dict(
        near=common, priority=[priorities[i] for i in (False, True)], openings=openings
    )


def single(cold, donor, hub):
    grants = Counter({hub: 7})
    if donor is not None:
        grants[donor] += 1
    bank = reserve(cold, grants)
    cut = int(cold.credit[hub] + cold.debit[hub])
    words, marks = [], []
    for site in [donor, *([hub] * 7)]:
        if site is not None:
            advance_reserved(bank, [site])
        assert bank.settled
        end = int(bank.credit[hub] + bank.debit[hub])
        words.append(bank.words(hub)[cut:end].tobytes().hex())
        cut = end
    for (u, version), amounts in bank.funding_log.items():
        if u == hub:
            marks.append([int(version), list(amounts)])
    return [words, marks]


def science(cal):
    records = []
    for row in cal["openings"]:
        cold = native_open(row["seed"], row["reverse"])
        assert [cold.words(u).tobytes().hex() for u in range(N)] == row["books"]
        records.append(
            [[single(cold, donor, hub) for donor in DONORS] for hub in (0, 1)]
        )
    return dict(
        predictionSHA256=sha256(packed(read("forecasts.json.gz"))).hexdigest(),
        panels=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("freeze", "measure"))
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")

    def verify(name, value):
        if args.record:
            save(name, value)
        assert read(name) == value

    if args.stage == "freeze":
        cal = calibrate()
        verify("calibration.json.gz", cal)
        verify("forecasts.json.gz", forecast(cal))
        print("Frozen complete directional words for 9,728 releases and 256 blanks.")
    else:
        cal = read("calibration.json.gz")
        assert read("forecasts.json.gz") == forecast(cal)
        verify("books.json.gz", science(cal))
        print("All native launches, six probes and closure stamps reproduced.")
