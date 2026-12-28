"""Reacquire incoming reports and test exactly which terminal response they permit."""

import argparse
from fractions import Fraction
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from local_messages import BASES, digest, prepare_witness, read
from prefixes import SparseEquations, difference, ladders, zero_closure


def capture():
    compact, ids = ladders()
    signatures = {i: s for s, i in ids.items()}
    records = []
    with gzip.open(HERE / "remaining.json.gz", "rt") as stream:
        origins = json.load(stream)["openingWords"]
    # Each of the six collectors can tell the opening from its own prefix.
    assert all(origins["1901"][u] != origins["1879"][u] for u in origins["1901"])
    for seed in (1901, 1879):
        opening, _ = prepare_witness(seed)
        for donor in range(38):
            for n, pair in enumerate(compact[seed, donor], 1):
                for side, cid in zip(("L", "R"), pair):
                    s, home, own, words = signatures[cid]
                    assert (s, own) == (seed, n if home == donor else 0)
                    journal, heard = read(opening, BASES[side], donor, n, home, words)
                    records.append(
                        dict(
                            seed=seed,
                            donor=donor,
                            dose=n,
                            side=side,
                            compact=cid,
                            journalSHA256=digest(journal),
                            heard=heard,
                        )
                    )
    return records


def classify(records, message_type):
    compact, _ = ladders()
    ids, by_trial = {}, {}
    for r in records:
        key = r["seed"], r["donor"], r["dose"], r["side"]
        assert key not in by_trial
        cid = compact[key[:2]][r["dose"] - 1][int(r["side"] == "R")]
        assert cid == r["compact"]
        history = tuple(
            tuple(report[field]) for report in r["heard"] for field in message_type
        )
        sig = cid, history
        by_trial[key] = ids.setdefault(sig, len(ids))
    assert len(by_trial) == 76 * 12 * 2
    trials = {
        key: [
            tuple(by_trial[key[0], key[1], n, s] for s in ("L", "R"))
            for n in range(1, 13)
        ]
        for key in compact
    }
    eq = SparseEquations()
    for steps in trials.values():
        for a, b in zip(steps, steps[1:]):
            row = difference(a)
            row.update(difference(b))
            eq.add(row)
    image = SparseEquations()
    possible, example = [], None
    for key, steps in trials.items():
        remaining = eq.remainder(difference(steps[0]))
        if remaining:
            possible.append(key)
            image.add(remaining)
            if example is None or key == (1879, 34):
                example = key, remaining
    upper, _ = zero_closure(trials, len(ids))
    result = dict(
        signatures=len(ids),
        equationsRank=len(eq.pivots),
        outputDimension=len(image.pivots),
        possible=possible,
        positiveGainUpper=upper,
    )
    if example:
        key, row = example
        # Solve the homogeneous constraints with one free coordinate, scaling
        # the chosen donor's first response to +1. Check all 836 equations.
        free = min(row)
        score = {free: 1 / row[free]}
        for i in sorted(eq.pivots, reverse=True):
            score[i] = -sum(
                x * score.get(j, 0) for j, x in eq.pivots[i].items() if i != j
            )
        for steps in trials.values():
            shifts = [score.get(r, 0) - score.get(l, 0) for l, r in steps]
            assert all(a == -b for a, b in zip(shifts, shifts[1:]))
        l, r = trials[key][0]
        assert score.get(r, 0) - score.get(l, 0) == 1
        # Identify the table entries by an observed exposure; each represents
        # exactly the same local input wherever its signature recurs.
        first_case = {i: k for k, i in by_trial.items()}
        result["example"] = dict(
            donor=key,
            nonzero=[
                dict(example=first_case[i], value=str(Fraction(v)))
                for i, v in sorted(score.items())
                if v
            ],
        )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("step", choices=("acquire", "read"))
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    path = HERE / "marginal-messages.json.gz"
    if args.step == "acquire":
        raw = json.dumps(capture(), separators=(",", ":")).encode()
        if args.record:
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print("1,824 native marginal tickets with all its issuer's incident reports")
    else:
        records = json.loads(gzip.decompress(path.read_bytes()))
        result = {
            name: classify(records, fields)
            for name, fields in [
                ("compact", ()),
                ("pages", ("pages",)),
                ("marks", ("marks",)),
                ("both", ("marks", "pages")),
            ]
        }
        raw = json.dumps(result, indent=2) + "\n"
        dest = HERE / "message-scores.json"
        if args.record:
            dest.write_text(raw)
        assert raw == dest.read_text()
        for name, row in result.items():
            print(
                name,
                row["signatures"],
                "response dimension",
                row["outputDimension"],
                "possible donors",
                len(row["possible"]),
            )
