"""Score only the actual locations of the missing and additional outlet tickets."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCORE = {32: 1, 33: 0, 34: 0, 35: 0, 36: -1, 37: 0}


def tickets(arm):
    out = {}
    counts = []
    assert [b["site"] for b in arm["collectors"]] == list(SCORE)
    for b in arm["collectors"]:
        count = 0
        credit = b["credit"]
        for idx, word in enumerate(bytes.fromhex(b["words"]), b["entry"] + 1):
            op = word & 7
            assert 0 <= op <= 5
            credit += int(op >= 3)
            if op != b["collectorSide"]:
                continue
            count += 1
            t = (b["site"], op, b["previousIssues"] + count)
            assert t not in out
            out[t] = dict(
                site=t[0],
                side=t[1],
                ordinal=t[2],
                entry=idx,
                credit=credit,
                rawWord=word,
            )
        counts.append(count)
    assert len(out) == sum(counts) == 3 + arm["dose"]
    return out, counts


def score():
    filename = HERE / "books.json.gz"
    raw = filename.read_bytes()
    data = json.loads(gzip.decompress(raw))
    assert data["planSHA256"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    seen = {(r["seed"], r["background"], r["dose"]): r for r in data["arms"]}
    assert len(seen) == len(data["arms"]) == 12
    cohorts = []
    for seed in (1901, 1879):
        measured = {}
        for label in ("L", "R"):
            arms = [seen[seed, label, d] for d in (0, 1, 2)]
            assert all(
                a["base"] == ([0, 0, 1] if label == "L" else [0, 1, 1]) for a in arms
            )
            funds = [tickets(a) for a in arms]
            below, ref, above = [set(paid) for paid, _ in funds]
            assert below < ref < above
            (missing,) = ref - below
            (extra,) = above - ref
            measured[label] = dict(
                countsByDose=[y for _, y in funds],
                missing=funds[1][0][missing],
                added=funds[2][0][extra],
            )
        shifts = {
            name: SCORE[measured["R"][name]["site"]]
            - SCORE[measured["L"][name]["site"]]
            for name in ("missing", "added")
        }
        prediction = [32, 36]
        observed = [measured[b]["added"]["site"] for b in ("L", "R")]
        cohorts.append(
            dict(
                seed=seed,
                backgrounds=measured,
                observedScoreShifts=shifts,
                addedLocations=observed,
                equalsPrimaryPrediction=observed == prediction,
            )
        )
    assert [cohorts[0]["backgrounds"][b]["missing"]["site"] for b in ("L", "R")] == [
        36,
        32,
    ]
    return dict(
        nativeBooksSHA256=sha256(raw).hexdigest(),
        outlets=list(SCORE),
        scoreByOutlet=list(SCORE.values()),
        primaryPredictedAdded=[32, 36],
        cohorts=cohorts,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    r = score()
    raw = json.dumps(r, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    for a in r["cohorts"]:
        print(
            a["seed"], a["addedLocations"], a["observedScoreShifts"], a["backgrounds"]
        )
