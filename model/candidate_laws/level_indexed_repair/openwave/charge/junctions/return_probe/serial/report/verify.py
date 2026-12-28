"""Recover each answer, and the final agreement, from the receiver's own paid words."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from reading import TURN, candidates, infer, measure, menu, receive  # noqa: E402

contacts = runpy.run_path(str(HERE.parents[2] / "check.py"))["contacts"]


def group(evidence):
    seed = evidence["seed"]
    alternating = seed == 6000
    cal = evidence["calibrations"]
    cold = json.loads(
        gzip.decompress(
            (
                HERE.parents[1]
                / ("alternating" if alternating else "held")
                / "calibration.json.gz"
            ).read_bytes()
        )
    )
    near = cold["near"]
    priority = cold["priority"][0]
    initial = next(
        r for r in cold["openings"] if r["seed"] == seed and not r["reverse"]
    )

    def audit(pages, grants):
        data = {u: bytes.fromhex(w) for u, w in enumerate(pages)}
        contacts(data, near, priority)
        for u, book in data.items():
            debits = [w & 7 for w in book if w & 7 < 3]
            assert 2 * len(debits) - len(book) == grants[u]
            old = next(
                w & 7 for w in reversed(bytes.fromhex(initial["books"][u])) if w & 7 < 3
            )
            assert all(d == (old + i) % 3 for i, d in enumerate(debits, 1))
        return data

    for u in (0, 1):
        audit(cal[str(u)], Counter({u: TURN}))
    dictionary = menu(seed)
    results = []
    for case in evidence["cases"]:
        src = case["source"]
        correct = 38 if src is None else src
        all_funding = Counter()
        if src is not None:
            all_funding[src] = 1
        marks = []
        big = []
        for u, count, extras in ((0, 25 if alternating else 162, 22), (1, 25, 20)):
            admitted = case["grants"][str(u)]
            assert len(admitted) == count + extras
            windows = [k for k, batch in admitted[:count] if batch == [1]]
            full = [k for k, batch in admitted[count:] if batch == [TURN]]
            assert len(windows) == count and len(full) == extras
            assert sorted(set(windows + full)) == windows + full
            marks.append(windows)
            big.append(full)
            all_funding[u] += count + extras * TURN
        data = audit(case["pages"], all_funding)
        m0, m1, ack = big[0][:13], big[1][6:19], big[0][19:]
        assert case["probeMarks"] == marks and case["reportMarks"] == [m0, m1, ack]
        own = [
            candidates(
                data[u],
                marks[u],
                u,
                0 if alternating else measure(cal, 1, 0)[0],
                dictionary,
            )
            for u in (0, 1)
        ]
        assert sorted(set(own[0]) & set(own[1])) == [correct]

        def received(u, gates):
            return receive(
                data[u], gates, measure(cal, u, u)[1], measure(cal, u, 1 - u)[1]
            )

        label, intakes = received(0, m0)
        answer = infer(dictionary, own[0], label)
        reported, _ = received(1, m1)
        confirmation, _ = received(0, ack)
        assert answer == reported and confirmation == int(answer in own[1])
        ctl = case["control"]
        if ctl == "honest":
            assert label == min(own[1]) and answer == correct and confirmation == 1
        elif ctl == "flipped":
            assert label == min(own[1]) ^ 1
        else:
            assert (
                ctl == "substitute" and src == 28 and answer == 31 and confirmation == 0
            )
        initial_credit = sum(w & 7 >= 3 for w in bytes.fromhex(initial["books"][0]))
        dates = [initial_credit + sum(w & 7 >= 3 for w in data[0][:p]) for p in ack]
        results.append(
            dict(
                seed=seed,
                source=src,
                control=ctl,
                localCandidates=own,
                sentClass=label,
                answerAt0=answer,
                answerReceivedAt1=reported,
                ackAt0=confirmation,
                ackCreditsAt0=dates,
                intakesAt0=intakes,
                reportingUnits=TURN * (22 + 20),
            )
        )
    if alternating:
        assert all(
            len(options) > 1 for r in results for options in r["localCandidates"]
        )
        assert [r["sentClass"] for r in results] == [16, 16]
        assert [r["answerAt0"] for r in results] == [16, 19]
    else:
        assert {(r["source"], r["control"]) for r in results} == {
            (28, "honest"),
            (31, "honest"),
            (None, "honest"),
            (28, "flipped"),
            (28, "substitute"),
        }
    return dict(
        cases=results,
        calibratedIntakes=[
            [measure(cal, target, sender)[1] for sender in (0, 1)] for target in (0, 1)
        ],
    )


def check():
    docs = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert [d["seed"] for d in docs] == [5007, 6000]
    groups = [group(d) for d in docs]
    assert all(g["calibratedIntakes"] == groups[0]["calibratedIntakes"] for g in groups)
    return dict(
        calibratedIntakes=groups[0]["calibratedIntakes"],
        cases=[r for g in groups for r in g["cases"]],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    result = check()
    p = HERE / "readings.json"
    if a.record:
        p.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(p.read_bytes())
    print(result["calibratedIntakes"])
    for r in result["cases"]:
        print(
            r["source"],
            r["control"],
            r["localCandidates"],
            r["sentClass"],
            r["answerAt0"],
            r["ackAt0"],
            r["ackCreditsAt0"],
        )
