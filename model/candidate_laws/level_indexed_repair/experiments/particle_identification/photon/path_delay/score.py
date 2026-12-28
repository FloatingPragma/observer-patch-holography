"""Recover both ends of each transfer and the untouched receiver's first physical ticket."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def decode(raw, sites, addresses, reverse):
    issued, received, local = {}, {}, {}
    for u, words in raw.items():
        u = int(u)
        row = sites[str(u)]["doors"]
        priority = sorted(row, key=lambda v: addresses[str(v)], reverse=reverse)
        debit, credit, ordinals = 0, 0, Counter()
        local[u] = []
        for n, word in enumerate(words, 1):
            op, payload = word & 7, word >> 3
            if op < 3:
                v = row[op]
                edge = u, v
                debit += 1
                role = "issue"
            else:
                v = priority[op - 3]
                edge = v, u
                credit += 1
                role = "receipt"
            ordinals[edge] += 1
            key = *edge, ordinals[edge]
            book = issued if role == "issue" else received
            assert key not in book
            book[key] = payload
            local[u].append((role, v, payload, credit, n, ordinals[edge]))
    assert issued == received
    return local


def score():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    decoded = {}
    for key, raw in data["trials"].items():
        label = key.split("-")[1]
        decoded[key] = decode(
            raw["words"], data["sites"], data["addresses"], label == "reverse"
        )
    observed = {}
    for arm, a, b, q in product(range(2), repeat=4):
        settings = f"{arm}{a}{b}{q}"
        active = (a, b)[arm]
        armrelay = (24, 22)[arm]
        log = decoded[settings + "-both"]
        assert log[11][0][:4] == ("issue", armrelay, 1, 0)
        assert log[163][0][:4] == ("issue", 202, 2, 0)
        assert log[64][0][:4] == ("receipt", (43, 41)[arm], 1, 1)
        assert log[64][1][:4] == ("issue", 93, 1, 1)
        expect = 3 if active == q else 1 if active < q else 2
        for label, first in (
            ("both", expect),
            ("signal", 1),
            ("reference", 2),
            ("swap", {1: 2, 2: 1, 3: 3}[expect]),
            ("reverse", expect),
            ("blank", 0),
        ):
            d = decoded[settings + "-" + label]
            assert d[126][0] == ("receipt", 93, first, 1, 1, 1)
            arrivals = [e for e in d[93] if e[0] == "receipt"]
            clock = data["trials"][settings + "-" + label]["peerAtFirstReceipt126"]
            assert clock == (
                2 if label not in ("signal", "reference") and active == q else 1
            )
            if label in ("both", "swap", "reverse", "blank"):
                assert {e[1] for e in arrivals} == {64, 122} and len(arrivals) == 2
                assert {e[2] for e in arrivals} == ({0} if label == "blank" else {1, 2})
                assert any(e[:3] == ("issue", 126, first) for e in d[93])
                first_out = next(e for e in d[93] if e[0] == "issue")
                assert first_out[3] == (2 if active == q else 1)
        # The unvisited rail's opening hand cannot have been read from any paid book.
        other = arm, a if arm == 0 else 1 - a, b if arm == 1 else 1 - b, q
        for label in ("both", "signal", "reference", "swap", "reverse", "blank"):
            k = "".join(map(str, other)) + "-" + label
            assert data["trials"][settings + "-" + label] == data["trials"][k]
        observed[settings] = dict(
            first126=log[126][0],
            local93=log[93],
            reportedClock93=data["trials"][settings + "-blank"][
                "peerAtFirstReceipt126"
            ],
        )

    table, scores = {}, {}
    for q in range(2):
        correct = 0
        for a, b in product(range(2), repeat=2):
            flags = [
                observed[f"{arm}{a}{b}{q}"]["first126"][2] == 3 for arm in range(2)
            ]
            table[f"{a}{b}/{q}"] = str(Fraction(sum(flags), 2))
            correct += sum(f == (a == b) for f in flags)
        scores[q] = str(Fraction(correct, 8))
    assert set(scores.values()) == {"1/2"}
    return dict(
        exposures=len(decoded),
        coincidenceByPlatesAndReference=table,
        equalityScores=scores,
        bothSourceRecords=observed,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    opts = ap.parse_args()
    r = score()
    raw = json.dumps(r, indent=2) + "\n"
    path = HERE / "readings.json"
    if opts.record:
        path.write_text(raw)
    else:
        assert path.read_text() == raw
    print(r["exposures"], r["coincidenceByPlatesAndReference"], r["equalityScores"])
