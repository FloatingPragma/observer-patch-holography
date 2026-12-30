"""Reprice the contacts of the complete enrolled crest books on copies."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXP = next(p for p in HERE.parents if p.name == "experiments")
TRAIN = (
    EXP
    / "collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket"
)
native_trial = run_path(str(TRAIN / "acquire.py"))["native_trial"]


def survey(bank, ix, roster, reverse, wait):
    from continuation import advance_reserved, reserve

    names = {i: h for h, i in ix.items()}
    witnesses = roster | {names[int(v)] for h in roster for v in bank.near[ix[h]]}
    chart = {
        h: [[names[int(j)] for j in row[ix[h]]] for row in (bank.near, bank.priority)]
        for h in witnesses
    }
    books = {}
    for site in [None, *sorted(roster)]:
        grants = {} if site is None else {ix[site]: 96}
        copy = reserve(bank, grants)
        advance_reserved(copy, grants, reverse=bool(reverse))
        assert copy.settled
        books["zero" if site is None else f"{site}/96"] = {
            h: copy.words(ix[h]).tobytes().hex() for h in witnesses
        }
    return dict(chart=chart, books=books)


def acquire():
    old = json.loads(gzip.decompress((TRAIN / "survey.json.gz").read_bytes()))
    result = {}
    for key, row in old.items():
        rev, gap, arm, wait = key.split("/")
        if wait != "period":
            continue
        record = native_trial(
            ("three", int(gap), 1, 52, int(rev), "last", arm),
            wait,
            survey=survey,
            blind=True,
        )
        new = json.loads(json.dumps(record))
        for field in ("early", "authored", "books", "chart"):
            assert row[field] == new[field]
        for buyer in ("zero", "62737/96", "62742/96", "64157/96", "62751/96"):
            assert all(
                new["cuts"]["books"][buyer][u] == tape
                for u, tape in row["cuts"][buyer].items()
            )
        result[key] = new["cuts"]
        print(key, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for initial acquisition.")
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "contacts.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(path.read_bytes())
