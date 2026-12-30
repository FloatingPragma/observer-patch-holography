"""Independently purchase the four-vertex ruler at Z's actual paid acknowledgement."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
GEOM = PARENT["GEO"]
load = PARENT["GET"]


def capture():
    original = load(PARENT["PREP"]["JOBS"] / "jobs.json.gz")["5"]
    old = load(HERE.parent / "books.json.gz")
    z, ack = original["z"], original["ack"]
    geo = load(GEOM["HERE"] / "books.json.gz")["5"]
    vertices = geo["landmarks"]
    nodes = old["specimens"]["00/11 EE"]["survey"]["local"]
    specs = iter(
        (key, mode) for key, cases in original["cases"].items() for mode in cases
    )
    reports = {}
    original_forward = GEOM["RELAY"]["forward"]

    def forward(bank, rig, record, bits, rails, other, reverse):
        key, mode = next(specs)
        name = f"{key} {mode}"
        if mode not in ("EE", "LL"):
            return original_forward(bank, rig, record, bits, rails, other, reverse)
        ask = GEOM["RELAY"]["REPORT"]["ask"]
        pay = ask.__globals__["pay"]
        loc, give = rig["loc"], rig["give"]

        def at_ack(branch, payer):
            ticket = pay(branch, payer)
            if ticket and ticket[:2] == [str(ack), str(z)]:
                assert name not in reports and not branch.remaining

                def buy(h, n):
                    end = give(branch, [h] * n)
                    assert end.settled and not end.remaining
                    book = record(branch, end)
                    return {s: book.get(s, "") for s in nodes}

                reports[name] = {
                    "ticket": ticket,
                    "prefix": record(bank, branch),
                    "survey": {
                        "local": {
                            s: [
                                int(branch.hand[loc(int(s))]),
                                int(branch.credit[loc(int(s))]),
                                int(branch.debit[loc(int(s))]),
                            ]
                            for s in nodes
                        },
                        "empty": buy(z, 0),
                        "columns": {"96": {str(h): buy(h, 96) for h in vertices}},
                    },
                }
            return ticket

        with patch.dict(ask.__globals__, {"pay": at_ack}):
            request = original_forward(bank, rig, record, bits, rails, other, reverse)
        assert request == old["specimens"][name]["report"]["request"]
        observed = GEOM["OLD"]["J"]["tapes"]([request["first"], request["pooled"]])
        assert reports[name]["prefix"] == {str(h): w.hex() for h, w in observed.items()}
        return request

    with patch.dict(GEOM["RELAY"], {"forward": forward}):
        reproduced = GEOM["capture"]("5")
    assert reproduced == geo
    assert set(reports) == set(old["specimens"])
    return reports


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a missing archive.")
    data = capture()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "All eight paid acknowledgement cuts and their zero and four buyer copies replayed."
    )
