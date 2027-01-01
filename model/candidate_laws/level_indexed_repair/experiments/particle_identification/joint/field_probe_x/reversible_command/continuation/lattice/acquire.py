"""One continuous paid tour through all two-choice transitions on each mounting."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "check.py"))
RIG = run_path(str(HERE.parent / "acquire.py"))["RIG"]
N, W, P, Z = RIG["CREW"]
ID = dict(zip("NWPZ", RIG["CREW"], strict=True))
ZERO = (0, 0, 0, 0)


def tour():
    """Use every starting setting and ordered donor pair once."""
    step = TEST["S"]["step"]
    pairs = [d + e for d in "NWPZ" for e in "NWPZ"]
    todo = {s: list(reversed(pairs)) for s in TEST["STATES"]}
    path, output = [(ZERO, "")], []
    while path:
        s = path[-1][0]
        if todo[s]:
            d, e = todo[s].pop()
            for letter in d + e + e:
                s = step(s, letter)[0]
            path.append((s, d + e))
        else:
            output.append(path.pop()[1])
    assert not any(todo.values()) and len(output) == 865
    return list(reversed(output[:-1]))


def drive(width, sense, expected, sequence):
    flight, (cut,) = RIG["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
    base, setup = RIG["commissioned"](cut, N)
    assert json.loads(json.dumps(flight)) == expected["flight"]
    assert json.loads(json.dumps(setup)) == expected["preparation"]
    scope = [int(key) for key in expected["chart"]]
    device = RIG["LAB"]
    bank = device["clone"](base.b, base.ids, space=60000, roster=scope)
    bank.front = np.pad(bank.front, ((0, 0), (0, 60000)))
    lab = device["Lab"](bank, base.ids)
    assert not bank.mask.any()
    offsets = {
        str(u): [int(a[lab.ids[u]]) for a in (bank.debit, bank.credit)] for u in scope
    }
    tickets = []
    for donor in sequence:
        u = ID[donor]
        lab.funds(u, 1)
        # Passive buyers retain their deposits. Only the unique affordable
        # worker can pay on the four-worker mounting.
        while u in ID.values():
            i = lab.ids[u]
            assert bank.stock[i] == 2
            lab.command([i])
            ticket = lab.ticket(u)
            tickets.append(ticket)
            u = ticket[1]
        assert u in RIG["OUT"]
    words = {
        str(u): bank.words(lab.ids[u])[sum(offsets[str(u)]) :].tobytes().hex()
        for u in scope
    }
    return dict(offsets=offsets, tickets=tickets, words=words, end=RIG["snapshot"](lab))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive.")
    pairs = tour()
    sequence = "N" * 6 + "".join(c + "N" * 6 for d, e in pairs for c in (d, e, e))
    assert len(sequence) == 18150
    prior = TEST["LAB"]["read"]("books.json.gz")
    data = {"pairs": pairs}
    for width, sense in ((5, 1), (6, -1)):
        label = f"{width}/{sense}"
        result = drive(width, sense, prior[label], sequence)
        print(label, len(result["tickets"]), "tickets")
        data[label] = result
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "records.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(compress(raw, mtime=0))
    assert decompress(archive.read_bytes()) == raw
