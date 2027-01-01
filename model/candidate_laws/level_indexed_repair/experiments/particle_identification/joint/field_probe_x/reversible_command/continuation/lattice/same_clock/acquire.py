"""A paid 14-receipt inquiry on every ordered donor pair at all nine cuts."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
DRIVE = run_path(str(HERE.parent / "acquire.py"))
RIG, TEST, ID = (DRIVE[key] for key in ("RIG", "TEST", "ID"))
N, W, P, Z = RIG["CREW"]
S = TEST["S"]
BEGIN = S["step"](DRIVE["ZERO"], "W")[0]
RESETS = ("N" * 7, "N" * 4 + "W" * 3, "N" + "W" * 6)


def readied(s):
    return sum((0, 2, 1)[k] for k in s[1:]) == 1


def apply(s, string):
    for c in string:
        s = S["step"](s, c)[0]
    return s


def correction(s):
    (word,) = (r for r in RESETS if readied(apply(s, r)))
    return word


def tour():
    """Use each starting report and ordered pair once. No detector sees the list."""
    pairs = [d + e for d in "NWPZ" for e in "NWPZ"]
    todo = {s: list(reversed(pairs)) for s in TEST["STATES"] if readied(s)}
    path, output = [(BEGIN, "")], []
    while path:
        s = path[-1][0]
        if todo[s]:
            d, e = todo[s].pop()
            t = apply(s, d + e + e)
            path.append((apply(t, correction(t)), d + e))
        else:
            output.append(path.pop()[1])
    assert not any(todo.values()) and len(output) == 145
    return list(reversed(output[:-1]))


def drive(width, sense, expected, pairs, code):
    flight, (cut,) = RIG["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
    base, setup = RIG["commissioned"](cut, N)
    assert json.loads(json.dumps(flight)) == expected["flight"]
    assert json.loads(json.dumps(setup)) == expected["preparation"]
    scope = [int(key) for key in expected["chart"]]
    device = RIG["LAB"]
    space = max(16000, 80 * len(pairs))
    bank = device["clone"](base.b, base.ids, space=space, roster=scope)
    bank.front = np.pad(bank.front, ((0, 0), (0, space)))
    lab = device["Lab"](bank, base.ids)
    assert not bank.mask.any()
    offsets = {
        str(u): [int(a[lab.ids[u]]) for a in (bank.debit, bank.credit)] for u in scope
    }
    tickets = []

    def grant(letter):
        u = ID[letter]
        lab.funds(u, 1)
        while u in ID.values():
            i = lab.ids[u]
            assert bank.stock[i] == 2
            lab.command([i])
            ticket = lab.ticket(u)
            tickets.append(ticket)
            u = ticket[1]
        assert u in RIG["OUT"]

    grant("W")
    current = BEGIN
    resets = []
    for pair in pairs:
        for donor in pair + pair[1]:
            # The supplied laboratory controller can read N at the funded
            # block boundaries. The later independent decoder gets no markers.
            n = lab.ids[N]
            initial = bank.credit[n] + bank.debit[n]
            for c in donor + "NNNNNN":
                grant(c)
            current = code[current][bank.words(n)[initial:].tobytes()]
        command = correction(current)
        resets.append(command)
        for c in command:
            grant(c)
        current = apply(current, command)
    assert current == BEGIN
    words = {
        str(u): bank.words(lab.ids[u])[sum(offsets[str(u)]) :].tobytes().hex()
        for u in scope
    }
    return dict(
        offsets=offsets,
        tickets=tickets,
        words=words,
        end=RIG["snapshot"](lab),
        resets=resets,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive.")
    pairs = tour()
    _, code, _ = TEST["local_reader"]()
    prior = TEST["LAB"]["read"]("books.json.gz")
    data = {"pairs": pairs}
    for width, sense in ((5, 1), (6, -1)):
        label = f"{width}/{sense}"
        result = drive(width, sense, prior[label], pairs, code)
        print(label, len(result["tickets"]), "tickets")
        data[label] = result
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "records.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(compress(raw, mtime=0))
    assert decompress(archive.read_bytes()) == raw
