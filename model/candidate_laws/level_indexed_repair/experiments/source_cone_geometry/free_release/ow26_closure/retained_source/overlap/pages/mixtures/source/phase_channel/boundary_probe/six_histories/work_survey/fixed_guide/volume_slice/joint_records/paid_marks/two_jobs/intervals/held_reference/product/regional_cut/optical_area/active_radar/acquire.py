"""Transmit and acknowledge by changes discernible in actual local notebooks."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "acquire.py"))
G = OPT["G"]
load = OPT["load"]
LIMIT = 30


def openings():
    original = load(OPT["P"]["PARENT"]["PREP"]["JOBS"] / "jobs.json.gz")["5"]
    geometry = load(G["HERE"] / "books.json.gz")["5"]
    signed = load(HERE.parents[1] / "books.json.gz")
    z, ack = original["z"], original["ack"]
    cases = iter((k, v) for k, modes in original["cases"].items() for v in modes)
    copies = {}
    forward = G["RELAY"]["forward"]

    def inspect(bank, rig, record, *args):
        from continuation import reserve

        key, mode = next(cases)
        if mode not in ("EE", "LL"):
            return forward(bank, rig, record, *args)
        name = f"{key} {mode}"
        ask = G["RELAY"]["REPORT"]["ask"]
        pay = ask.__globals__["pay"]

        def watch(branch, payer):
            ticket = pay(branch, payer)
            if ticket and ticket[:2] == [str(ack), str(z)]:
                assert name not in copies and not branch.remaining
                assert ticket == signed[name]["ticket"]
                assert record(bank, branch) == signed[name]["prefix"]
                copies[name] = (reserve(branch, []), rig["loc"], record)
            return ticket

        with patch.dict(ask.__globals__, {"pay": watch}):
            return forward(bank, rig, record, *args)

    with patch.dict(G["RELAY"], {"forward": inspect}):
        assert G["capture"]("5") == geometry
    assert set(copies) == set(signed)
    return copies


def calibration(books, home):
    rows = []
    for book in books:
        words = bytes.fromhex(book[str(home)])
        rows.append([words[:i] for i, b in enumerate(words, 1) if b % 8 >= 3])
    end = min(LIMIT, *(len(x) for x in rows))
    assert end >= 12
    return [set(row[i] for row in rows) for i in range(end)]


def first_detection(page, library):
    n = 0
    for i, b in enumerate(page, 1):
        if b % 8 < 3:
            continue
        if n == len(library):
            break
        if page[:i] not in library[n]:
            return n + 1
        n += 1
    return None


def shot(opening, vertices, caller, mirror, dose, dark=None, dwell=None, *, send=True):
    from continuation import advance_reserved, reserve

    bank, loc, record = opening
    a = loc(vertices[caller])
    pool = {a: dose}
    if mirror is not None:
        m = loc(vertices[mirror])
        pool[m] = dose
    run = reserve(bank, pool)
    cue = seen = response = None
    while not run.settled:
        run.advance(limit=1)
        nb = int(run.credit[a] - bank.credit[a])
        if cue is None and nb >= 2:
            cue = nb
            if send:
                advance_reserved(run, [a] * dose, limit=0)
        if mirror is None or response is not None:
            continue
        mb = int(run.credit[m] - bank.credit[m])
        if seen is None:
            start = int(bank.credit[m] + bank.debit[m])
            seen = first_detection(bytes(run.words(m)[start:]), dark)
        if seen is not None and dwell is not None and mb >= seen + dwell:
            response = mb
            advance_reserved(run, [m] * dose, limit=0)
    assert cue is not None
    return {"cue": cue, "seen": seen, "response": response, "words": record(bank, run)}


def capture(dose):
    reference = load(HERE.parent / "held.json.gz")
    vertices = reference["vertices"]
    copies = openings()
    dark = [
        calibration([s["zero"] for s in reference["samples"].values()], h)
        for h in vertices
    ]
    out = {}
    for name, opening in copies.items():
        launches = {str(i): shot(opening, vertices, i, None, dose) for i in range(4)}
        trials = {}
        for i in range(4):
            for j in range(4):
                if i == j:
                    continue
                blank = shot(opening, vertices, i, j, dose, dark[j], 0, send=False)
                assert blank["words"] == reference["samples"][name]["zero"]
                assert blank["seen"] is None and blank["response"] is None
                for dwell in (0, 3):
                    report = shot(opening, vertices, i, j, dose, dark[j], dwell)
                    trials[f"{i}/{j}/{dwell}"] = report
        out[name] = {"launches": launches, "trials": trials}
    return {"dose": dose, "limit": LIMIT, "vertices": vertices, "samples": out}


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--held", "--record"}:
        raise SystemExit("Enable assertions. --held changes the bundle size.")
    dose = 4 if "--held" in sys.argv else 1
    data = capture(dose)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / ("held.json.gz" if dose == 4 else "books.json.gz")
    if "--record" in sys.argv:
        with target.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        f"Four callers, eight source histories, dose {dose}: all native round trips replayed."
    )
