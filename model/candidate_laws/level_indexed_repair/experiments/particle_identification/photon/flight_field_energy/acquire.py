"""Read two independent face probes and priced tasks before an optical payment."""
from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
FIELD = runpy.run_path(str(HERE.parent / "field_release/acquire.py"))
LOSS = runpy.run_path(str(HERE.parent / "loss/acquire.py"))
BENCH, S = FIELD["BENCH"], FIELD["LAB"]
peers, reserve, admit, words = (FIELD[k] for k in ("PEERS", "reserve", "admit", "words"))
DORMANT = {1: (1992, 1999, 2033, 2042, 2044, 2047), -1: (1992, 1999, 2033, 2038)}
SETTINGS = {1: ("002000", "002001", "102000", "010021"), -1: ("0002", "0021", "0022")}
GATE = 2011


def delta(a, b):
    assert all(b.get(u, "").startswith(h) for u, h in a.items())
    return {u: h[len(a.get(u, "")):] for u, h in b.items() if h != a.get(u, "")}


def price(bank, loc, u):
    j = loc(u)
    child = reserve(bank, {j: 2})
    result = []
    for cost in range(3):
        if cost:
            admit(child, {j: 1}, limit=0)
        before = words(child)
        success = LOSS["attempt"](child, j)
        result.append([success, delta(before, words(child))])
        if success:
            return result
    raise AssertionError(u)


def shot(width, turn, setting, source):
    mesh, loc, stock, hand = BENCH["base"](width, 2, turn)
    for j, u in enumerate(BENCH["SHUTTERS"]):
        stock[loc(u)] = int(j % 3 == 2)
    for u in (160, 162, 189, FIELD["CLOCK"]):
        stock[loc(u)] = 0
    for u, j in zip(DORMANT[turn], setting, strict=True):
        hand[loc(u)] = int(j)
    cold = S["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not words(cold)
    u = {"flight": 1940, "local": 1994, "dark": 189}[source]
    bank = reserve(cold, [loc(u)])
    admit(bank, [loc(u)], limit=0)
    if source == "dark":
        bank.advance()
        assert bank.settled and not words(bank)
    else:
        while not bank.credit[loc(GATE)]:
            assert not bank.settled
            bank.advance(limit=1)
        assert bank.credit[loc(GATE)] == 1 and bank.debit[loc(GATE)] == 0
    cut = FIELD["snapshot"](bank, loc)
    panels = {u: price(bank, loc, u) for u in (*FIELD["RIM"], GATE)}
    bank.advance()
    assert bank.settled and not bank.stock[mesh.sink]
    return dict(cut=cut, prices=panels, capture=words(bank), grant=u)


def acquire(width):
    rows, sites = {}, set()
    for turn, settings in SETTINGS.items():
        for setting in settings:
            for source in ("flight", "local", "dark"):
                row = shot(width, turn, setting, source)
                rows[f"{turn}/{setting}/{source}"] = row
                sites.update(row["capture"])
                for report in row["cut"]["doorReports"].values():
                    sites.update(report)
                for series in row["prices"].values():
                    for _, report in series:
                        sites.update(report)
    return dict(rows=rows, roster={u: peers(int(u)) for u in sites},
                faces=[FIELD["FACE"], FIELD["ADJACENT"]], dormant=DORMANT)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(15)
    assert data == acquire(16)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars agree on 21 independently priced in-flight and control preparations.")
