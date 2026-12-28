"""Cross two remote face actuators with the primary, substituted and dark releases."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
FIELD = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB, BENCH = FIELD["LAB"], FIELD["BENCH"]
peers, reserve, admit = [FIELD[k] for k in ("PEERS", "reserve", "admit")]
CLOCK, PILOTS = FIELD["CLOCK"], FIELD["PILOTS"]
CIRCUITS = (((2040, 2019), (2047, 2044)), ((2022, 2017), (1992, 1999)))


def run(width, source, c, a):
    mesh, loc, stock, hand = BENCH["base"](width, 2, 1)
    for j, u in enumerate(BENCH["SHUTTERS"]):
        stock[loc(u)] = int(j % 3 == 2)
    for u in (160, 162, CLOCK):
        stock[loc(u)] = 0
    for u, v in (
        (160, 167),
        (167, 162),
        (185, 162),
        (CLOCK, PILOTS[0]),
        *((p, CLOCK) for p in PILOTS),
    ):
        hand[loc(u)] = peers(u).index(v)
    for circuit in CIRCUITS:
        for u, v in circuit:
            hand[loc(u)] = peers(u).index(v)
            stock[loc(u)] = 1
            stock[loc(v)] = 0
    if source != "dark":
        stock[loc({"flight": 1940, "local": 417}[source])] += 1
    for k, setting in enumerate((c, a)):
        u, _ = CIRCUITS[k][setting]
        stock[loc(u)] += 1
    start = LAB["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert start.settled and not start.credit[loc(CLOCK)] and not start.stock[mesh.sink]
    snapshots = [FIELD["snapshot"](start, loc)]
    bank = reserve(start, {loc(p): 1 for p in PILOTS})
    for credit, payer in enumerate(PILOTS, 1):
        admit(bank, {loc(payer): 1}, limit=0)
        while bank.credit[loc(CLOCK)] < credit:
            assert not bank.settled
            bank.advance(limit=1)
        assert bank.credit[loc(CLOCK)] == credit
        snapshots.append(FIELD["snapshot"](bank, loc))
    return snapshots


def acquire(width):
    cases, sites = {}, set()
    for source in ("flight", "local", "dark"):
        for c in (0, 1):
            for a in (0, 1):
                row = cases[f"{source}/{c}/{a}"] = run(width, source, c, a)
                for cut in row:
                    sites.update(cut["history"])
                    for report in cut["doorReports"].values():
                        sites.update(report)
    return dict(
        cases=cases,
        rosters={s: peers(int(s)) for s in sites},
        faces=[FIELD["FACE"], FIELD["ADJACENT"]],
    )


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit(
            "Run with assertions enabled. --record creates a missing archive."
        )
    data = acquire(15)
    assert data == acquire(16)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if "--record" in sys.argv and not target.exists():
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Two collars agree on 12 interventions, 36 clock cuts and 360 paid door probes."
    )
