"""Release one ordinary unit at each of six registered circuit stations."""

import gzip
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORIG = run_path(str(HERE.parent / "acquire.py"))
LAB, WAKE, ROSTER = (ORIG[k] for k in ("LAB", "WAKE", "ROSTER"))
PRE = ORIG["EXTERIOR"].parent / "books.json.gz"


def capture(width):
    from engine import Settlement

    rig = LAB["RIG"]["prepare"](width)
    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    before, _ = rig["source_bank"]([a])
    hand = before.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(
        replace(before.a, stock=before.stock.copy(), hand=hand, mask=before.mask.copy())
    ).advance()
    roster = {str(h): ROSTER(mesh, h) for h in (b, c, 0, 1)}
    # The unused outlet of 0 is 7, and that of 1 is 6.
    sources = [
        0,
        1,
        *[h for h in roster["0"]["doors"] if h != 7],
        *[h for h in roster["1"]["doors"] if h != 6],
    ]
    assert len(set(sources)) == 6
    pre = json.loads(gzip.decompress(PRE.read_bytes()))
    terminal = set()
    shoot = LAB["instrument"](rig, roster, terminal)
    rows = {}
    for mode, donor, n in (
        ("B3", pre["donors"][0], 3),
        ("C3", pre["donors"][1], 3),
        ("blank", pre["donors"][0], 0),
    ):
        opening, deposited = shoot(base, donor, n, {})
        assert deposited == pre["rows"][str(donor)]["budgets"][str(n)]["shots"]["plain"]
        row = {}
        tags = {
            station: 1 << i for i, station in enumerate(sorted(set(sources) - {0, 1}))
        }
        for h in sources:
            after, shot = shoot(opening, h, 1, {})
            _, marked = shoot(opening, h, 1, {h: 16})
            assert int(shot["loss"]) == 0 and marked["loss"] == 0
            assert shot["words"] == {
                u: bytes(q % 8 for q in bytes.fromhex(s)).hex()
                for u, s in marked["words"].items()
            }
            books = {}
            origin = {}
            if h not in (0, 1):
                _, identified = shoot(opening, h, 1, {h: tags[h]})
                assert identified["words"].keys() == shot["words"].keys()
                assert {
                    u: bytes(op % 8 for op in bytes.fromhex(raw)).hex()
                    for u, raw in identified["words"].items()
                } == shot["words"]
                origin = identified["words"]
                for station in (0, 1):
                    history = []
                    incomes = 0
                    for entry in after.journal(loc(station)):
                        history.append(entry)
                        incomes += entry["kind"] == "credit"
                        if incomes == 2:
                            break
                    assert incomes == 2 and opening.credit[loc(station)] == 0
                    books[station] = history
            row[h] = {
                "signal": marked,
                "passive": books,
                "identified": origin,
                "opening": {u: int(opening.credit[loc(int(u))]) for u in shot["words"]},
                "after": WAKE["prices"](rig, roster, after, (b, c)),
            }
        rows[mode] = {
            "prices": WAKE["prices"](rig, roster, opening, (b, c)),
            "shots": row,
        }
    return {"roster": roster, "sources": sources, "homes": [b, c], "rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    d = capture(14)
    assert capture(18) == d
    raw = json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Eighteen unrestricted releases, marked controls and local source bids match on two collars."
    )
