"""Pay two witnesses on the unmarked experiment to report their first local entries."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
PARENT = run_path(str(HERE.parent / "read.py"))
LAW = next(p for p in HERE.parents if (p / "SPEC.md").is_file())
pay = run_path(
    str(
        LAW
        / "experiments/particle_identification/propagation/ordinary_front/work/acquire.py"
    )
)["pay"]
CONTACTS = ("39576064", "79152129", "59364096", "19788033", "=0")
EXTERIOR = OLD["PRE"].parents[1] / "exterior"
FRESH = OLD["ORIG"]["FRESH"]


def run(width):
    from continuation import reserve, advance_reserved
    from engine import Settlement

    lab = OLD["LAB"]
    rig = lab["RIG"]["prepare"](width)
    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    before, _ = rig["source_bank"]([a])
    hand = before.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(
        replace(before.a, stock=before.stock.copy(), hand=hand, mask=before.mask.copy())
    ).advance()
    parent = PARENT["load"](HERE.parent / "books.json.gz")
    chart = parent["roster"].copy()
    earlier = PARENT["load"](OLD["PRE"])
    source_home = sorted(parent["sources"])
    shoot = lab["instrument"](rig, chart, set())
    reference = parent["rows"]["B3"]["shots"]["0"]["signal"]
    ring = PARENT["route"](0, reference, chart)[:10]

    def address(tag):
        if tag.startswith("="):
            return int(tag[1:])
        (h,) = (k for k in ring if str(k).endswith(tag))
        return h

    path = [address(v) for v in CONTACTS]
    terminal = 7
    rows = {}
    for name, donor, amount in (
        ("B3", earlier["donors"][0], 3),
        ("C3", earlier["donors"][1], 3),
        ("blank", earlier["donors"][0], 0),
    ):
        cut, _ = shoot(base, donor, amount, {})
        shots = {}
        for h in source_home:
            end, science = shoot(cut, h, 1, {})
            original = parent["rows"][name]["shots"][str(h)]
            assert science["words"] == {
                k: bytes(v % 8 for v in bytes.fromhex(raw)).hex()
                for k, raw in original["signal"]["words"].items()
            }
            books = {}
            for station in ring:
                journal = []
                incomes = 0
                for entry in end.journal(loc(station)):
                    journal.append(entry)
                    incomes += entry["kind"] == "credit"
                    if incomes == 2:
                        break
                assert incomes == 2 and cut.credit[loc(station)] == 0
                books[station] = journal

            def local(station):
                return books[station][1]["kind"] == "debit"

            primary, second = path[0], path[-2]

            def report(
                flip_primary=False, flip_second=False, full=False, flip_one=False
            ):
                line = [1, *path] if full else path
                sites = line + [terminal]
                grants = {loc(k): 10 if full else 7 for k in sites}
                live = reserve(end, grants)
                advance_reserved(live, grants, limit=0)

                def fresh(station):
                    i = loc(station)
                    m = int(end.credit[i] + end.debit[i])
                    return [int(v) % 8 for v in live.words(i)[m:]]

                def toward(station, dest, n):
                    while n:
                        ticket = pay(live, loc(station))
                        assert ticket is not None
                        n -= ticket[1] == str(dest)

                value = (
                    (3 if local(1) ^ flip_one else 1)
                    if full
                    else 1 + (local(primary) ^ flip_primary)
                )
                toward(line[0], line[1], value)
                for i, station in enumerate(line[1:-1], 1):
                    incoming = chart[str(station)]["incoming"].index(line[i - 1]) + 3
                    assert incoming in fresh(station) and all(
                        v >= 3 for v in fresh(station)
                    )
                    head = pay(live, loc(station))
                    assert head is not None
                    word = fresh(station)
                    mark = next(j for j, v in enumerate(word) if v < 3)
                    count = word[:mark].count(incoming)
                    assert count in ((1, 2, 3) if full else (1, 2))
                    if station in (primary, second) and count != 3:
                        flip = flip_primary if station == primary else flip_second
                        count = 1 + int(count == 2 or (local(station) ^ flip))
                    toward(station, line[i + 1], count - (head[1] == str(line[i + 1])))
                assert chart["0"]["incoming"].index(second) + 3 in fresh(0)
                toward(0, terminal, 1)
                assert chart[str(terminal)]["incoming"].index(0) + 3 in fresh(terminal)
                toward(terminal, 0, 1)
                tape = FRESH(end, live, mesh)
                for k in tape:
                    chart[k] = OLD["ROSTER"](mesh, int(k))
                assert str(b) not in tape and str(c) not in tape
                return {k: v.hex() for k, v in tape.items()}

            reports = {
                "full": report(full=True),
                "invert_one": report(full=True, flip_one=True),
            }
            if h not in (0, 1):
                reports.update(
                    ordinary=report(),
                    invert_first=report(flip_primary=True),
                    invert_second=report(flip_second=True),
                )
            shots[h] = {
                "books": books,
                "opening_0": int(end.credit[loc(0)]),
                "reports": reports,
            }
        rows[name] = shots
    return {"ring": ring, "path": path, "ack": terminal, "roster": chart, "rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    d = run(14)
    assert run(18) == d
    raw = json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("72 paid reports from completely unmarked experiments match on both collars.")
