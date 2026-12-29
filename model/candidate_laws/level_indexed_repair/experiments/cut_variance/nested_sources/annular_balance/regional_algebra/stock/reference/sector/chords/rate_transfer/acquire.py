"""Mount unequal local marked clocks before collecting withheld cross-marker returns."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parents[3]
CUT = next(p for p in HERE.parents if p.name == "cut_variance")


def shot(bank, law, pay, path, payers, gains, held):
    src, target = path[0], path[-1]
    full = path + path[-2::-1]
    n = len(path) - 1
    limits = dict.fromkeys(path, 6)
    limits.update({h: 3 * g * (n + 10) for h, g in zip(payers, gains)})
    s = law["reserve"](bank, limits)
    law["advance_reserved"](s, limits, limit=0)
    step = mirror_marks = 0
    lane = src % 2
    tags = []
    while step < 2 * n:
        for home, clock, gain in zip((src, target), payers, gains):
            if clock % 2 == lane:
                before = int(s.credit[home])
                pay(s, array("i", [clock] * 3 * gain))
                assert s.credit[home] - before == gain
                if step == n and home == target:
                    mirror_marks += gain
        u, v = full[step : step + 2]
        if u % 2 == lane and not (held and step == n and mirror_marks < 5):
            door = list(s.near[u]).index(v)
            needed = (door - int(s.hand[u])) % 3 + 1
            pay(s, array("i", [u] * needed))
            assert int(s.words(v)[-1]) & 7 == 3 + list(s.priority[v]).index(u)
            tags.append([u, door, int(s.sent[u, door])])
            step += 1
        lane = 1 - lane
    return dict(tags=tags, words=law["paid_words"](bank, s))


def collect(stage):
    old = run_path(str(STOCK / "parity/ranging/read.py"))["load"]
    topo = old(HERE.parent / "books.json.gz")["routes"]
    law = run_path(str(CUT / "acquire.py"))
    pay = run_path(str(CUT / "source_telemetry/held_work/measure.py"))["pay"]
    sector = old(HERE.parents[1] / "books.json.gz")["trials"]["primary"][:63]
    base = law["Settlement"](
        law["prepare"](202, seed=1525, stock=4, reverse_priority=True)
    ).advance()
    result = {}
    for option in (9,) if stage == "training" else (9, 4, 6):
        bank = law["settle"](base, [3, option])
        source = law["paid_words"](base, bank)
        assert sum(row["source"] == source for row in sector) == 21
        rows = {}
        for name, r in topo.items():
            if "reason" in r:
                continue
            family = list(map(int, name.split("/")[1].split("-")))
            for way in (0, 1):
                is_train = option == 9 and way == 0 and family in ([0, 1], [1, 2])
                if is_train != (stage == "training"):
                    continue
                sign = 1 if way == 0 else -1
                path = r["path"][::sign]
                clocks = r["clockPayers"][::sign]
                gains = [x + 1 for x in family[::sign]]
                for mode in ("immediate", "held"):
                    key = f"{name}/{way}/{mode}"
                    rows[key] = shot(
                        bank, law, pay, path, clocks, gains, mode == "held"
                    )
        touched = {int(h) for row in rows.values() for h in row["words"]}
        starts = {}
        for h in touched:
            c = Counter(int(w) & 7 for w in bank.words(h))
            starts[str(h)] = dict(
                credit=int(bank.credit[h]), counts=[c.get(i, 0) for i in range(6)]
            )
        result[str(option)] = dict(starts=starts, windows=rows)
        print(stage, option, len(rows), flush=True)
    return result


def install(path, data, record):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--stage", choices=("both", "training", "withheld"), default="both"
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    if args.stage != "withheld":
        install(HERE / "training.json.gz", collect("training"), args.record)
    if args.stage != "training":
        # Before acquiring any holdout require the trained file to exist and
        # verify it from training tickets alone.
        run_path(str(HERE / "read.py"))["frozen"](False)
        install(HERE / "withheld.json.gz", collect("withheld"), args.record)
