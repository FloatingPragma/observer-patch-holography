"""Bound the initial physical neighbourhood for each witnessed clock prefix."""

from bisect import bisect_left
from collections import Counter
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
READ = run_path(str(PARENT / "read.py"))
G = run_path(str(HERE / "geometry.py"))
RIG = READ["RIG"]
SOURCE = G["CENTRE"]
GLOBAL = G["REGION"](SOURCE, G["CHECK"])
FILES = {0: "wider.json.gz", 2: "train.json.gz", 4: "long_train.json.gz"}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


@cache
def extent(u, radius):
    guard = G["REGION"](u // 2, radius)
    return max(GLOBAL[h] for h in guard)


def clipped(book, length):
    return bytes.fromhex(book)[:length]


def main():
    # Independent recursive full-sphere contacts, protected collectors,
    # opening holdings, hands, marks and receiver priority slots.
    assert G["signature"](G["expected"]()) == json.loads((HERE / "geometry.json").read_text())
    acquisitions = load(HERE / "layers.json.gz")
    assert len(acquisitions) == 42
    checks = Counter()
    core = {}
    wide = {}
    for variant, filename in FILES.items():
        published = load(PARENT / filename)
        paths = {0: RIG["PATHS"], 2: RIG["TRAIN"], 4: RIG["LONG_TRAIN"]}[variant]
        ids, _, contacts = RIG["layout"](202, paths)
        for delay in (0, 1):
            for arm in RIG["ARMS"]:
                stem = f"{variant}/{delay}/{arm}"
                row = acquisitions[stem + "/0"]
                assert row["gate"] == 4 * delay
                old = published[f"202/44/1/{delay}"][arm]
                assert row["paid"] == old["early"]
                # The gate and both ends of each mounted instruction lie in
                # fixed initial support before any mounted action is taken.
                source = str(ids[RIG["CENTRE"]])
                gate_words = READ["books"](202, {"books": row["words"]}, paths)
                if delay:
                    before = row["lengths"][source][3]
                    assert gate_words[RIG["CENTRE"]][:before].count(4) == 0
                    assert gate_words[RIG["CENTRE"]][before] == 4
                supplied = {ids[p] for k in RIG["ARMS"][arm] for p in paths[k]}
                supplied.update((ids[RIG["CENTRE"]], ids[contacts(RIG["CENTRE"])[1]]))
                gate_radius = max(extent(u, row["gate"]) for u in supplied)
                assert gate_radius <= 11
                for j, point in enumerate(RIG["STATIONS"]):
                    name = str(ids[point])
                    word = gate_words[point]
                    total = 9 if variant == 0 else 11
                    limited = []
                    for tick in range(1, total + 1):
                        closes = READ["closed_prefix"](word, tick)
                        layer = bisect_left(row["lengths"][name], closes)
                        assert layer > 0 and layer % 2 == 0
                        assert word[closes - 1] < 3
                        assert row["lengths"][name][layer - 1] < closes
                        radius = max(extent(ids[point], layer - 1), gate_radius)
                        # Each neighbouring register sends on the previous
                        # layer. Its incoming history and entire dispatch
                        # there need at most layer-2 links of initial state.
                        assert all(extent(ids[q], layer - 2) <= radius for q in contacts(point))
                        records = {name: closes}
                        for q in contacts(point):
                            neighbour = str(ids[q])
                            records[neighbour] = row["lengths"][neighbour][layer - 1]
                        for u, length in records.items():
                            assert len(bytes.fromhex(old["books"][u])) >= length
                            assert clipped(old["books"][u], length) == clipped(row["words"][u], length)
                        checks["raw clock and payer prefixes"] += 1
                        limited.append((layer, radius))
                        if radius <= 44:
                            checks["guard inside 44"] += 1
                            if arm in ("both", "blank"):
                                other = acquisitions[stem + "/1"]
                                for u, length in records.items():
                                    assert clipped(other["words"][u], length) == clipped(row["words"][u], length)
                        if variant == 0:
                            assert radius <= 44
                    if arm == "both":
                        clocks = [t + 1 for t, v in enumerate(READ["readings"](word)[:total]) if v != 0]
                        last = limited[clocks[-1] - 1]
                        core[variant, delay, j] = last
                    wide.setdefault((variant, j), []).append(limited[-1])
            # Every outside register was funded and labelled in the stress arm.
            # Actual matching exterior-origin marks reach each named receiver.
            other = acquisitions[f"{variant}/{delay}/both/1"]
            for point, promised in zip(RIG["STATIONS"], (45, 41, 37), strict=True):
                u = str(ids[point])
                first = next(i for i, op in enumerate(bytes.fromhex(other["words"][u]), 1) if op >= 8)
                assert bisect_left(other["lengths"][u], first) == promised
    assert core[0, 0, 2] == (26, 36) and core[0, 1, 2] == (30, 40)
    assert core[2, 0, 2] == (30, 40) and core[2, 1, 2] == (34, 44)
    assert core[4, 0, 2] == (38, 48) and core[4, 1, 2] == (42, 52)
    assert checks["raw clock and payer prefixes"] == 930
    print("Last nonzero signed reading, service layer and sufficient radius from source")
    for key in sorted(core):
        print(key, core[key])
    print("All scored prefixes including controls, layer and radius maxima")
    for key in sorted(wide):
        print(key, max(wide[key]))
    print(dict(checks))


if __name__ == "__main__":
    assert __debug__
    main()
