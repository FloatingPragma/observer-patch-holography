"""Reconstruct the four preparation histories from bilateral observer records."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "read.py"))
GRID = OPT["GRID"]
CHARGE = run_path(str(HERE.parent / "charge.py"))
X, L = 32676889, 32676876
FILTERS = {
    "empty": (7, 0, 0, 0),
    "AB": (1, 2, 4, 0),
    "AC": (1, 4, 2, 0),
    "both": (1, 2, 1, 4),
}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def signature(record):
    return json.dumps(record, sort_keys=True)


def verify(sense, run, old, filters):
    path = OPT["path_and_doors"](sense)
    tail = path[path.index(run["trigger"]) :]
    trees, chart, first = run["trees"], run["chart"], run["first"]
    target = [tr[0][-1] for tr in trees]
    assert list(map(tail.index, target)) == sorted(map(tail.index, target))
    assert tail[tail.index(target[2]) + 1] == first
    for key, (doors, slots) in chart.items():
        u = int(key)
        assert doors == [
            None if GRID["G"]["drains"](202, v) else v for v in GRID["peers"](u)
        ]
        assert [v for v in slots if v is not None] == GRID["inbound"](u)
    extra = {u for tr in trees for br in tr for u in br[:-1]}
    assert len(extra) == 35 and not extra.intersection(path)
    for tr in trees:
        assert len(tr) == 4
        for branch in tr:
            assert all(v in GRID["peers"](u) for u, v in zip(branch, branch[1:]))

    levels = set(extra).union(path, map(int, chart))
    roster = {u: GRID["peers"](u) for u in levels}
    # The original long-flight refinement proof covers the five roots, both
    # boundary slots and the periodic drain mask beyond this chart.
    nearby = levels | {v for vs in roster.values() for v in vs}
    roots = defaultdict(int)
    for u in nearby:
        root, tail_id, _ = GRID["coordinates"](u)
        roots[root] = max(roots[root], tail_id)
    bounds = {0: 16680449, 1: 14, 2: 48, 3: 3, 4: 3}
    assert all(t <= bounds[r] for r, t in roots.items())
    for level in range(12, 21):
        assert not GRID["G"]["compare"](roster, level, GRID["image"])

    attachment = {u: GRID["peers"](u) for u in extra | set(target)}
    for level in range(12, 203):
        assert not GRID["G"]["compare"](attachment, level, GRID["image"])

    for mode, inks in filters.items():
        seen = {key: Counter() for key in ("x", "receiver", "first")}
        guarded_pages = None
        identical_work = set()
        for contrast in ("2/early", "2/late", "4/early", "4/late", "dark"):
            dark = contrast == "dark"
            bit, spot = (2, "early") if dark else contrast.split("/")
            bit = int(bit)
            row = run["rows"][mode + "/" + contrast]
            payments = OPT["scatter"](chart, row["books"])
            predicted = defaultdict(list)
            selector_inks = [
                bit,
                6 - bit if spot == "early" else 0,
                6 - bit if spot == "late" else 0,
                7,
                8,
            ]
            leaves = []
            for i in (0, 1, 2, 4):
                ink = selector_inks[i]
                palette = (1, 2, 4, 0) if i == 0 else (2, 4, 8, 0)
                branch = trees[i][palette.index(ink)]
                leaves.append(branch[0])
                for u, v in zip(branch, branch[1:]):
                    predicted[u, v].append(ink)
            filt = trees[3]
            for br, ink in zip(filt, inks, strict=True):
                predicted[br[0], br[1]].append(ink)
            for j in (0, 2):
                predicted[filt[j][1], filt[j][2]].append(inks[j] | inks[j + 1])
            predicted[filt[0][2], target[3]].append(7)
            assert sorted(row["funds"]) == sorted(leaves + [br[0] for br in filt])
            primed = row["filter"][0]
            assert primed["marks"] == 7 and len(bytes.fromhex(primed["words"])) == 1
            assert set(primed["pages"]) == {
                k
                for k, flag in (
                    ("3", mode in ("AB", "both")),
                    ("5", mode in ("AC", "both")),
                    ("6", mode == "BC"),
                )
                if flag
            }
            if guarded_pages is None:
                guarded_pages = primed["pages"]
            assert primed["pages"] == guarded_pages
            if dark:
                assert payments == dict(predicted) and len(row["filter"]) == 1
                assert all(
                    row[key]["words"] == "" and row[key]["pages"] == {}
                    for key in ("first", "x")
                )
                continue
            marks = 1
            for u, v in zip(tail, tail[1:]):
                if u in target:
                    marks |= selector_inks[target.index(u)]
                predicted[u, v].append(marks)
            assert payments == dict(predicted)
            join = target[1 if spot == "early" else 2]
            author = tail[tail.index(join) - 1]
            assert tail.count(author) == path.count(author) == 1
            writer_words = bytes.fromhex(row["books"][str(author)])
            assert [w // 8 for w in writer_words] == [1 | bit] * 2
            assert writer_words[0] % 8 >= 3 > writer_words[1] % 8
            carried = {str(1 | bit): [author, 1]}
            read = row["first"]
            assert read["pages"] == carried and read["marks"] == 7
            merged = {**carried, **primed["pages"]}
            assert len(row["filter"]) == 2 and row["filter"][1]["pages"] == merged
            for station in ("x", "receiver"):
                observed = row[station]
                assert observed["pages"] == merged and observed["marks"] == 15
                words = bytes.fromhex(observed["words"])
                assert len(words) == 1 and words[0] // 8 == 15 and words[0] % 8 >= 3
                seen[station][signature(observed)] += 1
            seen["first"][signature(read)] += 1
            before = row["receiver_before"]
            assert (
                before["pages"] == {} and before["words"] == "" and before["marks"] == 0
            )
            assert OPT["scatter"](chart, row["onward"]) == {(X, L): [15]}
            assert CHARGE["check"](row["workers"]) == -3
            for stage in row["work"]:
                OPT["scatter"](chart, stage)
            low = OPT["projection"](row["work"])
            assert low == old["rows"]["optical"]["1/1"]
            identical_work.add(signature(low))
        n = {"empty": 4, "AB": 3, "AC": 3, "both": 1, "BC": 4}[mode]
        assert len(seen["first"]) == 4 and len(identical_work) == 1
        sizes = {1: [4], 3: [1, 1, 2], 4: [1, 1, 1, 1]}[n]
        for who in ("x", "receiver"):
            assert sorted(seen[who].values()) == sizes
        print(
            f"Flight {sense:+}, {mode}: X and its receiver distinguish {n}/4 histories."
        )


def main():
    baseline = load(HERE.parent.parent / "books.json.gz")
    for filename, filters in (
        ("books.json.gz", FILTERS),
        ("singleton.json.gz", {"BC": (2, 4, 1, 0)}),
    ):
        for sense, run in load(HERE / filename).items():
            verify(int(sense), run, baseline[f"{sense}/flight"], filters)
    print("One restored job and the same −3 outlet reading on all illuminated cuts.")


if __name__ == "__main__":
    assert __debug__
    main()
