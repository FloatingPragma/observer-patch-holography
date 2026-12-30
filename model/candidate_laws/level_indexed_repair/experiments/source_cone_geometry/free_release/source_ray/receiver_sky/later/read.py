"""Follow a single free unit and compare the nth arrival at each physical receiver."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RAY = run_path(str(HERE.parents[1] / "read.py"))
ARMS = ("C3", "blank", "direct")


def numbered(flight, sources):
    result = {}
    count = Counter()
    for i, (payer, receiver) in enumerate(zip(flight, flight[1:]), 1):
        if receiver is None or payer in sources or receiver in sources:
            break
        count[receiver] += 1
        result[receiver, count[receiver]] = payer, i
    return result


def census(data, cases):
    sources = set(data["sources"])
    enrolled = set(map(int, data["trials"]["C3"]["formation"]))
    chart = data["roster"]
    positives = []
    counts = Counter()
    for h in sorted(cases["C3"], key=int):
        paths = {}
        for arm in ARMS:
            words = cases[arm][h]
            trip = RAY["path"](int(h), words, chart)
            paths[arm] = numbered(trip, sources)
        common = set.intersection(*(set(book) for book in paths.values()))
        union = set.union(*(set(book) for book in paths.values()))
        for receiver, nth in sorted(union):
            if receiver in enrolled or receiver == int(h):
                continue
            key = (receiver, nth)
            if key not in common:
                counts["missing"] += 1
                continue
            (formed, fstep), (blank, bstep), (direct, dstep) = (
                paths[a][key] for a in ARMS
            )
            counts["first" if nth == 1 else "later"] += 1
            if blank != direct:
                counts["direct differs"] += 1
            elif formed != blank:
                positives.append(
                    (int(h), receiver, nth, formed, blank, fstep, bstep, dstep)
                )
    return dict(counts), positives


def archived():
    old = RAY["M"]["load"](HERE.parents[1] / "transparent.json.gz")
    for width in ("14", "18"):
        row = old[width]
        cases = {a: row["trials"][a]["continuation"]["rays"] for a in ARMS}
        out = census(row, cases)
        print(
            "old",
            width,
            out[0],
            len(out[1]),
            [[v % 1000000 for v in k] for k in out[1]][:16],
        )
        if width == "14":
            first = out
        else:
            assert out == first
    return first


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    old, positive = archived()
    assert old == {"first": 162, "later": 23, "missing": 28} and not positive
    for file in ("books", "equal"):
        complete = RAY["M"]["load"](HERE / (file + ".json.gz"))
        assert complete["14"]["trials"] == complete["18"]["trials"]
        for width, row in complete.items():
            for radius in ("4", "7"):
                cases = {}
                supplies = []
                for arm in ARMS:
                    trial = row["trials"][arm]
                    r = trial["continuation"][radius]
                    assert r["bids"] == trial["opening_bids"]
                    supplies.append(set(r["grants"]))
                    cases[arm] = {h: x["tag"] for h, x in r["shots"].items()}
                    for h, x in r["shots"].items():
                        plain = x["plain"]
                        tagged = x["tag"]
                        assert plain.keys() == tagged.keys()
                        assert all(
                            bytes(w & ~(8 << 3) for w in bytes.fromhex(tagged[k]))
                            == bytes.fromhex(plain[k])
                            for k in plain
                        )
                if file == "books":
                    assert supplies[0] == supplies[1] == supplies[2]
                else:
                    assert supplies[1] == supplies[2] and supplies[0] <= supplies[1]
                    assert {k % 1000000 for k in supplies[1] - supplies[0]} == {
                        364114,
                        788146,
                    }
                counts, pos = census(row, cases)
                if file == "books":
                    assert not pos
                else:
                    assert len(pos) == (1 if radius == "4" else 2)
                if width == "14":
                    print(
                        "New guide",
                        file,
                        radius,
                        counts,
                        "directions",
                        [[v % 1000000 for v in k] for k in pos],
                    )
