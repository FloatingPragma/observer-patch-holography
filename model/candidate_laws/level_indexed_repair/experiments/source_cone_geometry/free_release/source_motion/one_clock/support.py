"""Transport only the observer books on a quiet extension of the prepared laboratory."""

from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
GRID = run_path(str(LAW / "experiments/particle_identification/levels.py"))
load = run_path(str(HERE.parent / "read.py"))["load"]
door = GRID["door"]
drains = GRID["drains"]


def footprint(words, chart):
    used = set()
    for name, data in words.items():
        u = int(name)
        for b in bytes.fromhex(data):
            op = b % 8
            assert op < 6
            v = chart[name]["doors" if op < 3 else "incoming"][op % 3]
            assert v is not None
            used.add((u, op, v))
    return used


def map_ports(chart, level):
    image = {0: 0}
    todo = deque([0])
    while todo:
        u = todo.popleft()
        for k, v in enumerate(chart[str(u)]["doors"]):
            assert v is not None
            w, back = door(level, image[u], k)
            assert door(level, w, back) == (image[u], k)
            if v in image and image[v] != w:
                return None
            if v not in image:
                image[v] = w
                if str(v) in chart:
                    todo.append(v)
    assert set(map(int, chart)) <= image.keys()
    if len(image) != len(set(image.values())):
        return None
    return image


def main():
    footprints = defaultdict(set)
    chart = {}
    for name in ("books", "held"):
        panel = load(HERE / (name + ".json.gz"))["18"]
        for h, t in panel["roster"].items():
            assert chart.setdefault(h, t) == t
        for tr in panel["trials"].values():
            baseline = footprint(tr["formation"], chart)
            for branch in tr["opening_bids"]:
                for ledger in branch:
                    baseline.update(footprint(ledger, chart))
            for shot in tr["continuation"].values():
                active = (
                    baseline
                    | footprint(shot["idle"], chart)
                    | footprint(shot["report"], chart)
                )
                for _, _, offers, _ in shot["x_receipts"]:
                    for branch in offers:
                        for ledger in branch:
                            active.update(footprint(ledger, chart))
                footprints["flight, reports and bids"].update(active)
                survey = shot["survey"]
                # Purchases start at the measured landing, before the reporting intervention.
                base = (
                    baseline
                    | footprint(shot["cut"], chart)
                    | footprint(survey["zero"]["book"], chart)
                )
                for n, group in survey["columns"].items():
                    for buyer, row in group.items():
                        footprints[n].update(
                            base
                            | footprint(row["book"], chart)
                            | {(int(buyer), 6, int(buyer))}
                        )
    for u, t in chart.items():
        true = [door(202, int(u), i)[0] for i in range(3)]
        assert true == t["doors"] and sorted(true) == t["incoming"]
    for n in (3, 4, 5, 6, 7, 8, 202):
        img = map_ports(chart, n)
        if img is None:
            print(n, "full enrolled chart fails the named door identification")
            continue
        assert [img[u] for u in sorted(img)] == sorted(img.values())
        assert all(
            [img[v] for v in t["incoming"]] == sorted(img[v] for v in t["incoming"])
            for t in chart.values()
        )
        failures = {}
        for section, entries in footprints.items():
            sites = {u for u, _, _ in entries} | {v for _, _, v in entries}
            wrong_slot = set()
            for u, op, v in entries:
                if 3 <= op < 6:
                    incoming = [
                        img[s]
                        for s in chart[str(u)]["incoming"]
                        if not drains(n, img[s])
                    ]
                    if op - 3 >= len(incoming) or incoming[op - 3] != img[v]:
                        wrong_slot.add((u, op - 3))
            if n != 7 or section == "flight, reports and bids":
                assert not wrong_slot
            changed = [u for u in sorted(sites) if drains(n, img[u]) != drains(202, u)]
            assert not any(drains(202, u) for u in sites)
            failures[section] = len(changed)
            print(
                n,
                section,
                len(sites),
                "active sites;",
                len(wrong_slot),
                "changed incoming slots; collector roles",
                [(u % 1000000, img[u]) for u in changed],
            )
        if n in (4, 5, 6, 8, 202):
            assert not any(failures.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
