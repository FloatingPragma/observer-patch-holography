"""Predict each quiet trace by inserting the unused recorded source circuits."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
load = BASE["LOAD"]
opt = BASE["OPT"]


def follow(payer, words, prior, roster):
    events, tickets, _ = opt["books"](prior, words, roster)
    signed = opt["ordinary"](payer, tickets, set())
    assert signed and len(signed) == len(tickets)
    path = [payer] + [q[0] for _, q in signed]
    end = signed[-1][1]
    for (_, old), (new, _) in zip(signed, signed[1:]):
        assert old[0] == new[0] and old[1] + 1 == new[1]
    for h, data in words.items():
        prior[h] += data
    return path, events[end]


def decompose(walk):
    stack = []
    cycles = []
    for point in walk:
        if point in stack:
            i = stack.index(point)
            cycles.append(stack[i:])
            del stack[i + 1 :]
        else:
            stack.append(point)
    assert stack == walk[:1] and sum(map(len, cycles)) == len(walk) - 1
    return cycles


def insert(path, unused):
    """Undo the drive, last erased cycle first, at the first payment in its support."""
    restored = list(path)
    for i in reversed(range(len(unused))):
        loop = unused[i]
        for j, payer in enumerate(restored[:-1]):
            if payer in loop:
                k = loop.index(payer)
                restored[j:j] = loop[k:] + loop[:k]
                unused[i] = []
                break
    return restored


def examine(panel):
    chart = panel["roster"]
    ring = panel["ring"]
    observations = {}
    for mode, box in panel["trials"].items():
        c = ring[0]
        old = box["initial"]
        prior = dict(old)
        history, _ = follow(c, box["drive"], prior, chart)
        assert history == (ring if mode == "ring" else [c, ring[1], c])
        loops = decompose(history)
        for screen in ("near", "far", "intercept"):
            catchers = set(box["layers"][0 if screen == "near" else 1])
            if screen == "intercept":
                catchers.add(ring[3])
            protected = catchers.isdisjoint(history)
            emitters = [ring[2], ring[5], c] + (
                [] if screen == "near" else [box["exterior"]]
            )
            for series in ("single", "mixed", "feedback"):
                signed = {}
                for label, start in (("quiet", old), ("drive", prior)):
                    ledger = dict(start)
                    runs = []
                    last_port = 0
                    for j, (payer, stop, words) in enumerate(
                        box["cases"][f"{screen}/{series}/{label}"]
                    ):
                        index = {"single": 0, "mixed": j, "feedback": j + last_port}[
                            series
                        ] % len(emitters)
                        assert payer == emitters[index]
                        path, word = follow(payer, words, ledger, chart)
                        assert path[-1] == stop and stop in catchers
                        assert catchers.isdisjoint(path[1:-1])
                        last_port = word % 8 - 3
                        assert chart[str(stop)]["incoming"][last_port] == path[-2]
                        runs.append((path, word))
                    assert len(runs) == 18
                    signed[label] = runs
                unused = list(loops)
                changed = Counter()
                for i, ((driven, one), (quiet, two)) in enumerate(
                    zip(signed["drive"], signed["quiet"], strict=True), 1
                ):

                    def add(name, value):
                        if value:
                            changed[name] += int(value)

                    if protected:
                        assert insert(driven, unused) == quiet
                        assert driven[-2:] == quiet[-2:] and one % 8 == two % 8
                    add("route", driven != quiet)
                    add("source-bit", (one // 8 & 8) != (two // 8 & 8))
                    add("payload", one // 8 != two // 8)
                    add("endpoint", driven[-1] != quiet[-1])
                    add("port", (driven[-1], one % 8) != (quiet[-1], two % 8))
                    add("quiet minus driven", len(quiet) - len(driven))
                    add(
                        "crossed",
                        any(u in history for u in driven[1:-1] if u != driven[0]),
                    )
                if protected:
                    assert changed["quiet minus driven"] == len(history) - 1 - sum(
                        map(len, unused)
                    )
                    assert changed["route"] <= len(loops)
                key = (mode, screen, series)
                observations[key] = dict(changed)
                print(*key, dict(changed))
    return observations


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    widths = load(HERE / "books.json.gz")
    outcomes = {w: examine(box) for w, box in widths.items()}
    assert outcomes["14"] == outcomes["18"]
    assert any(
        row.get("port", 0)
        for (mode, screen, _), row in outcomes["18"].items()
        if mode == "ring" and screen == "intercept"
    )
