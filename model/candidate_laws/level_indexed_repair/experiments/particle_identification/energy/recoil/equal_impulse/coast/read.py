"""Follow one funding origin and time its passage using only local delivered records."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parents[1] / "read.py"))


def load(name):
    return json.loads(gzip.decompress(name.read_bytes()))


def trace(trial, near, priority):
    """Unfold paired tickets. A possible choice between two funding origins fails the test."""
    pages = {int(k): bytes.fromhex(v) for k, v in trial["pages"].items()}
    after = defaultdict(list)
    for station, index, grants in trial["grants"]:
        after[station, index].append(grants)
    sent, got = {}, {}
    counts = Counter()
    parents, steps = {}, {}
    for u, page in pages.items():
        previous = []
        for i in range(len(page) + 1):
            if (u, i) in after:
                node = (u, i, "fund")
                parents[node] = previous
                (n,) = after.pop((u, i))
                steps[node] = ("fund", n)
                previous = [node]
            if i == len(page):
                break
            word = page[i]
            assert 0 <= word < 6
            node = (u, i, "ticket")
            parents[node] = previous
            previous = [node]
            if word < 3:
                v = near[u][word]
                counts[u, v, "tx"] += 1
                edge = u, v, counts[u, v, "tx"]
                sent[edge] = node
                steps[node] = "tx", edge
            else:
                v = priority[u][word - 3]
                counts[v, u, "rx"] += 1
                edge = v, u, counts[v, u, "rx"]
                got[edge] = node
                steps[node] = "rx", edge
    assert not after and sent.keys() == got.keys()
    for k, node in got.items():
        parents[node] = [*parents[node], sent[k]]
    route = []
    stock = Counter()
    tickets = {}
    target = None
    origin = trial["origin"]
    for node in TopologicalSorter(parents).static_order():
        u = node[0]
        kind, key = steps[node]
        if kind == "fund":
            if u == origin:
                assert target is None and key == 1
                target = u
                route.append(u)
            stock[u] += key
        elif kind == "tx":
            assert stock[u] > 0
            carries = target == u
            if carries:
                assert stock[u] == 1
                target = key
            tickets[key] = carries
            stock[u] -= 1
        else:
            stock[u] += 1
            if tickets[key]:
                assert target == key
                target = u
                route.append(u)
    return route, pages


def timed(data, name, reference, ready):
    tag, case, when, length, slow, flip = name.split("/")
    settings = data["lines"][tag]
    h, f = settings["gate"], settings["finish"]
    rail = settings["slow" if int(slow) else "signal"]
    pilot = settings["pilots"][length]
    near = {int(k): v for k, v in data["near"].items()}
    priority = {int(k): v for k, v in data["priority"].items()}
    if int(flip):
        priority[f] = priority[f][::-1]
    t = data["trials"][name]
    path, pages = trace(t, near, priority)
    expected = [settings["trap"]] if case == "local" else reference[tag]
    lead = settings.get("lead", [settings["trap"], h])
    full = expected + lead[1:] + rail[1:]
    assert path == full or (ready and path == full + [t["side"]]), (name, path, full)

    def word(u):
        return [
            ("to", near[u][b]) if b < 3 else ("from", priority[u][b - 3])
            for b in pages[u]
        ]

    hub = word(h)
    final = word(f)
    source = rail[-2]
    clock = pilot[-2]
    depart = [n for side, n in hub if side == "to"]
    order = {
        "off": [rail[1]],
        "early": [pilot[1], lead[-2], rail[1]],
        "late": [rail[1], pilot[1]],
    }
    assert depart == order[when] and source != clock
    if when == "off":
        assert final == [("from", source)]
        return "solo"
    for u, v in zip(pilot[1:-1], pilot[2:]):
        assert word(u) == [("from", pilot[pilot.index(u) - 1]), ("to", v)]
    incoming = [v for k, v in final if k == "from"]
    assert sorted(incoming) == sorted((source, clock))
    if ready and len(final) == 2:
        return "together"
    if ready:
        assert len(final) == 3 and final[1] == ("to", t["side"])
        assert word(t["side"]) == [("from", f)]
    else:
        assert len(final) == 2
    return "target" if incoming[0] == source else "clock"


def main():
    initial = load(HERE.parent / "books.json.gz")
    near = {int(k): v for k, v in initial["near"].items()}
    priority = {int(k): v for k, v in initial["priority"].items()}
    reference = {}
    for tag in ("0", "2", "4"):
        arm = initial["trials"][f"1/{tag}/0"]
        states, amb, *_ = OLD["follow"](arm, near, priority)
        assert not amb and len(states) == 1
        ((_, routes),) = states
        reference[tag] = list(routes[arm["donors"].index(2027)])
    empty, book = (load(HERE / n) for n in ("books.json.gz", "ready.json.gz"))
    assert empty["lines"] == book["lines"]
    assert (
        empty["trials"].keys() == book["trials"].keys() and len(book["trials"]) == 456
    )
    scores = {}
    empty_scores = {}
    for name in book["trials"]:
        vacant = timed(empty, name, reference, False)
        paid = timed(book, name, reference, True)
        assert paid == vacant or paid == "together"
        tag, case, when, length, slow, flip = name.split("/")
        key = (tag, case, when, int(length), int(slow), int(flip))
        scores[key] = paid
        empty_scores[key] = vacant
    expected = set()
    for tag, line in book["lines"].items():
        lengths = set(map(int, line["pilots"]))
        assert lengths == {4, 6, 10, 12, 18, 24, 26}
        assert len(line["signal"]) == 9 and len(line["slow"]) == 13
        for name in ("signal", "slow"):
            data_path = line[name]
            for n, pilot in line["pilots"].items():
                assert len(pilot) == int(n) + 1
                assert set(pilot) & set(data_path) == {line["gate"], line["finish"]}
        for case in ("solo", "local") if tag == "0" else ("hit", "steered", "local"):
            expected.add((tag, case, "off", 4, 0, 0))
            expected.update(
                (tag, case, when, n, slow, flip)
                for when in ("early", "late")
                for n in lengths
                for slow in (0, 1)
                for flip in (0, 1)
            )
    assert expected == scores.keys()
    for (tag, case, when, n, slow, flip), value in scores.items():
        if when == "off":
            continue
        assert scores[tag, case, when, n, slow, 1 - flip] == value
        opposite = [empty_scores[tag, case, when, n, slow, k] for k in (0, 1)]
        assert (opposite[0] != opposite[1]) == (value == "together")
        if case == "hit":
            assert scores[tag, "steered", when, n, slow, flip] == value
        if when == "late":
            cutoff = 10 if slow else 6
            assert value == (
                "clock" if n < cutoff else "target" if n > cutoff else "together"
            )
        if n == 24 and when == "early" and not slow:
            assert value == "target"
    for tag, case in (("0", "solo"), ("2", "hit"), ("4", "hit")):
        lengths = sorted(map(int, book["lines"][tag]["pilots"]))
        print(
            tag,
            "normal science, same endpoints, early and late reference",
            *[
                [scores[tag, case, when, n, 0, 0] for n in lengths]
                for when in ("early", "late")
            ],
        )
    print(
        "912 paid exposures. Late coincidence moves from the six-contact clock path to ten on the lengthened science rail."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
