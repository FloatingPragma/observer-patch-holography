"""Audit follow-up records, including ambiguous readings and a changed apparatus."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
launch = run_path(str(HERE / "pair_read.py"))
geom, q = launch["geom"], launch["q"]
near, after = geom["near"], geom["after"]
verify = run_path(str(HERE.parent / "read.py"))["verify"]
DIGESTS = {
    "mirror": "3f4aab375bd65bd162623010083ae7c8bdf0df79a57672555b1dce1b7944a015",
    "probe": "f7f773233a09c59f7eb720e36ad93b7f2aaddae723aed43b6632a7449b6384be",
    "relay": "4c09cfffef14ccdb08ee69515857a6ec11fb01eae3b669c26f03def276fb6d9b",
}
NAMES = ("pair", "split", "neutral")


def archive(mode):
    raw = gzip.decompress((HERE / f"{mode}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[mode]
    return json.loads(raw)


def payer(books, roster, u):
    """First new incoming entry at this station, skipping its own payments."""
    for x in bytes.fromhex(books.get(str(u), "")):
        if 3 <= x < 6:
            return roster[str(u)][1][x - 3]
    return None


def read(first, reply, roster, arc, mid, d):
    side = payer(first, roster, arc[mid])
    if side == arc[mid - 1]:
        return "pair"
    if side == arc[mid + 1]:
        return {arc[4]: "split", d: "neutral"}.get(payer(reply, roster, arc[5]))
    return None


def crosscheck(core, arc, mid, roster, trial, early, relay):
    w, a, b, c, i, j, k, t, d, f = core
    aims = dict(zip(core, (a, w, i, w, j, k, a, d, f, c), strict=True))
    for n, u in enumerate(arc):
        aims[u] = near(u)[0] if n == mid else arc[n + 1 if n < mid else n - 1]
    if relay:
        aims[after(b, i)] = b

    assert set(trial) == set(NAMES)
    for name in NAMES:
        shot = trial[name]
        expected = defaultdict(str)
        for cut in early[name]["cuts"]:
            for u, words in cut["entries"].items():
                expected[u] += words
        assert shot["first"] == expected
        stock = Counter(set(aims) - {c, arc[mid]})
        last = {u: (near(u).index(v) - 1) % 3 for u, v in aims.items()}

        def check(grants, books, holdings, previous):
            assert all(op < 6 for words in books.values() for op in bytes.fromhex(words))
            verify({"grants": grants, "books": books}, roster, holdings, previous)
            assert previous.keys() == aims.keys()

        check(early[name]["grants"], shot["first"], stock, last)
        assert stock == Counter(aims.keys())
        if relay:
            check([b], shot["reply"], stock, last)
        else:
            assert set(map(int, shot["single"])) == set(aims) - {w, c}
            for start, books in shot["single"].items():
                check([int(start)], books, stock.copy(), last.copy())
            check([b, b], shot["double"], stock, last)


def score(core, arc, mid, probes, roster, relay, votes, singles, sites):
    w, a, b, c, i, _, _, _, d, f = core
    separate = after(b, i) not in core + arc
    assert separate == bool(relay) and b not in q

    def exterior(words):
        return {int(u): s for u, s in words.items() if int(u) not in (w, c)}

    assert exterior(probes["split"]["first"]) == exterior(probes["neutral"]["first"])
    distinguish = []
    for u in set(core + arc) - {w, c}:
        split, neutral = (probes[n]["single"][str(u)] for n in NAMES[1:])
        if exterior(split) != exterior(neutral):
            assert u in (d, f)
            sites["D" if u == d else "F", q.get(u, 0)] += 1
            distinguish.append(u)
    singles[separate, len(distinguish)] += 1
    assert exterior(probes["split"]["double"]) != exterior(probes["neutral"]["double"])
    for name, trial in probes.items():
        ballots = (("B", b, w), ("A", a, w), ("F", f, c))
        vote = "".join(s for s, u, v in ballots if payer(trial["double"], roster, u) == v)
        votes[separate, name, vote] += 1
        if separate:
            assert read(trial["first"], trial["double"], roster, arc, mid, d) == name
            assert read(trial["first"], trial["single"][str(b)], roster, arc, mid, d) == (
                "pair" if name == "pair" else None
            )
            held, order = relay
            assert read(held[name]["first"], held[name]["reply"], order, arc, mid, d) == name
        else:
            assert read(trial["first"], trial["double"], roster, arc, mid, d) == (
                name if name != "neutral" else None
            )


def audit(initial, comparison, held):
    votes, singles, sites = Counter(), Counter(), Counter()
    assert len(comparison["trials"]) == 108 and len(held["trials"]) == 64
    for data in (comparison, held):
        assert len(data["rosters"]) == 2
        for rev, order in enumerate(data["rosters"]):
            launch["check_roster"](order, rev)
    for core, arc in geom["guides"](q):
        for rev, roster in enumerate(comparison["rosters"]):
            for mid in (5, 6):
                key = f"{core[0]}/{rev}/{mid}"
                early = initial["trials"][key]
                probes = comparison["trials"][key]
                crosscheck(core, arc, mid, roster, probes, early, False)
                relay = None
                if key in held["trials"]:
                    relay = held["trials"][key], held["rosters"][rev]
                    crosscheck(core, arc, mid, relay[1], relay[0], early, True)
                score(core, arc, mid, probes, roster, relay, votes, singles, sites)
    assert votes == {
        (True, "pair", "B"): 64, (True, "split", "A"): 64,
        (True, "neutral", "F"): 32, (True, "neutral", "AF"): 32,
        (False, "pair", "B"): 44, (False, "split", "A"): 42,
        (False, "neutral", "F"): 44, (False, "split", "AF"): 2,
    }
    assert singles == {(True, 0): 32, (True, 1): 20, (True, 2): 12, (False, 0): 44}
    assert sites == {("D", 0): 12, ("F", 0): 8, ("F", 1): 20, ("F", 2): 4}
    return votes, singles, sites


def return_audit(data):
    counts = Counter()
    assert len(data["trials"]) == 42 and len(data["rosters"]) == 2
    for rev, roster in enumerate(data["rosters"]):
        launch["check_roster"](roster, rev)
        for core, arc in geom["guides"](q):
            layout = geom["mirrors"](core)
            if layout is None:
                continue
            w, a, b, c, i, j, k, t, d, f = core
            arms, path, m, x = layout
            mid = len(path) // 2
            aims = dict(zip(core, (a, w, i, w, j, k, a, d, f, c), strict=True))
            aims.update(arms)
            trial = data["trials"][f"{w}/{rev}"]
            for key, missing in (("ready", {c, x}), ("empty", {c, x, m})):
                outside = []
                for name, grants in (("split", [w, c]), ("neutral", [c, c])):
                    first = trial[key][name]["first"]
                    reply = trial[key][name]["reply"]
                    assert first == trial["ready"][name]["first"]
                    outside.append({u: s for u, s in first.items() if int(u) not in (w, c)})
                    stock = Counter(aims.keys() - missing)
                    last = {u: (near(u).index(v) - 1) % 3 for u, v in aims.items()}
                    sent, losses = verify(dict(grants=grants, books=first), roster, stock, last)
                    assert not losses and sum(sent.values()) == 52 + (name == "split")
                    assert sent[c, arc[11], 0] == 2 and sent[arc[11], x, 0] == 1
                    assert all(sent[u, v, 0] for u in core for v in near(u))
                    assert str(path[mid]) not in first
                    sent, losses = verify(dict(grants=[b], books=reply), roster, stock, last)
                    assert not losses and all(tag == 0 for u, v, tag in sent)
                    if key == "ready":
                        expected = path[mid - 1 if name == "split" else mid + 1]
                        words = bytes.fromhex(reply[str(path[mid])])
                        assert launch["arrival"](words, roster[str(path[mid])][1]) == expected
                        assert sum(sent.values()) == 11 + mid
                    else:
                        assert str(path[mid]) not in reply
                        assert sum(sent.values()) == 2 and payer(reply, roster, m) == after(b, i)
                    counts[key, len(path)] += 1
                assert outside[0] == outside[1]
    assert counts == {("ready", 15): 72, ("ready", 21): 12,
                      ("empty", 15): 72, ("empty", 21): 12}
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(return_audit(archive("mirror")))
    first = launch["archive"]()
    print(launch["audit"](first))
    print(*audit(first, archive("probe"), archive("relay")), sep="\n")
