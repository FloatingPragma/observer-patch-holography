"""One local grant conditional on two receipts. Replay without the native engine."""

from collections import Counter, defaultdict
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "together.py"))
study, design = lab["study"], lab["design"]
contacts, working = study["contacts"], study["working"]
PAIRS = (design["DOUBLE"], (32674360, 32674364), (32674364, 32674367))


def replay(edges, names, grants, roster, timing, row):
    """Check all entries and the exact local cuts of the intervention."""
    v, q, w = (names[i] for i in (32674355, 32676940, 32674362))
    words = {int(i): bytes.fromhex(book) for i, (_, book) in row.items()}
    at = {int(i): n for i, (n, _) in row.items()}
    logs = defaultdict(bytearray)
    holds = Counter({u: 1 for u in edges})
    holds.update(grants)
    hand = {u: contacts(u).index(x) for u, x in edges.items()}
    lane = 0
    funded = False
    remaining = sum(map(len, words.values()))
    while True:
        active = {u for u in holds if holds[u] > 1}
        if not funded:
            heard = (v in logs and q in logs)
            if timing == "early" or (timing == "late" and not active) or (timing == "ask" and heard):
                assert all(len(logs.get(u, ())) == n for u, n in at.items())
                if timing == "ask":
                    for observer, sender in ((v, names[32674364]), (q, v)):
                        assert study["readout"](logs, observer, roster)[0] == (sender, 0)
                holds[w] += 1
                active.add(w)
                funded = True
        if not active:
            break
        incoming = defaultdict(list)
        for u in active:
            if u % 2 != lane:
                continue
            while holds[u] > 1:
                code = hand[u]
                target = contacts(u)[code]
                hand[u] = (code + 1) % 3
                logs[u].append(code)
                holds[u] -= 1
                incoming[target].append(u)
        for target, paid in incoming.items():
            priority = roster[str(target)][1]
            for u in sorted(paid, key=priority.index):
                logs[target].append(3 + priority.index(u))
                holds[target] += 1
                remaining -= 2
                assert remaining >= 0
        lane ^= 1
    assert funded and not remaining and logs == words
    code = words[w][at[w]]
    assert code < 3
    return contacts(w)[code], words[names[design["D"]]]


def verify():
    aperture = study["book"](HERE / "aperture.json.gz")
    data = study["book"](HERE / "inquiry.json.gz")
    assert len(data["rosters"]) == 2
    checks = Counter()
    for priority, roster in enumerate(data["rosters"]):
        for u, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(u))
            assert payers == sorted(filter(working, doors), reverse=bool(priority))
        for key, names, edges in design["mounts"]():
            label = f"{key}/{priority}"
            rows = aperture["data"][label]["slate"]
            ordinary = aperture["rosters"][priority]
            eligible = {}
            for pair, row in zip(lab["SLATE"], rows, strict=True):
                books = {int(i): bytes.fromhex(raw) for i, raw in row["books"].items()}
                if all(study["readout"](books, names[u], ordinary)[:1] == [(names[s], 0)]
                       for u, s in ((32674355, 32674364), (32676940, 32674355))):
                    eligible[pair] = books[names[design["D"]]]
            assert eligible.keys() == set(PAIRS)
            for pair, trials in zip(PAIRS, data["data"].pop(label), strict=True):
                assert set(trials) == {"early", "ask", "late"}
                for timing, row in trials.items():
                    destination, original = replay(edges, names, [names[i] for i in pair],
                                                   roster, timing, row)
                    assert original == eligible[pair]
                    double = pair == design["DOUBLE"]
                    assert destination == names[32674367 if double or timing == "early" else 32674347]
                    checks[timing, destination == names[32674367]] += 1
    assert not data["data"]
    return sorted(checks.items())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
