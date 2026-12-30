"""Measure the phase in two unsegmented local books and check withheld flight cuts."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE.parent / "read.py"))
LOAD = TEST["read"]
S = TEST["S"]
N, W, P, Z = TEST["CREW"]


def rotate(word, k):
    return word[k:] + word[:k]


def period(word):
    return next(k for k in range(1, len(word) + 1) if rotate(word, k) == word)


def read_drive(drive, start, ticks, graph, recurrent=True):
    assert len(drive) == 36
    before = start
    for job in drive:
        TEST["inspect"](job, graph, ticks, before, funds=[Z])
        before = job["after"]

    def cycle(u, n):
        word = b"".join(bytes.fromhex(t["words"][str(u)]) for t in drive)
        if not recurrent:
            return word[:n]
        assert len(word) == 2 * n and word[:n] == word[n:] and period(word[:n]) == n
        return word[:n]

    z, n = cycle(Z, 24), cycle(N, 18)
    assert sum(x >= 3 for x in n[:13]) == 7 and n[12] >= 3 and z[0] < 3
    if not recurrent:
        return z, n
    assert sum(x >= 3 for x in z) == 3 and sum(x >= 3 for x in n) == 9
    assert sum(x >= 3 for x in n[:11]) == 6 and n[10] >= 3 and z[0] < 3
    return z, n


def prefix(pair, i=1, j=11):
    return pair[0][:i], pair[1][:j]


def probes(data, graph, transient):
    records = {}
    for load, row in data["ordinary"].items():
        start = data["preparation"]["start"]
        ticks = {}
        for letter, step in zip(load, row["setup"], strict=True):
            TEST["inspect"](step, graph, ticks, start, funds=[TEST["LOCAL"][letter]])
            start = step["after"]
        words = read_drive(row["drive"], start, ticks, graph)
        TEST["unique"](records, S["direct"](load), words)
    assert len(records) == len(set(records.values())) == 54
    assert [len(set(t)) for t in zip(*records.values())] == [36, 21]
    full = {
        (i, j)
        for i in range(25)
        for j in range(19)
        if len({prefix(w, i, j) for w in records.values()}) == 54
    }
    assert full == {
        (i, j)
        for i in range(25)
        for j in range(19)
        if (i >= 1 and j >= 11) or (i >= 18 and j >= 9)
    }
    # Integer translations of the input class versus fixed offsets of local words.
    for index, length in enumerate([24, 18]):
        allowed = []
        for a, b in sorted(records):
            target = records[a, b][index]
            for k in range(length):
                if rotate(records[0, 0][index], k) != target:
                    continue
                if all(
                    rotate(w[index], k) == records[(x + a) % 18, (y + b) % 3][index]
                    for (x, y), w in records.items()
                ):
                    allowed.append((a, b, k))
        assert allowed == [(0, 0, 0)]
    for left, right, offsets in (
        ("Z", "N", (2, 2)),
        ("NN", "WP", (2, 0)),
        ("NNZZ", "WPZZ", (4, 2)),
    ):
        old, new = S["direct"](left), S["direct"](right)
        assert ((new[0] - old[0]) % 18, (new[1] - old[1]) % 3) == (14, 0)
        for w1, w2, k in zip(records[old], records[new], offsets, strict=True):
            assert rotate(w1, k) == w2
    assert records[S["direct"]("P")][0] == records[S["direct"]("W")][0]
    all_words = [(v, k) for k, v in records.items()]
    home = data["preparation"]["start"]
    assert (
        set(tuple(map(int, k)) for k in transient) == set(S["ALL"]) - S["reachable"]()
    )
    for label, record in transient.items():
        state = tuple(map(int, label))
        setup = record["setup"]
        ticks = {}
        turns = [u for u, k in zip(TEST["CREW"], state, strict=True) for _ in range(k)]
        TEST["inspect"](setup, graph, ticks, home, turns=turns)
        assert TEST["offsets"](setup["after"], home) == state
        action = read_drive(record["drive"], setup["after"], ticks, graph, False)
        all_words.append((action, S["charge"](state)))

    def unique(i, j):
        d = {}
        return all(d.setdefault(prefix(w, i, j), q) == q for w, q in all_words)

    assert all(
        unique(i, j) == ((i >= 1 and j >= 13) or (i >= 21 and j >= 11))
        for i in range(25)
        for j in range(19)
    )
    return (
        {prefix(w, 1, 13): q for w, q in all_words},
        {prefix(w): q for q, w in records.items()},
    )


def main():
    runs = LOAD(HERE / "books.json.gz")
    calibration = LOAD("books.json.gz")
    intact = LOAD("intact.json.gz")
    other = LOAD("fork.json.gz")
    assert set(runs) == {"5/1", "6/-1"}
    shared = None
    for name, data in runs.items():
        assert data["preparation"] == calibration[name]["preparation"]
        graph = {int(u): v for u, v in calibration[name]["chart"].items()}
        code = probes(data, graph, LOAD(HERE / "transient.json.gz")[name])
        if shared is None:
            shared = code
        assert code == shared
        originals = other[name] | {"P": intact[name]["captures"]["W"]}
        assert set(data["routes"]) == set(originals) == set("WPZ")
        for branch, pair in originals.items():
            results = []
            for arm in ("intact", "withdrawn"):
                drive = data["routes"][branch][arm]
                old = pair[arm]
                assert drive[0]["before"] == old["start"]
                # Both sets of follow-up questions start on exactly this cut.
                prior = {}
                for grant in old["serial"]:
                    for u, v, _, _, i, j in grant["tickets"]:
                        prior.setdefault((u, "paid"), i - 1)
                        prior.setdefault((v, "received"), j - 1)
                words = read_drive(drive, old["start"], prior, graph, False)
                observed = shared[0][prefix(words, 1, 13)]
                original = shared[1].get(prefix(words))
                assert original == {
                    ("W", "withdrawn"): None,
                    ("Z", "withdrawn"): (7, 1),
                }.get((branch, arm), observed)
                receipts = [t[-1] for job in drive for t in job["tickets"] if t[1] == N]
                assert receipts[6] == (8 if arm == "intact" else 7)
                # The previous protocol used four N grants on another copy.
                # Decode its actual exterior tickets, without access to ready doors.
                contacts = []
                for grant in old["serial"][:4]:
                    u, v = grant["tickets"][-1][:2]
                    leaf = next(c for c in "WPZ" if TEST["LOCAL"][c] == u)
                    order = graph[u][0]
                    contacts.append((leaf, (order.index(v) - order.index(N)) % 3))
                expected = S["decode"](tuple(contacts))
                assert observed == expected
                results.append(observed)
            increment = tuple(
                (a - b) % m for a, b, m in zip(*results, (18, 3), strict=True)
            )
            assert increment == (1, 1)
            print(name, branch, "two local clocks", results, "difference", increment)


if __name__ == "__main__":
    assert __debug__
    main()
