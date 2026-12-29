"""Infer local holdings and ternary inventories before and after each free continuation."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
signed, load = R["signed"], R["load"]


def check():
    names, rows, q, forms = R["P"]["study"]()
    assert all(not forms[v] for u in (478, 626) for v in rows[u])
    data = load(HERE / "books.json.gz")
    original = load(HERE.parents[1] / "books.json.gz")["202"]
    earlier = load(HERE.parent / "prices.json.gz")
    guide = load(R["F"]["REF"]["GUIDE"] / "level202.json.gz")
    center = 551
    assert not forms[center] and forms[478] == {
        u: -n % 3 for u, n in forms[626].items()
    }
    active = set(guide["sites"][:31]) | {
        guide["sites"][guide["sides"][i][0]] for i in (11, 19)
    }

    def read_quote(u, index):
        quote = data["quotes"][index]
        extra = len(quote) - 1
        assert extra <= 2 and quote[:-1] == [[8, []]] * extra
        status, book = quote[-1]
        assert status == 0 and len(book) == 2
        words = dict(book)
        side = words[u]
        assert 0 <= side < 3 and data["chart"][str(u)][0] == rows[u]
        v = rows[u][side]
        receipt = words[v]
        assert 3 <= receipt < 6 and data["chart"][str(v)][1][receipt - 3] == u
        return 2 - extra, side

    def walk(book, at, hold, hand):
        words = {u: bytes.fromhex(t) for u, t in book}
        step = Counter()
        path = [at]
        while at in words and step[at] < len(words[at]):
            door = words[at][step[at]]
            step[at] += 1
            assert door == hand[at] and hold[at] == 2
            v = rows[at][door]
            receipt = words[v][step[v]]
            step[v] += 1
            assert 3 <= receipt < 6 and data["chart"][str(v)][1][receipt - 3] == at
            hand[at] = (door + 1) % 3
            hold[at] -= 1
            hold[v] += 1
            path.append(v)
            at = v
        assert dict(step) == {u: len(t) for u, t in words.items()}
        return path

    count = 0
    results = {}
    for key, case in data["cases"].items():
        side, buyer = map(int, key.split("/"))
        science = original["cases"][f"1/{side}"]
        stale = earlier["records"][f"1/{side}"]
        roster = case["roster"]
        assert roster == sorted(
            {u for u, _ in science["books"]}
            | {
                u
                for sample in case["samples"]
                for k in ("first", "rest")
                for u, _ in sample[k]
            }
        )
        shot = []
        paths = []
        for index, sample in enumerate(case["samples"]):
            stages = []
            for frame in sample["prices"]:
                assert len(frame) == len(roster)
                stages.append(
                    {u: read_quote(u, j) for u, j in zip(roster, frame, strict=True)}
                )
            count += 3 * len(roster)
            initial = stages[0]
            for i, u in enumerate(stale["roster"]):
                old_index = (stale["cuts"][-1] if index else stale["blank"])[i]
                old = earlier["quotes"][old_index]
                assert initial[u] == (3 - len(old), dict(old[-1][1])[u])
            for u in set(roster) - set(stale["roster"]):
                # The unwritten stock is preparatory. Its first ready door
                # was identical on the two origin settings because it never paid.
                assert initial[u][0] == int(u in active)
            if index:
                assert all(
                    initial[u] == shot[0][0][u]
                    for u in set(roster) - set(stale["roster"])
                )
            hold = {u: n for u, (n, _) in initial.items()}
            hand = {u: s for u, (_, s) in initial.items()}
            hold[buyer] += 1
            assert sample["status"] == (0 if hold[buyer] == 2 else 8)
            first = walk(sample["first"], buyer, hold, hand)
            assert len(first) == (2 if sample["status"] == 0 else 1)
            assert stages[1] == {u: (hold[u], hand[u]) for u in roster}
            rest = walk(sample["rest"], first[-1], hold, hand)
            assert all(n <= 1 for n in hold.values())
            assert stages[2] == {u: (hold[u], hand[u]) for u in roster}
            paths.append(first + rest[1:])
            shot.append(stages)
        differences = []
        for blank, beam in zip(*shot, strict=True):
            stock = {}
            residues = {}
            for u in roster:
                n, s = blank[u]
                m, t = beam[u]
                if m != n:
                    stock[u] = m - n
                charge = signed(
                    (m - n) * q[u]
                    + sum(q[u] - q.get(v, 0) for v in rows[u][:t])
                    - sum(q[u] - q.get(v, 0) for v in rows[u][:s])
                )
                if charge:
                    residues[u] = charge
            assert sum(stock.values()) == 1 and sum(residues.values()) % 3 == 0
            differences.append((stock, residues))
        assert differences[0] == ({626: 1}, {478 if side == 1 else 551: -1, 626: 1})
        if buyer == 626:
            assert shot[0][0][626] == (0, 0) and shot[1][0][626] == (1, 0)
            for t in (1, 2):
                assert shot[0][t][626] == (1, 0) and shot[1][t][626] == (1, 1)
            assert paths == [[626], [626, 551, 628, 711, 796]]
            assert differences[1:] == [({u: 1}, differences[0][1]) for u in (551, 796)]
        elif buyer == 551:
            assert paths == [[551, 626], [551, 628, 711, 796]]
            assert differences[1:] == [({u: 1}, {}) for u in (628, 796)]
        else:
            assert paths == [[478, 551, 478, 415], [478, 415]]
            assert differences[1] == ({415: 1, 551: -1, 626: 1}, differences[0][1])
            assert differences[2] == ({626: 1}, {551: -1, 626: 1})
        results[key] = dict(paths=paths, closing=differences[-1])
    assert set(results) == {"1/478", "1/626", "2/551", "2/626"}
    return results, count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
