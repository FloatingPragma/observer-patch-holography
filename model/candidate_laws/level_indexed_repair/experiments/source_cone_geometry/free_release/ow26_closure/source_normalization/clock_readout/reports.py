"""Which question about the source does W's first receipt settle?"""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
W, ABC, load = R["W"], R["ABC"], R["load"]


def project(words, reader, peer):
    # All working issues have one matched payment.
    notes = defaultdict(list)
    for row, panel in words:
        for u, z in row.items():
            for x in bytes.fromhex(z):
                j = x % 8
                notes[int(u)].append(
                    (j >= 3, panel[u]["incoming" if j >= 3 else "doors"][j % 3])
                )
    qa = defaultdict(deque)
    at = Counter()
    mark = Counter()
    result = []
    while True:
        before = sum(at.values())
        for u, book in notes.items():
            while at[u] < len(book):
                inc, v = book[at[u]]
                if not inc:
                    qa[u, v].append(mark[u])
                else:
                    if not qa[v, u]:
                        break
                    mark[u] = max(mark[u], qa[v, u].popleft()) + (u == peer)
                    if u == reader:
                        result.append(mark[u])
                at[u] += 1
        if before == sum(at.values()):
            break
    assert not any(qa.values()) and all(at[u] == len(book) for u, book in notes.items())
    return result


def verify():
    panel = load(HERE.parent / "books.json.gz")
    data = load(HERE / "sealed.json.gz")
    reports = load(HERE / "reports.json.gz")
    first = {}
    total = 0
    for label, sample in data["cases"].items():
        original = panel["cases"][label]
        records = [(original[t], panel["roster"]) for t in ("formation", "pulse")]
        records.extend((s["books"], data["roster"]) for s in sample["shots"])
        for peer in ABC:
            for (reader, sender), actual in zip(
                ((W, peer), (peer, W)), reports[str(peer)][label], strict=True
            ):
                assert project(records, reader, sender) == actual
                total += len(actual)
        n = sum(2 - len(bid) for _, bid in original["source"])
        if n == 3:
            first[label] = reports["7"][label][0][0]
    assert total == 713
    a, b, c, d = "012", "donor 1 plus 0,2", "donor 2 plus 2", "paid"
    assert first == {a: 4, b: 1, c: 2, d: 5}
    assert reports["7"][a][0] == [4] * 10 and reports["7"][d][0] == [5] * 10
    assert reports["7"][b][0][:3] == [1, 1, 4] and reports["7"][c][0][:3] == [2, 2, 5]
    assert panel["cases"][a]["pulse"] == panel["cases"][d]["pulse"]
    assert data["cases"][a] == data["cases"][d]

    def offers(k):
        return {
            int(u): R["BASE"]["ledger"](right[-1], panel["roster"])[int(u)][0]
            for u, (_, right) in panel["cases"][k]["offers"].items()
        }

    x, y = offers(a), offers(b)
    assert x.keys() == y.keys() and {u for u in x if x[u] != y[u]} == {2}
    assert (x[2], y[2]) == (25, 7)
    left, right = (panel["cases"][k]["pulse"] for k in (a, b))
    assert left.keys() == right.keys() and {u for u in left if left[u] != right[u]} == {
        "2",
        str(ABC[2]),
    }
    for u in left:
        assert Counter(t % 8 >= 3 for t in bytes.fromhex(left[u])) == Counter(
            t % 8 >= 3 for t in bytes.fromhex(right[u])
        )

    def visitor(k):
        return [
            bytes.fromhex(s["books"].get(str(W), "")) for s in data["cases"][k]["shots"]
        ]

    left, right = visitor(a), visitor(b)
    assert left[:8] == right[:8]

    def payers(word):
        return [
            str(data["roster"][str(W)]["incoming"][t % 8 - 3])[-6:]
            for t in word
            if t % 8 >= 3
        ]

    assert payers(left[8]) == ["788049", "788151", "788105"]
    assert payers(right[8]) == ["788151", "788049", "788105"]
    assert [len(payers(t)) for t in left[:14]] == [len(payers(t)) for t in right[:14]]
    assert (len(payers(left[14])), len(payers(right[14]))) == (3, 1)

    # Directed payment containment and a counterexample with memory.
    paths = {g: p for filled, g, _, _, p in R["build"]().values() if len(filled) == 3}

    def cut(g, i):
        path = paths[g][i - 1]
        stop = [j for j, (_, u) in enumerate(path, 1) if u == W][2 if i == 9 else 1]
        return path[:stop]

    short, long = cut(0, 9), cut(1, 9)
    assert (len(short), len(long)) == (8, 42) and Counter(short) <= Counter(long)
    back, quick = cut(0, 12), cut(1, 12)
    assert (len(back), len(quick)) == (6, 4) and Counter(quick) <= Counter(back)

    def reversal(p):
        return sum(
            x == W == z and str(y).endswith("788049")
            for (x, y), (_, z) in zip(p, p[1:])
        )

    assert (reversal(short), reversal(long)) == (1, 0)
    assert len(short) + 35 * reversal(short) > len(long) + 35 * reversal(long)
    print(
        total,
        "paired reports match. W first saw",
        first,
        "on the four complete sources.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
