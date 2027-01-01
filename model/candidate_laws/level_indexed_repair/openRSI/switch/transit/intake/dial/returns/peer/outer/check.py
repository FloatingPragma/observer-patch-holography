"""Two timing ratios at 131 without pricing the contact with 170."""

from collections import Counter, defaultdict
import csv
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "check.py"))
N = P["CHAIN"]["NEXT"]
GROUP = {27, 44, 69, 96, 98, 131, 133, 168}


def books():
    opening = (N["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(opening).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    row = json.loads(decompress(opening))[N["S"]["C"]]
    cases = N["read"](
        "third", "d49c281f247fe609e9353ac591e87746316ea340e3ffd83d2d242e3c8da887bf"
    )
    for k in (12, 14):
        label = f"C/{k}-50"
        entry = cases["plain/" + label]
        roster = {int(u): p for u, p in row["roster"].items()}
        roster.update({int(u): p[:2] for u, p in entry["extra"].items()})
        words = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(t), roster)
            for u, t in entry["words"].items()
        }
        payload = json.dumps(words, sort_keys=True, separators=(",", ":")).encode()
        assert sha256(payload).hexdigest() == P["RAW"]["stress"][label][0]
        yield k, words, row


def minimum(arrows):
    # A component of the close graph can be translated as a whole.
    contacts = defaultdict(set)
    links = defaultdict(set)
    for a, b in arrows:
        links[a].add(b)
        links[b].add(a)
        contacts[a[0]].add(b[0])
        contacts[b[0]].add(a[0])
    assert links[131, 58] == {(96, 95)}
    assert links[96, 95] == {(131, 58), (131, 59)}
    assert links[131, 59] == {(96, 95), (168, 39)}

    def connected(group):
        seen = {(131, 58)}
        queue = list(seen)
        for x in queue:
            for y in links[x]:
                if y[0] in group and y not in seen:
                    queue.append(y)
                    seen.add(y)
        return (131, 57) in seen

    groups = {frozenset((131, 96, 168))}
    for size in [1, 4, 14, 45, 139]:
        assert len(groups) == size and not any(map(connected, groups))
        groups = {
            g | {u} for g in groups for u in set.union(*(contacts[v] for v in g)) - g
        }
    assert GROUP in groups and connected(GROUP)


def certificate(k, arrows, h, factor):
    with (HERE / "sums.csv").open() as f:
        rows = [tuple(map(int, row)) for row in list(csv.reader(f))[1:]]
    for col, expected, length, weight in [
        (
            5,
            {h: 4, 54: -4, 28: -1, 24: 1},
            45 if k == 12 else 30,
            90 if k == 12 else 82,
        ),
        (
            6,
            {58: 2, 57: -2, h: -2 * factor, 54: 2 * factor},
            46 if k == 12 else 57,
            124,
        ),
    ]:
        net, prices = Counter(), Counter()
        selected = {}
        for r in rows:
            buyer, u, i, v, j, _, _ = r
            w = r[col]
            if buyer != k or not w:
                continue
            edge = ((u, i), (v, j))
            assert edge in arrows and edge not in selected
            selected[edge] = w
            prices[u, v] += w
            net[u, i] -= w
            net[v, j] += w
        assert not any(prices.values())
        assert net == Counter({(131, i): z for i, z in expected.items()})
        assert {u for e in selected for u, _ in e} == (
            GROUP if col == 6 else GROUP - {133, 168}
        )
        assert len(selected) == length and sum(map(abs, selected.values())) == weight


def main():
    for k, words, row in books():
        h, stop, factor = (56, 92, 3) if k == 12 else (55, 91, 2)
        _, _, rc, edges = P["TEST"]["register"]((words, row))
        reverse = {e: t for t, e in rc.items()}
        arrows = {
            (reverse[a], reverse[b]) for a, b in edges if {a[0], b[0]} != {131, 170}
        }
        assert {
            ((96, i), (131, j)) for i, j in [(45, 24), (51, 28), (89, 54), (92, 57)]
        } <= arrows
        assert {
            ((131, i), (96, j)) for i, j in [(28, 53), (h, stop), (58, 95)]
        } <= arrows
        # Control with one unit per receipt at 96.
        bare = 53 - 51
        assert stop - 89 - bare == (1 if k == 12 else 0)
        assert 95 - 92 - bare != factor * (stop - 89 - bare)
        minimum(arrows)
        certificate(k, arrows, h, factor)
        # Strict feasibility on the whole resident graph, separately from the sums.
        tape = P["CHAIN"]["count"](words, row["sink"])[0]
        d = {a: tape[u][i][0] for a, (u, i) in rc.items()}
        assert all(d[b] == d[a] + 1 for a, b in arrows)
        previous = {}
        for a in sorted(d):
            u = a[0]
            assert u not in previous or previous[u] < d[a]
            previous[u] = d[a]
        r = d[96, 53] - d[96, 51]
        assert d[96, 51] - d[96, 45] == d[131, 28] - d[131, 24] == 4 * r
        assert d[96, stop] - d[96, 89] - r == d[131, h] - d[131, 54] == r
        assert d[96, 95] - d[96, 92] - r == d[131, 58] - d[131, 57] == factor * r
        print(f"C/{k}-50 verified. E/A = 1/4, T/E = {factor}. Minimum eight readers.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
