"""Verify predicted named work counts against original books and the larger survey."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUYERS = (65266, 65180, 64128)
PAIRS = ((0, 1), (1, 2), (0, 2))
RADII = (28, 32, 50, 96, 150, 220)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def issues(word):
    counts = Counter(n % 8 for n in bytes.fromhex(word))
    assert all(op < 6 for op in counts)
    return [counts[i] for i in range(3)]


def early(r, radius):
    """Every enrolled older arm, timestamp, offer, and outgoing door."""
    rev = {28: 0, 32: 1}[radius]
    rows = load(HERE.parent / f"books202-{rev}.json.gz")
    rows["4/0/4"] = load(HERE.parent / "complement.json.gz")[f"202/{rev}"]
    seen = 0
    for row in rows.values():
        assert tuple(row["centres"]) == BUYERS
        for cut in row["cuts"].values():
            for key, pay in r["runs"].items():
                col = cut["columns"][key.replace("None/", "none/")]
                for i, u in enumerate(r["roster"]):
                    raw = cut["pages"][str(u)] + col["books"][str(u)]
                    assert issues(raw) == pay["issues"][i]
                blank = cut["columns"]["none/0"]
                assert (
                    col["rim"] - blank["rim"]
                    == pay["artificial"] - r["runs"]["None/0"]["artificial"]
                )
                seen += 1
    return seen


def local(r):
    books = load(HERE / "local_books.json.gz")
    assert set(books) == set(r["runs"])
    words = 0
    for key, panel in books.items():
        assert sorted(map(int, panel)) == r["roster"]
        sent, received = {}, {}
        for i, u in enumerate(r["roster"]):
            payers, word = panel[str(u)]
            assert issues(word) == r["runs"][key]["issues"][i]
            words += len(word) // 2
            for n in bytes.fromhex(word):
                label, op = divmod(n, 8)
                if op < 3:
                    v = r["chart"][str(u)][op]
                    sent.setdefault((u, v), []).append(label)
                else:
                    payer = payers[op - 3]
                    assert payer is not None
                    received.setdefault((payer, u), []).append(label)
        for u in BUYERS:
            for v in r["chart"][str(u)]:
                for edge in ((u, v), (v, u)):
                    assert sent.get(edge, []) == received.get(edge, [])
    return words


def survey(r):
    columns = r["runs"]
    blank = columns["None/0"]
    indices = [r["roster"].index(u) for u in BUYERS]
    triples = {}
    for n in (96, 192):
        C = []
        for u in BUYERS:
            pay = columns[f"{u}/{n}"]
            assert (
                pay["artificial"] + pay["natural"]
                == blank["artificial"] + blank["natural"] + n
            )
            assert pay["lastFiredShell"] <= r["radius"]
            C.append([sum(pay["issues"][i]) - sum(blank["issues"][i]) for i in indices])
        triples[n] = [C[i][i] + C[j][j] - C[i][j] - C[j][i] for i, j in PAIRS]
    return triples


def audit():
    data = {r: load(HERE / f"r{r}.json.gz") for r in RADII}
    old = sum(early(data[r], r) for r in (28, 32))
    assert old == 112
    assert data[150]["runs"] == data[220]["runs"]
    for r in (150, 220):
        runs = data[r]["runs"]
        assert max(x["lastFiredShell"] for x in runs.values()) == 105
        assert all(x["artificial"] == 0 for x in runs.values())
    last = local(data[150])
    nums = {r: survey(row) for r, row in data.items()}
    assert nums[150] == nums[96] == {96: [379, 378, 480], 192: [755, 747, 962]}
    assert {x["artificial"] for x in data[96]["runs"].values()} == {1, 3}
    assert nums[28][192][0] == nums[28][192][1]
    assert nums[50][192] != nums[150][192]
    return nums, old, last


if __name__ == "__main__":
    assert __debug__
    nums, comparisons, tickets = audit()
    for radius, n in nums.items():
        print(radius, n)
    print(
        f"{comparisons} earlier complete price columns; {tickets} local journal entries."
    )
    print("Whole-screen held-dose side ratio:", Fraction(*nums[150][192][:2]))
