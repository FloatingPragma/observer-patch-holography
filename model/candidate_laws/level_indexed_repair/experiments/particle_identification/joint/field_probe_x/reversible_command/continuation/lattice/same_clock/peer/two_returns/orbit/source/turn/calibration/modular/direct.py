"""Read each direct sender's clock from a stamp at the recipient."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "read.py"))
B = H["B"]
DIGEST = "dd240378796ef9d95d1dffbb82b2a3038c91b4ced0f2ce534b65ee0791c40884"
KEYS = ("A30-24", "A30-25", "U30-24")


def receive(word, incoming, labels):
    """Return local and reported credits and the end of each receipt prefix."""
    result = []
    c = 0
    for i, op in enumerate(word, 1):
        if op >= 3:
            c += 1
            if op == incoming:
                result.append((c, labels[c - 1], i))
    assert c == len(labels)
    return result


def send(word, outgoing):
    c = 0
    for op in word:
        if op >= 3:
            c += 1
        elif op == outgoing:
            yield c


def audit():
    archive = H["O"]["archive"]
    revised = archive(HERE / "direct.json.gz", DIGEST)
    original = archive(B["HERE"] / "books.json.gz", B["DIGESTS"]["books"])
    stats = Counter()
    result = {}
    for lab, old in zip(revised, original, strict=True):
        p, h, *_ = sites = lab["sites"]
        assert sites == old["sites"]
        chart = {int(u): v for u, v in lab["chart"].items()}
        prefixes = set()
        assert set(lab["runs"]) == set(KEYS)
        for key in KEYS:
            run = lab["runs"][key]
            before = old["runs"][key]
            hw = bytes.fromhex(run["words"][str(h)])
            door = 3 + chart[h][1].index(p)
            reports = receive(hw, door, run["marks"][1])
            a, b = reports[40], reports[80]
            result[p, key] = (b[0] - a[0], b[1] - a[1])
            start = 86 - int(p == 1728332) + int(key == "U30-24")
            assert (a[0], b[0], a[1]) == (82, 160, start)
            # Compare H's earlier registration through the same receipt.
            assert run["words"] == before["words"] and run["loss"] == before["loss"]
            assert all(lab["chart"][u] == old["chart"][u] for u in run["words"])
            prefixes.add((hw[: b[2]], tuple(before["marks"][1][: b[0]])))
            # Physical settlement is shared with the separately verified old run.
            stats["payments"] += B["V"]["replay"](old, chart, key)[0]
            pw = bytes.fromhex(run["words"][str(p)])
            replies = receive(pw, 3 + chart[p][1].index(h), run["marks"][0])
            for name, word, code, rows in (
                ("to H", pw, chart[p][0].index(h), reports),
                ("to P", hw, chart[h][0].index(p), replies),
            ):
                sent = list(send(word, code))
                assert sent == [stamp for _, stamp, _ in rows]
                stats[name] += len(sent)
            totals, dates, _ = H["R"]["contacts"](sites, chart, run["words"], 104)
            i, j = (dates.index(q) for q in (41, 81))
            assert j - i == 32
            assert (sum(totals[:i]), sum(totals[:j])) == (a[1], b[1])
            if sum(totals[i + 1 : j + 1]) != b[1] - a[1]:
                assert (p, key, sum(totals[i + 1 : j + 1])) == (662994, "A30-25", 74)
                stats["wrong close"] += 1
        assert len(prefixes) == 1
        assert [result[p, key] for key in KEYS] == [(78, 74), (78, 75), (78, 78)]
    return stats, result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
