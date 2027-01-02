"""Compare the complete local records of three nested groups at clearance."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
load = R["load"]


def received(words):
    return bytes((w & 7) - 3 for w in bytes.fromhex(words) if (w & 7) >= 3)


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geo["sites"].items()}
    sink = geo["sink"]
    cuts = list(run_path(str(R["CUT"] / "shared/measure.py"))["rims"](sites, sink))
    archive = load(R["FRESH"] / "books.json.gz")
    assert set(map(int, archive)) == set(range(1510, 1526))
    books = []
    for opening in archive.values():
        assert set(opening["arms"]) == set(R["KEYS"])
        for key in R["KEYS"]:
            words = opening["arms"][key]["source"]
            R["prior"]["audit_source"](key, words, sites, sink)
            books.append({int(h): received(data) for h, data in words.items()})
    assert len(books) == 256
    previous = set()
    for depth, size, n in ((5, 55, 254), (6, 80, 256), (7, 110, 256), (8, 145, 256)):
        inner, _ = cuts[depth]
        assert previous < inner and len(inner) == size
        assert ({0, 3, 9, 4, 6} <= inner) == (depth >= 6)
        previous = inner
        words = [tuple(b.get(h, b"") for h in sorted(inner)) for b in books]
        assert len(set(words)) == n
        print(depth, size, len(set(words)), flush=True)
        if depth == 6:
            # Counting without order would lose five distinctions.
            assert len({tuple(map(len, row)) for row in words}) == 251


if __name__ == "__main__":
    check()
