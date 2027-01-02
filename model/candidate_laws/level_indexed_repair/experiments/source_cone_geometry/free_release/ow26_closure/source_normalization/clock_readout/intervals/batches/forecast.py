"""Forecast both directions of the reports for fresh native runs."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE / "books.py"))
PLANS = {
    "short": (11, 24, 31, 33),
    "long": (10, 12, 25, 33),
    "race": (1, 3, 7, 10, 14, 20, 26, 28, 33),
    "empty": (1, 2, 3, 31, 32, 33),
    "occupied": (*range(1, 12), *range(13, 19), 31, 32, 33),
}


def forecast(panel):
    out = {}
    for key in panel.runs:
        out[key] = {}
        for name, stops in PLANS.items():
            words = [panel.word(key, i, j) for i, j in BOOK["interval"](stops)]
            out[key][name] = dict(tape=b"".join(words).hex(), marks=panel.predict(key, stops))
    return out


def digest(predicted):
    raw = BOOK["PEER"]["encode"](predicted)
    return sha256(raw).hexdigest()


def contrast(runs):
    # The same sequence from C with different independently purchased bills.
    blank, direct = runs["blank"]["empty"], runs["0"]["occupied"]
    assert blank["marks"][0] == direct["marks"][0]
    for example, issues in ((blank, 23), (direct, 18)):
        tags = bytes.fromhex(example["tape"])
        assert [j for j, d in enumerate(tags) if d >= 3][6] - 6 == issues
    for name, length, size in (("short", 31, 5), ("long", 32, 10)):
        words = [r[name]["tape"] for r in runs.values() if len(r[name]["marks"][0]) == length]
        assert len(words) == size and len(set(words)) == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    results = forecast(BOOK["Panel"]())
    contrast(results)
    print(digest(results))
