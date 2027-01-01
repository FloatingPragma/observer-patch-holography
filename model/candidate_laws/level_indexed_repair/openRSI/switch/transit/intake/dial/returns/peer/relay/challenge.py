"""Check the six- and seven-buyer purchases on signed records and mutual marks."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pulses.py"))
T = P["T"]
N = T["N"]


def trials(size=6):
    source_files = {
        6: ("six", "fd50c29f6d6da9936dfbf44ac75b8979b8c321ed6456591155aca0d09b43c65b"),
        7: (
            "seven",
            "9712f8f508e4ec1be6ad43446a4de0d9b321f27ef445c90df3cd71082ddd1757",
        ),
    }
    rows = T["F"]["archive"](HERE, *source_files[size])
    orders = run_path(str(HERE / "six.py"))["menu"](size)
    assert rows.keys() == {a + "/" + k for k in orders for a in "ABC"}
    raw = (N["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    for key, entry in rows.items():
        pair = entry.pop("front")
        _, r = T["F"]["disclosed"]("plain/" + key, dict(entry, words={}), source)
        roster = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(t), roster)
            for u, t in entry["words"].items()
        }
        yield key, w, r, pair


def compare(size):
    seen = defaultdict(set)
    classes = Counter()
    example = {}
    for key, w, r, pair in trials(size):
        marks = P["read"](w, r)
        # Check that the positive delay assignment exists independently
        # of the elimination establishing the prediction for every assignment.
        tape = T["CHAIN"]["count"](w, r["sink"])[0]
        T["CHAIN"]["closes"](w, r, tape)
        later = 12 if 27 not in map(int, key[2:].split("-")) else 13
        P["prove"](w, r, marks, later)
        assert r["start"]["131"][0] == 23 and r["start"]["170"][0] == 16
        assert marks[2][0] > 32 and marks[2][1] > 44
        # Original credit marks read directly on the native pair.
        m = pair["170"][32 - 17]
        q = tuple(pair["131"][i - 24] for i in (35, 37, 44))
        assert (m == 39) == (later == 12) == (q == (22, 25, 32))
        _, cut, end = P["marked"](w, r, 131, 170)[5]
        assert end
        word = tuple(w[131][: cut + 1])
        seen[word].add(later)
        classes[later] += 1
        example[key] = word, q, m, later
    assert classes == {12: 6, 13: 18}
    if size == 7:
        print(size, classes, "through A6", len(seen), "distinct signed prefixes")
        return
    assert len(seen) == 5 and sum(len(s) > 1 for s in seen.values()) == 1
    first, second = (example[k] for k in ("A/0-12-27-29-44-71", "B/0-12-29-44-50-71"))
    assert first[0] == second[0]
    assert first[1:] == ((22, 25, 31), 42, 13)
    assert second[1:] == ((22, 25, 32), 39, 12)
    print(classes, "through A6", len(seen), "distinct signed prefixes, one ambiguous")


def registrations():
    """Check both decisions on the pre-existing native pair measurements."""
    radar = run_path(str(HERE.parents[2] / "radar" / "rebuild.py"))
    for size in (2, 3, 4):
        rows = radar["MEET"] if size == 2 else radar["archive"](f"pilot{size}")
        assert len(rows) == {2: 198, 3: 660, 4: 1485}[size]
        short = 0
        for key, data in rows.items():
            if size == 2:
                digest, a, b = data
                assert digest == T["PEER"]["RAW"]["stress"][key][0]
                x, y = a[16:], b[23:]
            else:
                x, y = data["170"], data["131"]
            expected = {44, 50, 71} <= set(map(int, key[2:].split("-")))
            assert (
                (x[32 - 17] == 39)
                == expected
                == (tuple(y[i - 24] for i in (35, 37, 44)) == (22, 25, 32))
            )
            short += expected
        assert short == {2: 0, 3: 3, 4: 27}[size]
        print(size, len(rows), "registered pairs,", short, "short")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    registrations()
    compare(7)
    compare(6)
