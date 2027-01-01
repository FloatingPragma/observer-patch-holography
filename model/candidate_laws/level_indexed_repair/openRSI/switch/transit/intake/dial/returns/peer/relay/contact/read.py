"""Matched books and native credit reports, using only the released records."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PATHS = run_path(str(HERE / "paths.py"))
COUNTS = run_path(str(HERE.parent / "pendulum" / "compare.py"))
P = PATHS["C"]["P"]
T = P["T"]
N = T["N"]
SET = run_path(str(HERE / "acquire.py"))
ARCHIVE = {
    8: ("records", "33e8d22dee77ccdfac1e9d1e36ce905c0ac54f1439fb2cbea78f09a7b31c9955"),
    9: ("nine", "235218d1b7021fe6b838f12c2be066fdc059c6a331fc1f1a6649998139392389"),
}


def trials(size):
    rows = T["F"]["archive"](HERE, *ARCHIVE[size])
    assert rows.keys() == {
        m + "/" + a + "/" + k
        for m in SET["MODES"]
        for a in "ABC"
        for k in SET["menu"](size)
    }
    raw = (N["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    for key, (entry, pairs) in rows.items():
        mode, arm, extras = key.split("/")
        assert pairs.keys() == {f"{u}-{v}" for u, v in SET["READERS"]}
        _, r = T["F"]["disclosed"](
            "plain/" + arm + "/" + extras, dict(entry, words={}), source
        )
        if mode == "turn":
            out, inc = r["roster"]["106"]
            r["roster"]["106"] = [out, inc[::-1]]
        roster = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(b), roster)
            for u, b in entry["words"].items()
        }
        yield (mode, arm, extras), w, r, pairs


def sample(w, r, p):
    marks = P["read"](w, r)
    a = tuple(p["106-131"]["131"][j - 24] for i, j in marks)
    b = tuple(p["170-77"]["170"][i - 17] for i, j in marks)
    m = p["170-131"]["170"][15]
    q = tuple(p["170-131"]["131"][i - 24] for i in (35, 37, 44))
    return marks, a, b, m, q


def totals(w, x, y):
    def read(cuts):
        return tuple(
            (w[77][: c[77] + 1].count((1, 106)), w[106][: c[106] + 1].count((1, 77)))
            for c in cuts
        )

    assert read(x) == read(y)
    return tuple(map(sum, read(x)))
