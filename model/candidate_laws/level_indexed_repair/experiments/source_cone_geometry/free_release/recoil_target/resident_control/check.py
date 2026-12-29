"""Read the first-return bits and independently measured costs from the complete matched cohort."""

from hashlib import sha256
import gzip
import json
from pathlib import Path

here = Path(__file__).resolve().parent
bench = here.parent
if not __debug__:
    raise SystemExit("Enable assertions.")
old = json.loads(gzip.decompress((bench / "books.json.gz").read_bytes()))
raw = json.loads(gzip.decompress((here / "books.json.gz").read_bytes()))
assert raw["plan"] == sha256((here / "PLAN.md").read_bytes()).hexdigest()
rows = raw["rows"]
assert set(rows) == {
    f"{width}/{sense}/{code}/{first}/{method}"
    for width in ("3", "4")
    for sense in (-1, 1)
    for code in (1, 2)
    for first in old[width]["sites"][1:3]
    for method in ("capture", "direct", "park")
}
for key, (prior, end) in rows.items():
    width, sense, at_a, struck, method = key.split("/")
    d = old[width]
    j, a, b, c, _, _, _ = d["sites"]
    n = 32676893
    struck = int(struck)
    other = b if struck == a else a
    code = int(at_a) if struck == a else 3 - int(at_a)
    assert code in (1, 2)
    # Both truth values of every occupancy comparison end in a priced positive issue.
    for state, expected in (
        (prior, [2 if method == "park" else 1, 1, 2, 1 if method == "park" else 2]),
        (end, [1, 1, 2 if method == "park" else 1, 1 if method == "park" else 2]),
    ):
        for u, cost in zip((struck, other, c, n), expected, strict=True):
            c0, s, r = state["prices"][str(u)]
            assert c0 == cost and (s & 7) < 3 and 3 <= r & 7 < 6 and s >> 3 == r >> 3
    expected = (
        [j, struck]
        if method == "park"
        else ([j, a, j, b, j, c] if struck == a else [j, b, j, c])
    )
    words = {}
    for u in (a, b, j, c):
        before, after = [bytes.fromhex(x["books"][str(u)]) for x in (prior, end)]
        assert after.startswith(before)
        words[u] = iter(after[len(before) :])
    returned = None
    for index, (u, v) in enumerate(zip(expected, expected[1:])):
        s, r = next(words[u]), next(words[v])
        assert 0 <= s & 7 < 3 and d["rosters"][str(u)][0][s & 7] == v
        assert (
            3 <= r & 7 < 6
            and d["rosters"][str(v)][1][(r & 7) - 3] == u
            and s >> 3 == r >> 3
        )
        if v == j and returned is None:
            returned = r >> 3
        if index == 0:
            assert (u, v, r >> 3) == (j, struck, 4)
    assert all(next(w, None) is None for w in words.values())
    assert returned == {"park": None, "direct": 12, "capture": 12 + code}[method]
    source = [struck, 1] if method == "capture" else None
    assert prior["reports"][str(struck)]["credit"] == int(method == "capture")
    assert end["reports"][str(struck)]["credit"] == 1 + int(method == "capture")
    assert prior["reports"][str(struck)]["copies"][code - 1] == source
    assert end["reports"][str(c)]["copies"][code - 1] == source
    # The late page for an admitted target records its own first source receipt.
    # This tests the origin code independently of a matching endpoint's raw work count.
    assert end["reports"][str(struck)]["copies"][code - 1] == source
    if method == "direct":
        park, _ = rows[f"{width}/{sense}/{at_a}/{struck}/park"]
        for field in ("books", "reports", "fullBookSHA256"):
            assert prior[field] == park[field]
print("48 controls: terminal C costs 1 for real and direct deposits, 2 if parked.")
print(
    "J's first return carries 13/14 when sourced, 12 when replaced, and is absent when parked."
)
print("Struck target costs 1 after every launch; the untouched target always costs 1.")
