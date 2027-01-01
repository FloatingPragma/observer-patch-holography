"""Carry the four local slot rules to the U57 interventions without refitting."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "read.py"))
H = run_path(str(HERE.parent / "issue_pair/three.py"))
R, A = C["R"], H["A"]


def gap(row, roster, early, x, y):
    words = row["words"]
    dates = dict(H["B"]["door_dates"](bytes.fromhex(words["29"])))
    clock = {k: 3*t for k, t in H["F"]["phase"](words, early, 0)}
    w = bytes.fromhex(words["29"])
    p = 6*58+early
    into = {i: d for i, _, d in A["contacts"](words, roster, 16)}
    out = {i: d for i, _, d in A["contacts"](words, roster, 29)}
    u, idx = into[p+2]
    assert u == 29 and w[idx] == 4
    pos = idx+1+y
    assert w[idx-x:pos] == bytes([3]*x+[4]+[5]*y)
    assert w[idx-x-1] < 3 and out[pos] == (16, p+4)
    i, j = (row["initial"][s] for s in ("16", "29"))
    a, b = (row["journal"][s] for s in ("16", "29"))
    assert a[i+3]["contact"] == b[j+1+x]["contact"]
    assert a[i+5]["contact"] == b[j+2+x+y]["contact"]
    assert 99+sum(k >= 3 for k in w[:idx+1]) == b[j+1+x]["clock"]["credit"]
    assert dates[u, idx] == (12*57+4)*3072+2
    assert clock[out[pos]] - 2*3072 - dates[u, idx] == 5*3072-2


def check():
    old = R["load"](HERE.parents[1] / "books.json.gz", R["T"]["DIGEST"])
    batch = R["load"](HERE / "earlier.json.gz", C["EARLY"])
    left, right = batch.values()
    assert left == right
    roster, other = (m["roster"] for m in old.values())
    assert roster == other and roster["29"][1] == [14, 16, 48]
    rows = []
    for key, row in left.items():
        e, x, y = map(int, key.split("/"))
        gap(row, roster, e, x, y)
        rows.append((roster, e, row))
    result = H["compare_rows"](rows)
    assert result == (576, 304232, 16)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
