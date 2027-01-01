"""Check W's count and causal bounds against N and both native controls."""
from bisect import bisect_right
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "memory.py"))
D = run_path(str(HERE / "read.py"))
R = run_path(str(M["NBOOK"] / "replay.py"))
N, W = "33358336", "32670721"
MOUNTS = ("5/1", "6/-1")
LOOPS = {"A": "PZ WZ PN NP NN".split(), "B": "PN WN ZN PZ ZP".split()}
BOUNDS = {"ABA": [(78, 81), (221, 222), (352, 355)],
          "BAB": [(84, 85), (215, 218), (358, 359)]}


def compare(row, control=None):
    w = bytes.fromhex(row["words"][W])
    answers = D["last_issues"](w)
    n = bytes.fromhex(row["words"][N])
    assert row["offsets"][N] == [2, 1] and row["offsets"][W] == [3, 1]
    cuts = [i for i, x in enumerate(n, 1) if x >= 3]
    assert len(cuts) == 1 + 14 * len(answers)

    def positions(word, op):
        return [i for i, x in enumerate(word, 1) if x == op]

    wi, wr = positions(w, 0), positions(w, 5)
    ni, nr = positions(n, 2), positions(n, 3)
    assert len(wi) == len(nr) and len(ni) == len(wr)
    left = [wi[bisect_right(nr, c)-1] for c in cuts[14::14]]
    assert all(k in s for k, s in zip(left, answers, strict=True))
    if control is None:
        assert all(len(s) == 1 for s in answers)
        return len(answers)
    assert len(answers) == 15 and len(w) == 414
    assert [i for i, s in enumerate(answers, 1) if len(s) > 1] == [3, 8, 13]
    # A receipt that W has already paid bounds from below. An issue
    # N has yet to send provides a later W event bounding from above.
    bounds = [(left[j-1], wr[bisect_right(ni, cuts[14*j])]) for j in (3, 8, 13)]
    assert bounds == BOUNDS[control]
    for (lo, hi), sample, after in zip(bounds, (81, 218, 355), (True, False, True)):
        if after == (control == "ABA"):
            assert sample >= hi
        else:
            assert sample <= lo
    return w


def controls():
    data = M["read"](HERE / "aliases.json.gz",
                     "ad797a651337f893be0ca6238ed03df0234c0a6e9b574186c7529ece1c242ed7")
    labs = R["LAB"]["read"]("books.json.gz")
    transition = D["D"]["transition"]
    _, later, _ = R["TEST"]["local_reader"]()
    code = R["table"]()
    for mount in MOUNTS:
        books = []
        for tag in BOUNDS:
            row = data[tag][mount]
            w = compare(row, tag)
            books.append(w)
            pairs = [p for label in tag for p in LOOPS[label]]
            reports = R["decode"](bytes.fromhex(row["words"][N]), code)
            trace = R["audit"](labs[mount], row, pairs, reports, later)
            assert len(row["tickets"]) == 1218
            assert all(trace[j][3] == R["BEGIN"] for j in (4, 9, 14))
            lengths = [len(transition(s, d+e)[1][1]) for s, d, e, *_ in trace]
            assert [sum(lengths[j:j+5]) for j in (0, 5, 10)] == [137, 137, 137]
            assert w[3:140] == w[140:277] == w[277:]
        assert books[0] == books[1]


def check():
    assert D["CUTS"] == R["CUTS"] and D["START"] == R["BEGIN"]
    total = 0
    for name, size, digest in M["SOURCES"]:
        data = M["read"](M["NBOOK"] / (name + ".json.gz"), digest)
        for mount in MOUNTS:
            assert compare(data[mount]) == size
            total += size
    rotated = M["read"](M["NBOOK"] / "rotation.json.gz",
                       "13700657fad8de85bb30dd58e2d670df08b5be4bffbde4b746c906c5b2ec40eb")
    for arm in ("original", "forward", "reverse"):
        for mount in MOUNTS:
            assert compare(rotated[arm][mount]) == 532
            total += 532
    controls()
    print(total, "archived W issues at N cuts. ABA and BAB disagree at 3, 8 and 13.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
