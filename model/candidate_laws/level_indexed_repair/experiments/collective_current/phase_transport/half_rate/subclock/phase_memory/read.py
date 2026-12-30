"""Audit the independent pilot books, the lost phase bit and the native returns."""

from pathlib import Path
from collections import Counter
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
OLD_READ = OLD["OLD"]["READ"]
ARMS = ("blank", "first", "opposite", "both")


def clocks(label, rows):
    level, descending, _ = map(int, label.split("/"))
    disc, _, offset = OLD["OLD"]["LAB"]["LAB"]["chart"](level, 0)
    orbit, roster = OLD["OLD"]["LAB"]["layout"](level, 0)
    h = roster[orbit[0]][0]

    def book(site, arm):
        raw = bytes.fromhex(rows[arm]["books"][str(disc.sparse(site))])
        sides = bytes(w % 8 for w in raw).hex()
        return raw, list(OLD_READ["decode"](site, offset[site], descending, sides))

    near = OLD_READ["near"]
    same = []
    for side in (0, 2):
        u = near(h)[(side - offset[h]) % 3]
        raw = [book(u, arm)[0] for arm in ARMS]
        m = next(
            (i for i, words in enumerate(zip(*raw)) if len(set(words)) > 1),
            min(map(len, raw)),
        )
        outgoing = (near(u).index(h) + offset[u]) % 3
        same.append(book(u, "blank")[1][:m].count(outgoing))
    groups = {arm: list(OLD_READ["groups"](book(h, arm)[1])) for arm in ARMS}
    counts = Counter()
    signs = []
    for j, batch in enumerate(zip(*(groups[arm] for arm in ARMS))):
        c = str(2 * (j % 2))
        if any(g.count(c) != 1 or str(2 - int(c)) in g for g in batch):
            break
        counts[c] += 1
        if counts[c] > same[int(c) // 2]:
            break
        signs.append(tuple(int("1" in g) for g in batch))
    mismatch = next(j for j, v in enumerate(signs) if v[1] == v[2])
    assert mismatch == (31 if level == 202 else 17)
    assert signs[mismatch][1:3] == (0, 0)
    assert signs[0][1:3] == (0, 1)
    assert all(v[1] != v[2] for v in signs[:mismatch])
    return same, mismatch + 1


def main():
    book = OLD["load"](HERE.parent / "books.json.gz")
    archive = OLD["load"](HERE / "returns.json.gz")
    assert set(archive) == {
        f"{level}/{d}/{w}" for level in (5, 202) for d in (0, 1) for w in (0, 1)
    }
    for label, row in archive.items():
        level, d, w = map(int, label.split("/"))
        same, first_tie = clocks(label, book[f"{level}/0/{d}/{w}"])
        assert same == ([73, 73] if level == 5 else ([141, 141] if w else [57, 60]))
        enrolled = book[f"{level}/0/{d}/{w}"]
        index = 2034 if level == 5 else 65180
        first, opposite = (row["cases"][k] for k in ("first", "opposite"))
        for arm, case in row["cases"].items():
            # Original archive starts after the optional early payments. At
            # the receiver the first-phase preparation contributes one earlier receipt.
            delayed = enrolled[arm]["books"][str(index)]
            earlier = bytes.fromhex(case["earlier"])
            prior = [p for p in enrolled[arm]["early"] if str(index) in p[:2]]
            assert delayed.startswith(earlier[len(prior) :].hex())
            c = case["ticket"]
            assert (c[2], c[3]) == (index, 30 if level == 5 else 51)
        assert first["ticket"] == opposite["ticket"]
        assert first["earlier"] != opposite["earlier"] and row["oldBooksDifferent"] > 0
        assert first["directionDigest"] == opposite["directionDigest"]
        assert (
            first["futurePayments"] == opposite["futurePayments"]
            and first["futureObservers"] == opposite["futureObservers"]
        )
        assert {k for k, v in row["fields"].items() if v} == (
            {"mask"} if level == 5 else set()
        )
        control = row["positiveControl"]
        assert control[1] > max(control[-2:])
        if level == 5:
            assert (
                first["fullDigest"] != opposite["fullDigest"]
                and row["laterBooksDifferent"] > 0
            )
            assert control[2] == control[3] and control[4] != control[5]
            assert first["futurePayments"] == 172429 and row["fields"]["mask"] == 9
        else:
            assert (
                first["fullDigest"] == opposite["fullDigest"]
                and row["laterBooksDifferent"] == 0
            )
            assert first["futurePayments"] == (258485 if w else 178056)
            assert control[2] != control[3]
            if w:
                lat = row["late"]
                assert len({tuple(t) for t in lat["tickets"].values()}) == 1
                assert all(t[3] == 256 for t in lat["tickets"].values())
                assert lat["payments"] == 112447
                assert len({d[1][0] for d in lat["summary"].values()}) == 1
    print(
        "Eight mountings: opposite bits collapse at paired pilot mark 18/32; positive source and payload controls checked."
    )


if __name__ == "__main__":
    assert __debug__
    main()
