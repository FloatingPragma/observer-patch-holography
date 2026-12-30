"""Native response to seven pulse buyers before and after a weighed formation."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "instrument.py"))
N = run_path(str(LAB["SOURCE"] / "acquire.py"))


def fresh(old, new, readers):
    return {
        str(h): new.words(h)[int(old.debit[h] + old.credit[h]) :].tobytes().hex()
        for h in readers
        if old.debit[h] != new.debit[h] or old.credit[h] != new.credit[h]
    }


def release(bank, h, n):
    child = N["reserve"](bank, {h: n})
    N["advance_reserved"](child, {h: n})
    assert child.settled
    return child


def bid(bank, home):
    sale = release(bank, home, 1)
    page = fresh(bank, sale, [home]).get(str(home), "")
    assert not page or bytes.fromhex(page)[0] % 8 < 3
    return page


def directions(bank, chart):
    rows = []
    for lane in range(2):
        grants = {h: 4 for h in chart if h % 2 == lane}
        copy = N["reserve"](bank, grants)
        N["advance_reserved"](copy, grants, limit=0)
        while all(copy.debit[h] == bank.debit[h] for h in grants):
            copy.advance(limit=1)
        rows.append(fresh(bank, copy, chart))
    return rows


def specimens(level):
    row, chart, sites = LAB["panel"](level)
    donor, other, target, *_ = sites
    base = N["Settlement"](N["prepare"](level)).advance()
    assert row["opening"] == {
        str(h): [int(base.debit[h]), int(base.credit[h])] for h in chart
    }
    blank = N["reserve"](base, [donor])
    blank.stock[target] -= 1
    blank.stock[base.a.sink] += 1
    amounts = LAB["load"](HERE.parent / "amounts.json.gz")[str(level)]
    preparations = {
        "blank": (None, 0, blank),
        "direct": (target, 1, release(blank, target, 1)),
    }
    for trial in amounts["trials"]:
        h, n = trial["caller"], trial["count"]
        if n:
            child = release(blank, h, n)
            assert fresh(blank, child, chart) == trial["clearance"]
            preparations[f"{h}/{n}"] = h, n, child
    return chart, sites, blank, preparations


def acquire(level, doses):
    chart, sites, blank, preparations = specimens(level)
    donor, other, target, *_ = sites
    opening = {
        key: dict(
            caller=h,
            units=n,
            bid=bid(bank, target),
            survey=directions(bank, chart),
            prior=fresh(blank, bank, sites),
            clocks={v: int(bank.credit[v]) for v in sites},
        )
        for key, (h, n, bank) in preparations.items()
    }
    shots = {}
    for dose in doses:
        for buyer in sites:
            zero = release(blank, buyer, dose)
            cases = {}
            for key, (h, n, bank) in preparations.items():
                science = zero if key == "blank" else release(bank, buyer, dose)
                swap = zero if key == "blank" else release(zero, h, n)
                assert (science.sent == swap.sent).all() and (
                    science.stock == swap.stock
                ).all()
                cases[key] = dict(
                    pages=fresh(bank, science, sites),
                    swapped=fresh(zero, swap, sites),
                    bid=bid(science, target),
                )
                if dose == 384 and buyer in (donor, other):
                    cases[key]["survey"] = directions(science, chart)
            shots[f"{buyer}/{dose}"] = cases
    return dict(opening=opening, shots=shots)


if __name__ == "__main__":
    flags = set(sys.argv[1:])
    if not __debug__ or flags - {"--held", "--record"}:
        raise SystemExit("Enable assertions. Use --held to replay the 384-grant test.")
    held = "--held" in flags
    books = {}
    for level in (1, 2):
        books[level] = acquire(level, (384,) if held else (24, 192))
        print("Finished whole level", level, flush=True)
    LAB["archive"](
        HERE / ("held.json.gz" if held else "books.json.gz"), books, "--record" in flags
    )
