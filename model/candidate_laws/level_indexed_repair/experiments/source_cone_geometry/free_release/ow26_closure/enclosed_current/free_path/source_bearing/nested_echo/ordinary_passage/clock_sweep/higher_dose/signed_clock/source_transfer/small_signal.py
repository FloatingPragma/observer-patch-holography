"""Read matched direct passages and the one-unit domain of the frozen signal ruler."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRANSFER = run_path(str(HERE / "read.py"))
RANGES = TRANSFER["RANGES"]


def passage(books, received, payer, home, weights):
    entries = bytes.fromhex(books.get(str(home), ""))
    pages = [received[e][0] for e in sorted(received) if e[:2] == (payer, home)]
    if len(pages) < 2:
        return None
    span = entries[pages[0]:pages[1]]
    return sum(op >= 3 for op in span), sum(weights[op] for op in span)


def main():
    rows = {key: [] for key in ("old", "new")}
    gaps = {}
    weights = {"old": TRANSFER["OLD"], "new": TRANSFER["NEW"]}
    for q, _, _, trials in TRANSFER["verified"]():
        for name, books, paid, received in trials:
            if name.endswith("/1"):
                for key, w in weights.items():
                    rows[key].append(RANGES["projected"]((q, name), books, paid, received, w))
            if name == "18/1/1":
                gaps[q] = (passage(books, received, 35, 18, weights["new"][6:]),
                           passage(books, received, 18, 35, weights["new"][:6]))
    assert gaps == {q: ((3, 11), (1, 7)) for q in (94, 95, 97, 98)} | {
        0: (None, None), 100: (None, (2, 9)), 128: (None, None)}
    for label, book, paid, received in RANGES["all_trials"]():
        if label[0] == 1:
            for key, w in weights.items():
                rows[key].append(RANGES["projected"](label, book, paid, received, w))
    project = RANGES["PROP"]["round_trip"]
    for records in rows.values():
        for batch in (records[:60], records):
            assert all(a+b+k > 0 for trial in batch for (a,b), (k, _) in trial.items())
            assert project(batch)[:3] == (0, 3, False)
        assert len(records) == 123
    print("Both frozen settings pass all 60 new one-unit admissions and all 123 combined.")
    print("Positive round-trip times below three units are exactly compatible on both domains.")
    print("At four source budgets the same direct passages give 3 local credits at 18 and 1 at 35.")
    print("At source budget 100, 35 counts 2 and 18 receives no second direct ticket.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
