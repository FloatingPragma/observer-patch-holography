"""Compare matched incoming, outgoing and subsequent blank local tickets."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "read.py"))
load, meter, read_books, energy_sign, signed = (
    PARENT[k] for k in ("load", "meter", "read_books", "energy_sign", "signed")
)
PI, T, A, B, RECEIVER = (PARENT[k] for k in ("PI", "T", "A", "B", "RECEIVER"))


def check_ticket(action, roster, source, dest):
    u, status, words = action
    assert u == source and status == (8 if dest is None else 0)
    both, paid = read_books(words, roster)
    if dest is None:
        assert not both and not paid
    else:
        assert paid == {(source, dest, 0): 1}
        assert both == {source: [("out", dest, 0)], dest: [("in", source, 0)]}


def main():
    archive = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    calibration = load(PI / "joint/recurring_charge/books.json.gz")
    count = 0
    for arm, parent in zip(archive, old, strict=True):
        roster = arm["roster"]
        assert parent["roster"] == roster
        q, offsets = meter(roster, calibration["support"], calibration["reporters"])
        assert [q.get(u, 0) for u in (T, A, B, RECEIVER)] == [1, 0, 0, 0]
        assert [row["sign"] for row in arm["cases"]] == [-1, 0, 1]
        for row in arm["cases"]:
            s = row["sign"]
            before = energy_sign(row["before"], roster, q, offsets)
            assert before == energy_sign(
                parent["cases"][f"live/{s}/3"]["cuts"][0], roster, q, offsets
            )
            n, h, sign = before
            assert n == 1 and sign == s
            for u, st, w in row["priming"]:
                local, p = read_books(w, roster)
                assert (
                    u in (A, B) and st == 0 and T not in local and sum(p.values()) == 1
                )
            expected = {-1: RECEIVER, 0: B, 1: A}[s]
            assert roster[str(T)][0][h] == expected
            for source in (A, B, None):
                trial = row["arms"][str(source)]
                if source:
                    check_ticket(trial["incoming"], roster, source, T)
                    check_ticket(trial["outgoing"], roster, T, expected)
                    end = (1, (h + 1) % 3, signed(s + 1))
                else:
                    assert trial["incoming"] is None
                    check_ticket(trial["outgoing"], roster, T, None)
                    end = before
                check_ticket(trial["silent"], roster, T, None)
                assert energy_sign(trial["after"], roster, q, offsets) == end
                count += 1
    assert count == 18
    print(
        "A and B both gave the same outgoing peer: 32676887 at -1, 32676891 at 0, 32676979 at +1. All 12 paid arms refused the next issue; all 6 blanks refused both."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
