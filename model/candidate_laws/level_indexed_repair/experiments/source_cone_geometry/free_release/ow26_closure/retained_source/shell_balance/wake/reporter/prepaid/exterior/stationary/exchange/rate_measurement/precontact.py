"""Compare equal-length detector records outside the future of fresh source issues."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEDGER = run_path(str(HERE.parent / "read.py"))


def early_words(row, roster, source, stations):
    local, _, marks = LEDGER["ordered_tickets"](row["words"], roster)
    past = LEDGER["end_ancestors"](local)
    issues = {(source, t) for t in marks if t[0] == source}
    parts = []
    for h in stations:
        journal = local.get(h, [])
        eligible = [
            t
            for t in journal
            if (h, t) not in issues and not issues.intersection(past[h, t])
        ]
        assert eligible == journal[: len(eligible)]
        words = bytes.fromhex(row["words"].get(str(h), ""))
        assert len(words) == len(journal)
        parts.append(words[: len(eligible)])
    return parts, bool(issues)


def first_difference(left, right, receipts=False, strip_marks=False):
    def select(words):
        return [
            v % 8 if strip_marks else v for v in words if not receipts or v % 8 >= 3
        ]

    a, b = select(left), select(right)
    # A missing later entry supplies no evidence on either local clock.
    return next(((i, x, y) for i, (x, y) in enumerate(zip(a, b), 1) if x != y), None)


def check(filename, stations):
    archive = json.loads(gzip.decompress((HERE / filename).read_bytes()))
    rows, roster = archive["rows"], archive["roster"]
    settings = [k.split("/", 1)[1] for k in rows if k.startswith("B/")]
    expected_b = [1, 1] if stations == (20, 23) else [1, 0]
    tally = Counter()
    for setting in settings:
        blank = rows["blank/" + setting]
        for arm, src in zip(("B", "C"), archive["sources"], strict=True):
            row = rows[arm + "/" + setting]
            early, issued = early_words(row, roster, src, stations)
            comparison, blank_issue = early_words(blank, roster, src, stations)
            assert not blank_issue and issued == (arm == "B")
            assert row["start"] == (expected_b if arm == "B" else [0, 0])
            assert blank["start"] == [0, 0]
            if arm == "C":
                assert all(
                    row["words"].get(str(h), "") == blank["words"].get(str(h), "")
                    for h in stations
                )
                assert (row["words"] == blank["words"]) == (stations == (124, 101))
            for h, a, b in zip(stations, early, comparison, strict=True):
                assert a and b
                for mode, kwargs in (
                    ("words", {}),
                    ("directions", {"strip_marks": True}),
                    ("incoming", {"receipts": True}),
                    ("incoming directions", {"receipts": True, "strip_marks": True}),
                ):
                    result = first_difference(a, b, **kwargs)
                    tally[arm, h, mode] += result is not None
                    if arm == "B" and filename == "books.json.gz" and h == 124:
                        assert result == (
                            (2, 3, 4) if mode.startswith("incoming") else (5, 0, 4)
                        )
                    if arm == "B" and stations == (20, 23) and mode == "directions":
                        assert result == ((1, 1, 0) if h == 20 else (2, 1, 0))
    for arm in ("B", "C"):
        for i, h in enumerate(stations):
            expected = (
                {
                    "books.json.gz": (5, 0),
                    "references.json.gz": (7, 0),
                    "shell.json.gz": (5, 5),
                }[filename][i]
                if arm == "B"
                else 0
            )
            assert all(
                tally[arm, h, k] == expected
                for k in ("words", "directions", "incoming")
            )
            expected_incoming = 0 if h == 23 else expected
            assert tally[arm, h, "incoming directions"] == expected_incoming
            print(
                f"{filename} {arm}/blank at {h}: words {expected}/{len(settings)}, directions {expected}, incoming directions {expected_incoming}."
            )
    print(f"Opening credits at {stations}: B {expected_b}, C and blank [0,0].")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, pair in (
        ("books.json.gz", (124, 101)),
        ("references.json.gz", (124, 101)),
        ("shell.json.gz", (20, 23)),
    ):
        check(name, pair)
