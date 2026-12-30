"""Join one answer at the second plate to the marks X sees without a second filter."""

from collections import Counter
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LIMIT = run_path(str(HERE / "dimension.py"))
OPT = LIMIT["READER"]
X = OPT["X"]


def source_from_bit(marks, pair, present):
    """The second plate adds the higher of the two marks."""
    assert pair.bit_count() == 2 and marks & pair == pair
    second = 1 << (pair.bit_length() - 1)
    first = pair ^ second
    source = (marks ^ pair) | (second if present else 0)
    return source if source.bit_count() % 2 else source | first


def local_answer(chart, books, plate, side, guide):
    receipts = {}
    for word in bytes.fromhex(books[str(plate)]):
        mark, slot = divmod(word, 8)
        if slot >= 3:
            payer = chart[str(plate)][1][slot-3]
            assert payer not in receipts
            receipts[payer] = mark
    assert set(receipts) == {side, guide}
    assert receipts[side].bit_count() == 1
    return bool(receipts[side] & receipts[guide])


def check():
    originals = OPT["load"](HERE / "books.json.gz")
    forecasts = {}
    for sense in (-1, 1):
        path = OPT["path_and_doors"](sense)
        results = Counter()
        for source in LIMIT["SOURCES"]:
            row = originals[f"{sense}/{source}"]
            inlet, plate = [g[0][-1] for g in row["gates"][:2]]
            side = row["gates"][1][0][-2]
            guide = path[path.index(plate)-1]
            assert (plate, guide, side) == (32677812, 32677859, 32677815)
            for pair in LIMIT["SETTINGS"][1:]:
                answers = set()
                for q in LIMIT["SETTINGS"]:
                    books = row["rows"][f"{pair}/{q}"]["books"]
                    bit = local_answer(row["chart"], books, plate, side, guide)
                    payments = OPT["scatter"](row["chart"], books)
                    assert payments[side, plate] == [1 << (pair.bit_length()-1)]
                    assert payments[path[path.index(inlet)-1], inlet] == [source]
                    assert payments[plate, row["first"]] == [source | pair]
                    answers.add(bit)
                present, = answers
                raw = row["rows"][f"{pair}/0"]["books"][str(X)]
                receipt, = bytes.fromhex(raw)
                assert 3 <= receipt % 8 < 6
                marks = receipt >> 3
                recovered = source_from_bit(marks, pair, present)
                alternative = source_from_bit(marks, pair, not present)
                assert recovered == source and alternative == source ^ pair
                assert {s for s in LIMIT["SOURCES"] if s | pair == marks} == {
                    recovered, alternative
                }
                forecasts[sense, pair, marks, present] = recovered
                results[pair, present] += 1
        assert set(results.values()) == {4} and len(results) == 12
    assert len(forecasts) == 96
    return len(forecasts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check(), "sources recovered from a blank downstream reading and one earlier bit")
