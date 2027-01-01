"""Verify the frozen clock, its out-of-sample failure and both memory bounds."""

from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent / "experiments/clock_enclosures/memory"
READ = run_path(str(HERE / "read.py"))


def test_minimum_memory_for_receipt_intervals():
    assert READ["lower"](5) == (165, 78)
    assert READ["upper"](6) == (324, 22609)
    assert READ["lower"](6) == (60, 150)
    assert READ["upper"](7) == (486, 35071)


def test_swapped_stocks_on_two_new_exteriors():
    counts, examples = READ["transfer"]()
    for hand, values in (
        ("1", (13632, 752, 1441242, 532509, 3339, 78)),
        ("2", (14532, 1119, 2025377, 672329, 23465, 81)),
    ):
        panel = counts[hand]
        assert panel["trials"] == 81 and panel["complete"] == 0
        keys = "operations unknown pairs covered failed rejected".split()
        assert tuple(panel[key] for key in keys) == values
    assert examples == {
        "1": ("0002", 33358343, 31, 33, 33358336, 50, 54, 20, 269),
        "2": ("1002", 32670726, 4, 8, 33358336, 36, 48, 75, 894),
    }


def test_direct_return_without_graph_or_prefix_sums():
    z, n = 33358343, 33358336
    words, chart = next((w, c) for case, w, c in READ["panels"](True)
                        if case == ("1", "0002"))

    def positions(x, y, receipt):
        return [i for i, op in enumerate(words[x], 1)
                if (op >= 3) == receipt and chart[x][receipt][op % 3] == y]

    assert positions(z, n, False)[5] == 32
    assert positions(n, z, True)[5] == 50
    assert positions(n, z, False)[11] == 55
    assert positions(z, n, True)[11] == 33
    costs = READ["prices"]()
    for x, start, end, credits, expected in (
        (z, 31, 33, (15, 16), [10, 10]),
        (n, 50, 54, (17, 19), [10, 208, 10, 41]),
    ):
        book = "".join(map(str, words[x]))
        assert all(book[i-1] in "345" for i in (start, end))
        assert tuple(sum(op in "345" for op in book[:i]) for i in (start, end)) == credits
        assert [costs[x][book[i-6:i]] for i in range(start+1, end+1)] == expected
