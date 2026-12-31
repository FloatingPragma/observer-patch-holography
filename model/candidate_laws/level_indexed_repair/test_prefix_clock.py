"""Clock counterexamples and exact positive alternatives on ordinary payment books."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments" / "collective_current" / "two_remaining"
P = run_path(str(HERE / "prefix.py"))
D = P["D"]
U = P["CENTRE"]


def test_repeated_types_and_raw_credit_rate_bounds():
    assert list(D["report"]()) == [
        ("86059", 129376, 105, 18, F(1, 13), F(129, 103), 129383, F(93, 103), (48, 49), (45, 54)),
        ("86065", 123596, 122, 19, F(2, 33), F(27, 23), 123599, F(27, 23), (81, 66), (81, 72)),
        ("86067", 129376, 73, 18, 0, F(97, 73), 129289, F(96, 73), (75, 54), (21, 19)),
        ("86067+", 129376, 73, 28, F(1, 39), F(97, 73), 129289, F(96, 73), (75, 54), (21, 19)),
    ]


def restore_order(v, text):
    """Independently undo reversed reader priorities for the zero-mask preparation."""
    sides = sum(w >= 0 for w in P["R"]["neighbours"](v))
    result = bytearray()
    for incoming, block in groupby(bytes.fromhex(text), lambda x: x >= 3):
        data = bytes(block)
        if incoming:
            assert max(data) < 3 + sides
            result.extend(5 + sides - b for b in reversed(data))
        else:
            result.extend(data)
    return result.hex()


def test_same_prefix_different_ratios_and_sharp_threshold():
    runs = P["read"]()
    pair = [runs[False, j, j] for j in (0, 1)]
    ratios, spread = P["verify_runs"](pair)
    assert ratios == [(15, 75), (14, 94)]
    assert spread == [F(19, 1118)] * 2
    for (reverse, i, j), books in runs.items():
        if reverse:
            assert {u: restore_order(int(u), s) for u, s in books.items()} == runs[False, i, j]
    for reverse in (False, True):
        a, b = [bytes.fromhex(runs[reverse, j, j][str(U)]) for j in (0, 1)]
        assert a[:183] == b[:183] and a[183] != b[183]


def test_witnesses_reject_a_wrong_term_or_a_reversed_order():
    _, pages, books, u, i, panel = next(D["cases"]())
    words, edges, _ = D["tickets"](pages, books, panel)
    first = json.loads((HERE / "drift.json").read_text(encoding="utf-8"))["86059"]
    with pytest.raises(AssertionError):
        D["certificate"](first["terms"][1:], edges, words, u, i)
    dates = D["uniform"](words, edges)
    dates[u, i + 1] = dates[u, i]
    with pytest.raises(AssertionError):
        D["spread"](dates, words, edges)


@pytest.mark.parametrize("controls,count,first,second,immediate,digest", [
    (False, 24, 12, 24, 18, "218bacab8e49dd186142f1c9ac318e4bb91111cff270a8d674344332209907b7"),
    (True, 12, 7, 10, 5, "42a9666c1a0348be64d644aefecdf65d7ec9affa8edbfa03693f4c61226f7f60"),
])
def test_two_outside_rules_and_one_local_bit(controls, count, first, second, immediate, digest):
    path = HERE / ("prefix_controls.json.gz" if controls else "prefix.json.gz")
    assert sha256(gzip.decompress(path.read_bytes())).hexdigest() == digest
    data = P["read"](controls)
    outcomes = list(P["predictions"](data))
    assert len(outcomes) == count
    assert all(None not in row for row in outcomes)
    assert sum(a == y for _, _, _, a, b, x, y in outcomes) == first
    assert sum(b == y for _, _, _, a, b, x, y in outcomes) == second
    assert all(x == y for _, _, _, a, b, x, y in outcomes)
    assert sum(y for *_, y in outcomes) == immediate
    if controls:
        assert {(i, j) for _, i, j, _, b, _, y in outcomes if b != y} == {(2, 1), (3, 0)}
    else:
        assert {j for _, _, j, a, _, _, y in outcomes if a != y} == {2, 3}
    counts = Counter()
    for (flip, i, j), pages in data.items():
        prefix = P["cutoff"](pages, flip)
        receipts = sum(b % 8 >= 3 for b in prefix)
        counts[receipts] += 1
        assert P["relay_bit"](prefix) == (receipts >= 102)
        assert P["relay_bit"](None) is None
    assert set(counts) <= {101, 102, 103} and counts[101] == count - immediate


def test_local_returns_through_two_contacts():
    reader = run_path(str(HERE / "relay_marks.py"))
    direct, changed = list(reader["pair"]())
    assert direct == [1] * 38 + [2]
    assert changed == [1] * 39
    for marks, periods in ((direct, 15), (changed, 14)):
        assert sum(marks[25:39]) == periods * marks[0]
    trials = list(reader["survey"]())
    assert [s for s, _ in trials] == list(range(86057, 86069))
    assert sum((c for _, c in trials), Counter()) == {
        (1, 1): 16727, (2, 2): 177, (0, 0): 367,
    }
    # Two distinct neighbours can certify the intervening return.
    full = reader["local_books"](P["read"]()[False, 0, 0])
    assert reader["read"](full, U, 38) == 2
    for keep in (P["OTHER"], 123596):
        subset = {v: full[v] for v in (U, P["RELAY"], keep)}
        assert reader["read"](subset, U, 38) == 2
    subset = {v: full[v] for v in (U, P["RELAY"])}
    assert reader["read"](subset, U, 38) == 0
