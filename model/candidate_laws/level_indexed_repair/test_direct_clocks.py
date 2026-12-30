"""Audit one-ended forecasts and the reconstruction of a withheld contact book."""

from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np
import pytest


ROOT = Path(__file__).parent / "experiments" / "spectrometer" / "symmetry" / "late" / "direct"


@pytest.fixture(scope="module")
def reader():
    return run_path(str(ROOT / "exterior.py"))


def evidence(module, digest):
    raw = gzip.decompress(module["ARCHIVE"].read_bytes())
    assert sha256(raw).hexdigest() == digest
    return raw


def test_prepared_returns_at_both_ends(reader):
    direct = reader["cold"]["reader"]
    raw = evidence(direct["capture"], "d97448f5dd73595a437c3d61a9e6d1055db67b3d95f6e0213b59781f70e2d8ac")
    rows = [report for _, report in direct["reports"](raw)]
    assert sum(n for n, *_ in rows) == 17216
    assert all(sum(ranks.values()) == 96 for _, ranks, _, _ in rows)
    assert sum((times for _, _, times, _ in rows), Counter()) == {"later": 1220, "earlier": 1084}
    assert Counter(row[4] for *_, echoes in rows for row in echoes) == {1: 36, 2: 54, 3: 6}
    trial, books, fields, truth, digest = json.loads(raw)[0]
    fields[0][1][-1] += 1
    with pytest.raises(AssertionError):
        direct["scores"](trial, books, fields, truth, digest)


def test_direct_period_bounds_allow_independent_issue_phases(reader):
    direct = reader["cold"]["reader"]
    raw = gzip.decompress(direct["capture"]["ARCHIVE"].read_bytes())
    row, = (r for r in json.loads(raw) if r[0] == [1, False, True])
    _, books, fields, _, _ = row
    a = direct["prepare"](1)
    ada, bea = 0, a.bea
    tape = dict(zip(direct["capture"]["sites"](a), map(bytes.fromhex, books), strict=True))
    entries = direct["read"](ada, bea, list(a.near[ada]).index(bea),
                             3 + list(a.priority[ada]).index(bea),
                             list(a.near[bea]).index(ada), tape[ada], fields[0])
    contacts = {item.contact.ordinal: item for item in entries if item.contact.sender == bea}
    first, other, returned = (contacts[i] for i in (420, 430, 431))
    assert first.predict_return and other.predict_return
    assert returned.index == other.index + 2
    assert [(e.contact.date, e.local_credit) for e in (first, other, returned)] == [
        (1195, 1253), (1219, 1280), (1222, 1281)]

    def ratios(start, end):
        # The receiver's arrivals are exact credit events. Each sender issue
        # can lie anywhere between its reported credit and its next credit.
        b = end.contact.date - start.contact.date
        a = end.local_credit - start.local_credit
        return Fraction(b-1, a), Fraction(b+1, a)

    starts = ratios(first, other)
    echo = ratios(other, returned)
    assert starts == (Fraction(23, 27), Fraction(25, 27))
    assert echo == (2, 4) and starts[1] < echo[0]


def test_cold_transfer_is_restricted(reader):
    cold = reader["cold"]
    raw = evidence(cold, "08ac19b6e3a134ecdec2a65f15a6c7204810e13fd5f43d571a9494f208fa6598")
    rows = list(cold["reports"](raw))
    assert len(rows) == 64
    total = sum((counts for _, (counts, _) in rows), Counter())
    assert total == dict(receipts=51734, adjacent=51542, unequal=7000, selected=3922,
                         from_ada=3052, raw_mismatch=745, third=3160, raw_third_mismatch=457)
    assert rows[0][1][1]["unequal"] == (0, 25, 24, 25, 25, 27)
    assert rows[4][1][1]["raw"] == (0, 11, 10, 11, 30, 33, 36, 31, 34, 36)


def test_contract_signed_cycles_and_leave_disconnected_offsets_free(reader):
    # Compare every returned difference with known potentials. Reverse some
    # paths, repeat conflicting parent choices and leave one singleton.
    solve = reader["solve"]
    rng = np.random.default_rng(8149)
    for n in (3, 37, 112):
        truth = rng.integers(-20, 21, size=n+1, dtype=np.int32)
        edges = [(i, i+2) for i in range(n-2)] + [(i, i+4) for i in range(n-4)]
        edges += [(b, a) for a, b in edges]
        rng.shuffle(edges)
        x, y = np.array(edges, dtype=np.int32).T
        costs = truth[y]-truth[x]
        root, value = solve(n+1, x, y, costs)
        assert np.array_equal(root[:-1], np.arange(n) % 2)
        assert root[-1] == n
        assert np.array_equal(value, truth-truth[root])
        costs[0] += 1
        with pytest.raises(AssertionError, match="circuit"):
            solve(n+1, x, y, costs)


@pytest.fixture(scope="module")
def archive(reader):
    return evidence(reader, "11bfd49269db2b4432832c33df55c7a303db1e838ceed438fba10c4451b4e87d")


def test_original_and_fresh_comparisons(reader, archive):
    rows = list(reader["verify"](archive))  # Includes two independent whole panels.
    expected = reader["cold"]["TRIALS"] + [(l, 109071, p) for l in range(4) for p in (False, True)]
    assert [tuple(t) for t, _ in rows] == expected
    for bank, counts in (
        (rows[:64], [99891004, 90210066, 51542, 42574, 7000, 4180, 128, 51542, 7000,
                     0, 4, 0, 128, 128, 310016, 51734]),
        (rows[64:], [12491842, 11286980, 6442, 5390, 884, 566, 16, 6442, 884,
                     0, 4, 0, 16, 16, 38760, 6466]),
    ):
        scores = [row for _, pair in bank for row in pair]
        assert np.sum(scores, axis=0).tolist() == counts
        assert sum((row[14]+3) % 6 == 0 for row in scores) == (56 if len(bank) == 64 else 8)
        for row in scores:
            result = dict(zip(reader["COLUMNS"], row, strict=True))
            assert result["rotations"] == result["one_book"] == result["one_intake_order"] == 1
            assert result["returned"] == result["adjacent"]
            assert result["returned_unequal"] == result["unequal"]


def test_hidden_outgoing_copies_cannot_supply_the_answer(reader, archive):
    for (level, _, priority), _, _, sample in json.loads(archive):
        if not sample:
            continue
        a = reader["cold"]["reader"]["prepare"](level, reverse_priority=priority)
        books = {int(u): bytes.fromhex(b) for u, b in sample[0].items()}
        for target, peer in ((a.bea, 0), (0, a.bea)):
            exterior = {u: b for u, b in books.items() if u != target}
            for u in a.near[target]:
                slot = list(a.priority[u]).index(target)+3
                exterior[u] = bytes(b ^ 8 if (b & 7) == slot else b for b in exterior[u])
            result = reader["forecast"](a, target, peer, exterior)
            (first, inputs), = result[3].items()
            pred = reader["write_book"](a, target, first, inputs, result[-1], exterior)
            assert pred == books[target]
            stripped = {u: bytes(b & 7 for b in book) for u, book in exterior.items()}
            assert reader["forecast"](a, target, peer, stripped) == result
            # A different answer key cannot alter the forecast.
            damaged = bytearray(books[target])
            damaged[-1] ^= 8
            bad = dict(books)
            bad[target] = bytes(damaged)
            with pytest.raises(AssertionError):
                list(reader["compare"]((level, 109071, priority), bad, sample[1]))
