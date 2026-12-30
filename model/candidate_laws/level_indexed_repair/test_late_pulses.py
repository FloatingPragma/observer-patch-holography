"""Separate future packet information, old records and supplied command actions."""

from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys

import pytest


ROOT = Path(__file__).parent / "experiments" / "spectrometer" / "symmetry" / "late"


@pytest.fixture(scope="module")
def panel():
    frames = run_path(str(ROOT / "frames.py"))
    small, large = (gzip.decompress(frames[key]["ARCHIVE"].read_bytes()) for key in ("CAP", "level"))
    assert sha256(small).hexdigest() == "9c3ca15b381c73043362e4acf17468c9109ad0def6fc62155fe506449e62641d"
    assert sha256(large).hexdigest() == "71b728f52e992b1a9b93b5d7cd17d9abf4744498d91831fcff913784caa45518"
    return frames, small, large


def test_two_questions_and_one_bit_limit():
    q = run_path(str(ROOT / "questions.py"))
    assert q["target"]() == Fraction(5189, 6250)
    assert [q["best"](i) for i in range(1, 5)] == [Fraction(k, 8) for k in (4, 6, 7, 8)]
    assert q["rotations"](30) == q["rotations"](-30)
    assert Fraction(50, 1000) < (1 + q["rotations"](30))/2 < Fraction(51, 1000)


def test_late_packets_and_transient_date(panel):
    frames, raw, _ = panel
    expect = {
        (0, 109011): (8, 257, [267, 270], [282, 249], [302, 267], [249]*4),
        (0, 109012): (8, 252, [267, 266], [281, 248], [300, 265], [246, 246, 247, 247]),
        (1, 109011): (3, 662, [685, 685], [705, 696], [737, 725], [696]*4),
        (1, 109012): (3, 660, [685, 685], [707, 698], [734, 722], [698]*4),
    }
    for (level, seed, _), row in frames["reader"]["reports"](raw):
        assert tuple(row[k] for k in ("preparation", "first", "fourth", "dates",
                                      "askAt", "firstDate")) == expect[level, seed]
        assert row["earlyWords"] == row["blocks"] == row["late"] == 1
        assert row["earlyPackets"] == row["earlyFronts"] == len(set(row["firstDate"]))


def test_changed_payer_mask_or_credit_is_detected(panel):
    frames, raw, fresh = panel
    read = frames["reader"]
    trial, warm, _, _ = json.loads(raw)[0]
    level, seed, _ = trial
    a = read["prepare"](level, seed=seed)
    data = bytearray.fromhex(warm[0][0])
    data[0] ^= 8
    warm[0][0] = data.hex()
    with pytest.raises(AssertionError):
        read["opening"](a, warm)
    sites, warm, _, _ = json.loads(fresh)
    a = read["prepare"](2, seed=109021)
    book = bytearray.fromhex(warm[0][0])
    del book[next(i for i, x in enumerate(book) if x & 7 >= 3)]
    warm[0][0] = book.hex()
    with pytest.raises(AssertionError):
        frames["level"]["links"](a, sites, warm)


def test_all_covariant_updates_at_both_readers(panel):
    frames, raw, fresh = panel
    for label, a, sites, words in frames["menus"](raw, fresh):
        cases = dict(frames["run"](a, sites, words))
        assert len(cases) == 25
        for (incoming, outgoing), row in cases.items():
            first, peer, joint = row
            for early, late, _, length in row:
                assert early == late and 0 <= length <= 3
            assert joint[:2] == ((4, 4) if incoming else (1, 1))
            if not (incoming or outgoing):
                assert [r[2] for r in row] == [60, 60, 3600]
            elif label[:2] == (1, 109012) and (incoming, outgoing) in ((2, 3), (3, 2)):
                assert [r[2] for r in row] == [5, 1, 5]
            else:
                assert first[2] == peer[2] == joint[2] == 1
        if label[0] == 2:
            assert [sum(c[i][1] == 4 for c in cases.values()) for i in range(3)] == [17, 14, 20]
            assert Counter(row[2][3] for row in cases.values()) == {0: 1, 1: 13, 2: 10, 3: 1}


def test_equal_frames_from_the_same_preparation():
    """Use actual vertex permutations and the two real 2-by-2 matrices."""
    from math import sqrt

    check = run_path(str(ROOT / "matches.py"))
    raw = gzip.decompress(check["ARCHIVE"].read_bytes())
    assert sha256(raw).hexdigest() == "a7d904785282c79eeea6a1b732341ce802732d7d8d8619bf584eab52e6280fd7"
    assert len(set(check["WORDS"])) == 924
    expected = [((0, 109031), 8, 1, 34), ((1, 109032), 3, 1, 33)]
    for report, info in zip(check["report"](raw), expected, strict=True):
        assert report[:-1] == info
        assert report[-1] == [Fraction(576, 625)] * 25

    ports = check["frame"]["ports"]
    opposite = ports["OPPOSITE"]

    def action(a, u, site, rows, i, o):
        vertices = list(range(12))
        for row in rows:
            for x in bytes.fromhex(row[site]):
                side, step = x % 8, o
                if side >= 3:
                    payer = a.priority[u, side-3]
                    side, step = list(a.near[u]).index(payer), i
                ring = ports["RINGS"][ports["gateway"](side)]
                rotation = list(range(12))
                for j, v in enumerate(ring):
                    target = ring[(j+step) % 5]
                    rotation[v] = target
                    rotation[opposite[v]] = opposite[target]
                vertices = [rotation[v] for v in vertices]
        return vertices

    def probability(word):
        x, y = 1., 0.
        for letter in word + "AABB":
            if letter == "A":
                x = -x
            else:
                x, y = (x-2*y)/sqrt(5), (-2*x-y)/sqrt(5)
        return x*x

    for (level, seed), _, _, pairs, arms, _ in json.loads(raw):
        a = check["books"]["prepare"](level, seed=seed)
        workers = [u for u in range(a.sink) if a.active[u]]
        for number, (left, right) in enumerate(pairs):
            i, o = divmod(number, 5)
            for u in (0, a.bea):
                idx = workers.index(u)
                assert action(a, u, idx, arms[left], i, o) == action(a, u, idx, arms[right], i, o)
            assert abs(probability(left) - 0.0784) < 1e-13
            assert abs(probability(right) - 1.) < 1e-13


def test_marked_intervals_allow_a_seven_value_reader():
    from itertools import combinations

    check = run_path(str(ROOT / "matches.py"))
    outputs = check["codebook"]()
    assert set(outputs) == set(range(7))
    assert min(max(abs(p-r), abs(q-s)) for (p, q), (r, s) in
               combinations(outputs.values(), 2)) == Fraction(176, 625)
    raw = gzip.decompress(check["ARCHIVE"].read_bytes())
    assert list(check["compare_readers"](raw)) == [(0, 34, 32, 2), (1, 33, 33, 0)]
    assert check["register"](["B", None, "A"]) is None


def test_no_grant_clock_or_boundaries_needed():
    """Cross-check withheld receipts and the previous witnesses without cuts."""
    uncut = run_path(str(ROOT / "uncut.py"))
    raw = gzip.decompress(uncut["ARCHIVE"].read_bytes())
    assert sha256(raw).hexdigest() == "61e778d29cf08cdbddc81dd1435db80853aef1da0c97f70773aaa89abd33168b"
    for (level, _, mode), count, errors, exact in uncut["verify"](raw):
        assert exact == (mode == "three")
        if exact:
            assert (count, errors) == (32, {})
        elif mode == "matched":
            assert errors == {"broken": (25, 27, 25)[level]}
            assert count + errors["broken"] == 32
        else:
            assert errors["partial"] > 0

    # The matched control has identical traffic totals on every observed slot.
    totals = {}
    for (level, priority, mode), links, books, truth, _ in json.loads(raw):
        if mode == "two":
            continue
        row = [Counter(x & 7 for x in bytes.fromhex(b)) for b in books]
        assert totals.setdefault((level, priority), row) == row
        if mode == "three":
            changed = bytearray.fromhex(books[0])
            idx = next(j for j, x in enumerate(changed) if (x & 7) == links[0][1])
            changed[idx] ^= 8
            with pytest.raises(AssertionError):
                uncut["read"](links, [changed.hex(), *books[1:]])

    previous = run_path(str(ROOT / "matches.py"))
    recovered = 0
    for (level, seed), warm, blocks, _, arms, _ in json.loads(gzip.decompress(previous["ARCHIVE"].read_bytes())):
        a = previous["books"]["prepare"](level, seed=seed)
        workers = [u for u in range(a.sink) if a.active[u]]
        keep = [workers.index(u) for u in (0, *a.near[0, :2])]
        links = uncut["chart"](a)
        for word, sections in arms.items():
            logs = ["".join(row[j] for row in warm + sections) for j in keep]
            contacts, errors = uncut["read"](links, logs)
            assert not errors
            letters = "".join(x for _, x, _ in contacts)
            assert letters == "AABB" * ((len(warm)-1)//4) + word + "AABB" * blocks
            assert previous["register"](letters) == previous["power"](word) % 7
            recovered += 1
    assert recovered == 67


def test_pulse_reader_runs_without_site_imports_from_other_tests():
    face = ROOT.parents[2] / "particle_identification" / "propagation" / "paid_returns" / "sign"
    subprocess.run([sys.executable, "-IB", str(face / "face.py")], check=True)
