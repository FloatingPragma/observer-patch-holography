"""Read backwards from the final signs, independently of the forward traces."""

import copy
from fractions import Fraction
from hashlib import sha256
import json

import numpy as np
import pytest

from . import packet, read


@pytest.fixture(scope="module")
def archive():
    return packet.load()


def test_replayed():
    assert read.report() == json.loads((packet.HERE / "returns.json").read_text())


def test_count_and_selection(archive):
    one, w, lab, s = archive
    # Count all strict events once, from the vacancy endpoint.
    killed = (w == 22).sum((1, 2))
    assert killed.sum() == 183 and np.array_equal(killed, (w == 58).sum((1, 2)))
    for value in (0, 2):
        opening = int((w[0, :, 0] // 27 == value).sum())
        series = (w[:, :, 2] // 3 % 3 == value).sum(1)
        np.testing.assert_array_equal(series, opening - killed.cumsum())
        assert series[364] > 1 and (series[365:-1] == 1).all() and series[-1] == 0
    # With one deviation, arrivals and departures alternate. Count pairs
    # independently from the residence at the start and end of the suffix.
    n = []
    for source, code in ((0, 28), (2, 52)):
        entered = (w[366:] == code).sum((0, 2))
        prior = w[365, :, -1] // 3 % 3 == source
        n.append(np.where(prior, entered, np.maximum(0, entered - 1)))
    minima = np.minimum(*n)
    assert np.flatnonzero(minima == minima.max()).tolist() == [794]
    assert np.bincount(minima).tolist() == [1222, 39, 13, 2, 3, 1]


def test_reverse_path(archive):
    _, w, lab, s = archive
    results = json.loads((packet.HERE / "returns.json").read_text())
    for item in results["terminals"]:
        q = item["q"]
        expected = 0 if q < 0 else 2
        endword = 22 if q < 0 else 58
        (h,) = np.where((w[-1] == endword).any(1))[0]
        assert s[-1, h] == item["sign"] != 0
        path = []
        for t in range(len(w) - 1, 365, -1):
            if t + 1 < len(w):
                assert not s[t, h]
            j = 2
            while j >= 0:
                v = w[t, h, j]
                if v == endword:
                    assert t + 1 == len(w)
                elif v in (28, 52):
                    assert v // 3 % 3 == expected
                    p = lab[t, h, j]
                    (a,) = np.flatnonzero(lab[t, p] == h)
                    assert w[t, p, a] == (12 if q < 0 else 68)
                    path.append([t + 1, p, a, h, j])
                    j, h = a, p
                else:
                    assert v == (10 if q < 0 else 70)
                j -= 1
        assert h == item["start"] and len(path) == item["moves"]
        path.reverse()
        for r in results["returns"]:
            if r["q"] != q:
                continue
            out, slot, peer = r["out"]
            (i,) = [i for i, x in enumerate(path) if x[:4] == [out, 794, slot, peer]]
            seq = path[i : i + r["hops"]]
            stop, last, _, home, at = seq[-1]
            assert all(seg[3] != 794 for seg in seq[:-1])
            assert [stop, at, last] == r["back"] and home == 794
            assert (
                sha256(np.array(seq, dtype="<i4").tobytes()).hexdigest()
                == r["trajectory_sha256"]
            )


def test_reject_false_pairs(archive):
    one, w, lab, s = archive
    local = read.local(366, **one)
    original = local["returns"]
    tracks, _ = read.genealogy(366, w, lab, s)
    # Switching two identities leaves counts, ports and clock labels intact.
    altered = copy.deepcopy(original)
    altered[0]["q"], altered[8]["q"] = altered[8]["q"], altered[0]["q"]
    with pytest.raises((KeyError, ValueError)):
        read.reconcile(altered, tracks, lab[0].tolist())
    altered = copy.deepcopy(original)
    altered[8]["back"] = altered[8]["displays"][0]
    with pytest.raises(ValueError, match="different first arrival"):
        read.reconcile(altered, tracks, lab[0].tolist())
    assert read.before(one, w, lab, 366)[0]["actual"][0] == 13
    assert read.before(one, w, lab, 366)[1]["actual"] == [31, 709, 1, 754, 22]
    with pytest.raises(ValueError):
        read.certify_pair(w[:365])


def test_error_budget():
    record = json.loads((packet.HERE / "returns.json").read_text())
    result = record["intervals"]
    beta = Fraction(result["attaining_period"])
    slack = Fraction(result["extra_error"])
    errs = [r["elapsed"] - r["hops"] * beta for r in record["returns"]]
    assert (
        min(errs) == -1 - slack
        and max(errs) == 1 + slack
        and slack == Fraction(440, 311)
    )
    b = Fraction(result["upper"])
    residual = [r["elapsed"] - r["hops"] * b for r in record["returns"]]
    assert min(residual) == -1 and max(residual) == 111
    assert b == Fraction(1, 2) and result["extra_wait"] == "110"
    assert max(r["error"] for r in result["signed"]) == 207
