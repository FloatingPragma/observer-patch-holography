"""Audit the measured jobs separately from the proposed character comparison."""

from collections import Counter
import gzip
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
import pytest

from .opening import prepare


ROOT = (Path(__file__).parent / "experiments" / "particle_identification" /
        "propagation" / "paid_returns" / "sign")
DIGESTS = {
    "early": "c630372ee4a466148b7518158aeb0961fc0bba732b862ab3884dfce134bc5ec1",
    "exit": "e5b3f6a5b33ee6e3999cda9747e8751f0097eec988b724761deb571cb115fccb",
    "fresh": "80bc45f192f7dca28672b7a1ca7dc3c29a14afae67f2570224baa461676308bf",
    "ordinary": "51c96ecc0f5c3bb0ef26c167ba75c8ea0d1d6b5153c77dcaf09eca79cf0d26b5",
    "sign": "1133b04749842bd173562d3e0f3406dcc062884a515ae0f3ab95ef200f0c7d64",
}


def read(name):
    raw = gzip.decompress((ROOT / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    return raw


@pytest.fixture(scope="module")
def checks():
    before = sys.path.copy()
    try:
        yield run_path(str(ROOT / "audit.py")), run_path(str(ROOT / "ordinary.py"))
    finally:
        sys.path[:] = before


def test_price_class_and_lane_dependence(checks):
    audit, _ = checks
    meter = audit["prices"]
    q, doors = meter["profile"]()
    a = prepare(4, seed=108141)
    assert Counter(q.values()) == {1: 1749, 2: 1677, 0: 1674}
    assert set(np.flatnonzero(a.active[:-1])) == {2*u+i for u in doors for i in (0, 1)}
    for u in map(int, np.flatnonzero(a.active)):
        row = meter["levels"]["contacts"](doors, u)
        assert a.near[u].tolist() == [v if v//2 in doors else a.sink for v in row]
    assert meter["census"]() == {0: 9, 1: 7, 2: 8, "mixed": 36}
    for even in range(3):
        for odd in range(3):
            price = meter["meter"](even, odd)
            assert [price[u] for u in audit["LINE"]] == [even, odd, even, odd, even]
            assert {u: price[u] for u in a.near[4918]} == {4913: 0, 4915: 2*odd % 3, 4917: odd}


def test_signed_joint_response(checks):
    audit, _ = checks
    j, w, f, t, r = audit["LINE"]
    y = audit["Y"]
    result = audit["joint"](read("sign"))
    assert len(result) == 16
    assert audit["swaps"](read("sign")) == {
        33: ([(4907, 68, 0), (4985, 69, 0)], bytes([1, 2])),
        35: ([(4975, 70, 0), (4985, 75, 1)], bytes([8, 9])),
        60: ([(4907, 117, 15), (4975, 116, 15)], bytes([121, 122])),
    }
    for (_, _, sw, st), row in result.items():
        assert row == {
            j: {w: -1, y: 1}, y: {j: 1},
            w: {f: -1} if sw == 1 else {},
            f: {t: -1} if sw == 1 else {},
            t: {r: -1} if sw == st == 1 else {},
            r: {4915: -1} if sw == st == 1 else {},
        }


def test_ambiguous_origins_and_predictable_exit(checks):
    audit, _ = checks
    assert audit["early"](read("early")) == {
        (108151, False): (58, 107, 144, 105, 144),
        (108151, True): (58, 107, 144, 105, 144),
        (108152, False): (58, 101, 127, 125, 144),
        (108152, True): (58, 101, 129, 125, 144),
    }
    raw = read("exit")
    assert audit["exits"](raw) == {
        (None, 0, 0): 12, (4913, 2, 0): 4, (4915, 1, 1): 4, (4917, 0, 2): 4,
    }
    r = audit["R"]
    run = audit["runs"]
    for (_, first, name), a, books in run["unpack"](raw, run["exit_designs"], run["exit_opening"]):
        triggered = name in ("early", "both")
        prediction = audit["predict"](books[r][:78 if triggered else 79], a.near[r])
        assert prediction == ((4913, 4915, 4917)[first] if triggered else None)


@pytest.mark.parametrize("name,counts,coverage,hops", [
    ("ordinary", (16, 53, 93, 77, 261, 976), (109, 37, 16, 563, 302, 449), (85, 4)),
    ("fresh", (10, 38, 34, 37, 123, 491), (51, 27, 4, 249, 153, 249), (28, 3)),
])
def test_unprepared_payments(checks, name, counts, coverage, hops):
    _, obs = checks
    seeds = obs["FRESH" if name == "fresh" else "SEEDS"]
    outcomes, cases, lengths = Counter(), Counter(), Counter()
    for _, result, paths, sure in obs["report"](read(name), seeds):
        outcomes.update(result)
        cases.update(sure)
        lengths.update(len(route)-1 for route in paths)
    assert outcomes == dict(zip(((2, 0), (2, 1), (2, 2), (3, 1), (3, 2), (3, 3)), counts, strict=True))
    assert cases == dict(zip(((2, 0), (2, 1), (2, 2), (3, 0), (3, 1), (3, 2)), coverage, strict=True))
    assert lengths == {1: hops[0], 2: hops[1]}


def test_independent_offer_reader_and_corrupted_witness(checks):
    audit, obs = checks
    _, a, books = next(obs["unpack"](read("ordinary")))
    cases = {}
    for (u, start), (v, end), n, count, _ in obs["score"](a, books):
        if n == 2 and count and (books[v][end-4] & 7) >= 3:
            payers, jobs, _ = audit["reader"]["volley"](
                a, books, v, end, dict.fromkeys(books, 0), minimum=1)
            assert len(payers) == len(jobs) == count and u not in payers
            cases[count] = v, end
            if len(cases) == 2:
                break
    assert set(cases) == {1, 2}
    v, end = cases[2]
    book = bytearray(books[v])
    book[end] ^= 8
    with pytest.raises(AssertionError):
        obs["index"](a, {**books, v: book})


def test_three_port_character_test_on_the_declared_code():
    face = run_path(str(ROOT / "face.py"))
    assert face["check"]() == pytest.approx((0.03162508931233, 0.37081225598995), abs=1e-12)
