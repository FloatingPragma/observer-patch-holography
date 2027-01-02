"""Use only blank and single-arm contacts for the prediction on the interrupted copies."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE / "read.py"))
H = run_path(str(HERE / "acquire_hold.py"))
SITES = X["SITES"]


def end(page):
    payers = [
        int(u)
        for u, raw in page.items()
        for op in bytes.fromhex(raw)
        if op < 251 and X["DOORS"][int(u)][op - 248] == 38
    ]
    (v,) = payers
    return v


def check():
    raw = decompress((HERE / "hold.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "9fede26f0c8fd5300c493791384b16b88ab9ab2f1b85dba27c3ccc4a9c71dae0"
    )
    base = {}
    for f, seed, words, tests in json.loads(
        decompress((HERE / "books.json.gz").read_bytes())
    ):
        if not f and tests:
            opening = X["initial"](seed, f, words)
            for a, b, results in tests:
                table = dict(
                    zip(sorted(set(X["LAB"]["programs"](a, b))), results, strict=True)
                )
                base[seed, a, b] = opening, table
    tally = Counter()
    lengths = []
    for (key, runs), which in zip(json.loads(raw), H["menu"](), strict=True):
        assert tuple(key) == which
        seed, a, b, w = key
        (slots, hand, lane), table = base[seed, a, b]
        (hold,) = table[((w,),)]
        length = sum(op >= 251 for raw in hold.values() for op in bytes.fromhex(raw))
        assert length > 0 and str(a) not in hold and str(b) not in hold
        lengths.append(length)
        arms = {}
        for (before, bid), (fixed, pages) in zip(H["arms"](a, b), runs, strict=True):
            assert fixed[len(before)] == hold and len(pages) == 38
            start = X["trace"](
                hand, slots, lane, [(u,) for u in (*before, w, *bid)], fixed
            )
            for u, page in enumerate(pages):
                X["trace"](start, slots, lane, [(u,)], [page])
            arms[before, bid] = pages
        for u in SITES:
            v = end(arms[(), ()][u])
            forecast = v in (a, b) and end(arms[(v,), ()][u]) == a + b - v
            original = table[((a,), (b,), (u,))][-1]
            old = X["winning"](original, (a, b), slots)
            measured = X["winning"](arms[(a, b), ()][u], (a, b), slots)
            assert forecast == measured
            tally[old, measured] += 1
            for before in ((), (a,), (b,)):
                assert not X["winning"](arms[before, ()][u], (a, b), slots)
                bid = tuple(v for v in (a, b) if v not in before)
                assert arms[before, bid][u] == arms[(a, b), ()][u]
            if seed == 4 and w == 33 and u == 33:
                assert not old and measured and v == 34
                print(
                    "Seed 4, A=34 B=36. Interruption and probe both at 33. Intervening receipts:",
                    length,
                )
    assert len(lengths) == 42 and (min(lengths), max(lengths)) == (1, 66)
    assert tally == {(False, True): 644, (True, True): 639, (False, False): 313}
    print(
        "1,596 correct forecasts from blank and singles. 639 preserved, 644 new, 313 failed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
