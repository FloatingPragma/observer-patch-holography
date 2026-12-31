"""Indistinguishable replies at 123592 with different handling at 123599."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pair_time.py"))
FILE = HERE / "dispatch.json.gz"


def distinguish(pair):
    a, b = map(P["Reader"], pair)
    launch, accept = a.sent[34], b.received[34]
    answer, end = b.sent[39], a.received[39]
    assert (launch, accept, answer, end) == (202, 231, 236, 203)
    assert a.word[launch] >> 3 == b.word[accept] >> 3
    assert b.word[answer] >> 3 == a.word[end] >> 3
    assert (34, 39, 215, 215) in P["forecasts"](a, b.slot)
    assert P["reply"](a, launch, end) == {217}
    assert (a.time(launch), b.time(accept), b.time(answer), a.time(end)) == (214, 215, 217, 218)
    word = "".join("C" if x % 8 >= 3 else "D" for x in b.word[accept:answer+1])
    return word, "DC" in word


def check(rows):
    (one, first, left), (two, second, right) = rows
    assert len(set(left + right)) == 4 and len(left) == len(right) == 2
    assert first == second and len(bytes.fromhex(first)) == 32
    a, other = P["Reader"](one[0]), P["Reader"](two[0])
    assert (a.door, a.slot) == (other.door, other.slot)
    assert a.word[:204] == other.word[:204] and a.word[204] != other.word[204]
    assert a.credit[203] == other.credit[203] == 101
    assert a.stamps[:102] == other.stamps[:102]
    assert distinguish(one) == ("CCDDCD", True)
    assert distinguish(two) == ("CCCDDD", False)


def replay():
    sys.path.insert(0, str(HERE.parents[2]))
    from engine import Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    pr = run_path(str(HERE / "prefix_run.py"))
    record = run_path(str(HERE / "pair_acquire.py"))["record"]
    prepare = run_path(str(HERE / "gap_cones.py"))["prepare_region"]
    geometry = pr["R"]["sample"]["geometry"]
    dist = geometry["region"]["region"](61797, 120)
    cert = geometry["certificate"]()
    assert all(cert[h] < 144 or d == 120 for h, d in dist.items())
    rows, common = [], None
    for radius, reverse in ((118, False), (120, True)):
        template, index = prepare(86068, radius, dist)
        opening, index = pr["readers"](template.a, index)
        del template
        for extra in (0, 1):
            hand = opening.hand.copy()
            for v, steps in ((123637, 2), (123609, extra)):
                h = 2 * index[v // 2] + v % 2
                hand[h] = (int(hand[h]) + steps) % 3
            run = Settlement(replace(opening, hand=hand))
            run.advance(limit=106, reverse=reverse)
            assert not run.settled
            b = opening.bea
            pair = [record(run, 0, b), record(run, b, 0)]
            distinguish(pair)
            run.advance(reverse=reverse)
            assert run.settled
            prefix = list(islice(run.journal(0), 205))
            if common is None:
                common = prefix
            assert prefix == common and len(prefix) == 205
            digest = sha256(json.dumps(prefix, sort_keys=True).encode()).hexdigest()
            if not reverse:
                rows.append([pair, digest, []])
            assert rows[extra][:2] == [pair, digest]
            rows[extra][-1].append(run.fingerprint())
            del run
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    rows = replay()
    check(rows)
    raw = json.dumps(rows, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with FILE.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
