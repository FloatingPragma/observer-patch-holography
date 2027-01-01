"""Test how many units can arrive together without spoiling the cleared books."""

from collections import Counter, deque
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "exits.py"))
SITES = E["SITES"]
PREFIX = [7, 65, 0, 0, 7, 0, 0, 33, 0, 0, 0]
DIGEST = "9757f885021f720f149501a7e970a67c0067b9e6008e86858bdc955ca7971b95"


def program():
    seq = E["D"]["PLAN"]["cycle"](E["M"], E["V"]["OPENINGS"], PREFIX, [1]*4)
    assert len(seq) == 216 and seq[:11] == PREFIX
    return seq


def acquire():
    bank = run_path(str(E["EX"] / "acquire.py"))["BANK"]
    base, panel = bank["BASE"], E["F"]["PANEL"]
    lab = base["LAB"]
    sites = list(SITES)
    seq = program()

    def run(arm, reverse):
        bare = base["make_opening"](2026, True, panel)
        hand = bare.a.hand.copy()
        hand[sites] = 0
        origin = lab["Settlement"](replace(bare.a, hand=hand)).advance()
        warm = lab["reserve"](origin, bank["F"]["WARM"])
        for u in bank["F"]["WARM"]:
            lab["advance_reserved"](warm, [u], reverse=reverse)
        assert list(warm.hand[sites]) == [0]*4 and warm.settled
        trial = lab["reserve"](warm, seq)

        def give(u, n=1, limit=-1):
            lab["advance_reserved"](trial, {u: n}, limit=limit, reverse=reverse)

        if arm == "preload":
            lab["advance_reserved"](trial, {u: 54 for u in sites}, reverse=reverse)
        else:
            if arm == "seven":
                give(7)
                # Stop just after 65 pays the hub.
                give(65, 1, 1+int(trial.progress[0] % 2 == 0))
                assert trial.stock[0] == 2
                give(0, 7, 1)
                assert trial.stock[0] == 6
                give(7, 1, 2)
                give(33)
                assert trial.settled
            for u in (seq[11:] if arm == "seven" else seq):
                give(u)
                assert trial.settled
        assert trial.settled and not trial.remaining
        return dict(
            books=[bytes(trial.words(u)).hex() for u in sites],
            marks=[trial.front[i, :trial.credit[u]].tolist() for i, u in enumerate((0, 7))],
            doors=trial.hand[sites].tolist(),
            funding=sorted([int(u), int(j), *map(int, xs)]
                           for (u, j), xs in trial.funding_log.items()),
        )
    data = [{arm: run(arm, r) for arm in ("ordinary", "seven", "preload")}
            for r in (False, True)]
    assert data[0] == data[1]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def proof():
    # For a full visit all leaves receive one unit. Normalize each
    # leaf's doors to first collector, second collector, return.
    # Only the last leaf can issue its return as the first response.
    queue = deque((s, 0) for s in product(range(3), repeat=3))
    lengths = set()
    while queue:
        s, step = queue.popleft()
        lengths.add(step)
        assert step < 4
        if 2 in s[:2]:
            continue
        for outs in product(range(1, 4), repeat=3):
            if sum(a+b >= 3 for a, b in zip(s, outs)) <= 1:
                queue.append((tuple((a+b) % 3 for a, b in zip(s, outs)), step+1))
    assert lengths == {0, 1, 2, 3}
    # At an initial recurrent opening the leaf just before the hub's
    # next door cannot be on its first collector door.
    doors = E["F"]["PANEL"]["doors"]
    for s in E["V"]["OPENINGS"]:
        c = doors["0"][(s[0]-1) % 3]
        first = (doors[str(c)].index(0)+1) % 3
        assert s[SITES.index(c)] != first


def verify():
    proof()
    path = HERE / "admission.json.gz"
    if sys.argv[1:]:
        raw = acquire()
        print(sha256(raw).hexdigest(), flush=True)
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert raw == decompress(path.read_bytes())
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data, reverse = json.loads(raw)
    assert data == reverse
    ordinary, seven = data["ordinary"], data["seven"]
    for k in ("books", "marks", "doors"):
        assert ordinary[k] == seven[k]
    assert [0, 7, 7] in seven["funding"] and [0, 7, 7] not in ordinary["funding"]
    reader = E["A"]["P"]["PASS"]
    r = reader["LOC"]["R"]
    warm = r["book"](r["WARM"])["books"]
    expected = r["book"](r["WARM"] + tuple(SITES.index(u) for u in program()))
    assert expected["books"] == ordinary["books"] and expected["funding"] == ordinary["funding"]

    def suffix(arm):
        words = []
        for prefix, full in zip(warm, arm["books"], strict=True):
            assert full.startswith(prefix)
            words.append(full[len(prefix):])
        counts = [sum(c >= 3 for c in bytes.fromhex(word)) for word in words]
        assert counts == [108, 54, 54, 54]
        assert [len(w)//2-rx for w, rx in zip(words, counts)] == [162, 108, 108, 108]
        return words

    books = suffix(seven)
    assert Counter(reader["read_paths"](E["F"]["PANEL"], books).values()) == E["Q"]
    tape = bytes.fromhex(suffix(data["preload"])[0])
    assert sum(a >= 3 and b >= 3 for a, b in zip(tape, tape[1:])) == 62
    print("Seven units together preserve the four books. Single preload has 62 receipt pairs.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--acquire"]):
        raise SystemExit("Enable assertions. --record writes only a missing archive.")
    verify()
