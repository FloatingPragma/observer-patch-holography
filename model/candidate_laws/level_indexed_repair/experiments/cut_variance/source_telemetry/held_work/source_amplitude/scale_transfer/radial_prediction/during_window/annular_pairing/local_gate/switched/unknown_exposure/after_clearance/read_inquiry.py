"""Match every paid edge in the clock inquiry and predict the marks that 0 receives."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from inquiry import ROUTE  # noqa: E402


def load(file):
    with gzip.open(HERE / file, "rt") as stream:
        return json.load(stream)


def follow(row, cold, old, start, muted):
    words = {int(h): deque(bytes.fromhex(word)) for h, word in row["words"].items()}
    current = start
    observed = []
    chain = iter(row["hops"])
    for index, (home, peer) in enumerate(zip(ROUTE, ROUTE[1:])):
        if muted and index == len(ROUTE) // 2:
            continue
        payer, door, ordinal, destination, arrival = next(chain)
        assert (payer, destination) == (home, peer) and ordinal > 0 and arrival > 0
        sides = []
        for _ in range(3):
            w = words[home].popleft()
            s = w & 7
            assert s < 3
            sides.append(s)
            target = cold[home]["near"][s]
            if target not in cold:
                continue
            reply = words[target].popleft()
            slot = (reply & 7) - 3
            assert (
                0 <= slot < 3
                and cold[target]["priority"][slot] == home
                and reply >> 3 == w >> 3
            )
            old[target] = max(old[home], old[target])
            if target == 0:
                current += 1
                observed.append([current, old[0]])
                if home == ROUTE[-2]:
                    assert current == arrival
        assert sides == [(sides[0] + j) % 3 for j in range(3)]
        assert cold[home]["near"][door] == peer
    assert all(not tape for tape in words.values()) and next(chain, None) is None
    assert observed == row["dates"]
    return observed


def check():
    tables = load("mark-map.json.gz")
    clocks = load("clocks.json.gz")
    calls = load("inquiry.json.gz")
    cases = run_path(str(HERE.parent / "cases.py"))["cases"]
    _, cold, *_ = next(row for row in cases() if row[0].startswith("1505/"))
    assert 43 not in ROUTE and len(set(ROUTE)) == len(ROUTE) == 66
    responses = {}
    for key, trials in calls.items():
        seed, mask, arm = key.split("/")
        tab = tables[seed + "/" + mask]
        old = [k for _, k in tab["known"]]
        for h, _, k in tab["changes"][arm]:
            old[h] = k
        start = clocks[key]["flights"][0]["frames"]["0"]["startCredit"]
        responses[key] = {
            instrument: follow(row, cold, old.copy(), start, instrument == "skip")
            for instrument, row in trials.items()
        }
    changed = Counter()
    for m in range(16):
        left, right = (responses[f"1505/{m}/{arm}"] for arm in ("balanced", "opposed"))
        for instrument in ("full", "skip"):
            delta = left[instrument] != right[instrument]
            assert delta == (m == 14 and instrument == "full")
            changed[instrument] += delta
    assert len(calls) == 32
    for key in ("1505/14/balanced", "1505/14/opposed"):
        print(key, responses[key])
    print("Distinct mark readings among 16 pairs:", dict(changed))
    return responses


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    check()
