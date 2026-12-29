"""Two independent readers of the short return experiment and the control."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
run = run_path(str(HERE / "reserve_run.py"))
live, lab = run["live"], run["lab"]
near, q, eligible = lab["near"], lab["q"], lab["inside"]
sites, relays = lab["sites"], lab["relays"]
DIGEST = "5f2c7b55ebafce474653845a903fe34930500b7499a41098bb8ca581017669cb"


def instrument():
    matched, guards = run["design"]()
    assert len(matched) == len(eligible) == 33 and set(matched.values()) == set(eligible)
    assert len(guards) == 26 and not set(guards) & sites
    for v in relays | set(guards):
        assert len(set(near(v))) == 3
        assert all(not live["grid"]["drains"](202, u) and v in near(u) for u in near(v))
    for v, u in matched.items():
        doors = near(v)
        k = doors.index(u)
        assert doors[(k + 1) % 3] in q
        guard = doors[(k + 2) % 3]
        assert guard in guards and (near(guard).index(v) - guards[guard]) % 3 < 2
    return set(matched)


def senders(books):
    """Stop after at most eight entries per station."""
    assert books.keys() == set(eligible)
    gaps, high = set(), set()
    for u, words in books.items():
        prefix = words[:8]
        first = next(i for i, x in enumerate(prefix) if x >= 3)
        assert first in (2, 3)
        if first == 2:
            gaps.add((u, near(u)[(prefix[0] + 2) % 3]))
        net = 0
        for op in prefix:
            net += 1 if op < 3 else -1
            if net == 4:
                high.add(u)
                break
    return gaps, high


def listeners(books, empty):
    """Stop at the first issue following the second opportunity to receive."""
    assert books.keys() == relays
    gaps, paid = set(), Counter()
    for v, words in books.items():
        payers = sorted(near(v))
        first = next(i for i, x in enumerate(words) if x < 3)
        assert first in (2, 3)
        got = {payers[x - 3] for x in words[:first]}
        gaps.update((u, v) for u in payers if u in q and u not in got)
        start = first + (first - 1 if v in empty else 3)
        assert all(x < 3 for x in words[first:start])
        stop = next(i for i in range(start, len(words)) if words[i] < 3)
        assert stop < 10 and (v not in empty or stop > start)
        paid.update(payers[x - 3] for x in words[start:stop])
    assert all(paid[u] in (2, 3) for u in eligible)
    return gaps, {u for u in eligible if paid[u] == 3}


def forecast(source, recipients, observers):
    """Given the first issues and the certificate for the reserve, predict W."""
    assert source.keys() == q.keys()
    answers = {}
    for w, v in observers.items():
        first = second = 0
        for u in set(near(v)) & q.keys():
            paid = source[u]
            first += near(u).index(v) in paid
            second += any(near(u)[(paid[0] + len(paid) + i) % 3] == v
                          for i in range(2 + (u in recipients)))
        answers[w] = first == 2, first == 1 or second == 2
    return answers


def exterior(books, observers):
    """Each W reads the matched relay's presence at its first two intakes."""
    assert books.keys() == observers.keys()
    readings = {}
    for w, v in observers.items():
        words = books[w]
        slot = sorted(near(w)).index(v) + 3
        i = 3
        assert all(x < 3 for x in words[:i])
        pair = []
        for _ in range(2):
            end = next(j for j in range(i, len(words)) if words[j] < 3)
            assert end - i in (2, 3)
            pair.append(slot in words[i:end])
            i = end + (end - i)
        readings[w] = tuple(pair)
    return readings


def confirm():
    reporters = run["witnesses"]()
    assert len(reporters) == 19 and not reporters.keys() & sites
    raw = gzip.decompress(run["SECOND"].read_bytes())
    assert sha256(raw).hexdigest() == "8d4bdcb8f77109d7956365d042def945ddfff32b4a2b74cdf43d694f93b8233f"
    data = json.loads(raw)
    answers = Counter()
    failures, observations = [], {}
    for seed in run["held"]:
        for u, v in run["challenges"]():
            row = data[str(seed)]["traces"][f"1/{u}/{v}"]
            keys = sorted(sites | reporters.keys())
            books = {s: bytes.fromhex(w) for s, w in zip(keys, row, strict=True)}
            first = {s: words[:next(i for i, x in enumerate(words) if x >= 3)]
                     for s, words in books.items() if s in q}
            gap, gain = senders({s: books[s][:8] for s in eligible})
            assert gain == ({v} if v else set()) and {h for h, _ in gap} == ({u} if u else set())
            predicted = forecast(first, gain, reporters)
            control = forecast(first, set(), reporters)
            actual = exterior({s: books[s] for s in reporters}, reporters)
            assert predicted == actual
            answers.update(actual.values())
            observations[seed, u, v] = actual
            failures.extend((seed, u, v, w) for w in actual if control[w] != actual[w])
    # Did the actual payment change with the donor held fixed?
    matched = 0
    for seed, u, v, w in failures:
        comparisons = [row[w] for (s, donor, dest), row in observations.items()
                       if (s, donor) == (seed, u) and dest != v]
        assert observations[seed, u, v][w] == (True, True)
        if comparisons:
            assert len(comparisons) == 31 and set(comparisons) == {(True, False)}
            matched += 1
    assert (len(failures), matched) == (13, 12)
    assert answers == {(True, True): 593, (True, False): 635, (False, True): 64}
    return answers, matched


def audit():
    empty = instrument()
    raw = gzip.decompress(run["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    scores = Counter()
    for seed in run["seeds"]:
        rows = data[str(seed)]["traces"]
        assert len(rows) == 1065
        for active in (False, True):
            seen = set()
            for u, v in run["menu"](active):
                labels = rows[f"{int(active)}/{u}/{v}"]
                books = {s: bytes.fromhex(w) for s, w in zip(sorted(sites), labels, strict=True)}
                assert all(all(x < 6 for x in w) for w in books.values())
                a = {s: books[s][:8] for s in eligible}
                b = {s: books[s][:10] for s in relays}
                lost, gain = senders(a)
                assert {h for h, _ in lost} == ({u} if u else set())
                if active:
                    assert (lost, gain) == listeners(b, empty)
                    assert gain == ({v} if v else set())
                    if u:
                        scores[(q[v] - q[u]) % 3] += 1
                        seen.add((u, v))
                else:
                    assert not gain
                    # At a fixed donor, all recipient choices have identical books.
                    if u in live["alternatives"]:
                        assert labels == rows[f"0/{u}/{live['alternatives'][u]}"]
            if active:
                assert len(seen) == 33 * 32
    assert scores == {0: 1548, 1: 810, 2: 810}
    return scores


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(audit())
    print(confirm())
