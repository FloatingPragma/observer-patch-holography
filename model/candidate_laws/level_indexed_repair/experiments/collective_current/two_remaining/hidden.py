"""What can neighbouring observers infer when all ten interior books are sealed?"""

from collections import Counter, defaultdict
import gzip
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "align.py"))
meter = reader["meter"]
CENTRE = 123608


def chart():
    near = {}
    rings = [{CENTRE}]
    for _ in range(5):
        for u in rings[-1]:
            near[u] = meter["neighbours"](202, u)
        rings.append({v for u in rings[-1] for v in near[u] if v >= 0 and v not in near})
    hidden = set.union(*rings[:3])
    rim = rings[3]
    assert len(hidden) == 10 and len(rim) == 9
    assert all(-1 not in near[u] for u in hidden | rim)
    return near, hidden, rim, set.union(*rings[3:])


class Unplaced(ValueError):
    """An arrival cannot yet be aligned using only outside books."""


def inputs(public, near, hidden, rim):
    """Place arrivals at the rim from farther out without the interior records."""
    perimeter = {u: meter["neighbours"](202, u) for u in public}
    times, _, _ = reader["align"](perimeter, public)
    outside = defaultdict(list)
    first = {}
    for u in rim:
        first[u] = next(v for v in public[u] if v < 3)
        order = sorted(near[u])
        for k, rank in zip(public[u], times[u], strict=True):
            if k >= 3 and order[k - 3] not in hidden:
                if rank is None:
                    raise Unplaced("An exterior input was not placed")
                outside[rank].append((order[k - 3], u))
    return first, outside


def solve(public, stop):
    near, hidden, rim, panel = chart()
    assert public.keys() == panel and stop % 2 == 0
    assert all(max(word) <= 5 for word in public.values())
    first, outside = inputs(public, near, hidden, rim)
    even = sorted(u for u in hidden if not u % 2)
    odd = sorted(hidden - set(even))
    assert len(even) == 7 and len(odd) == 3
    slots = {u: {v: i + 3 for i, v in enumerate(sorted(near[u]))} for u in rim}
    checks = Counter()

    def visit(t, choices, available, sent, history):
        # The last three emitting groups cannot depend on a new payment
        # from outside: seven even stations, three odd, then the centre.
        if t > stop + 3:
            yield choices, history
            return
        senders = even if t % 2 else odd
        if t == stop + 3:
            senders = [CENTRE]
        if t <= stop and not t % 2:
            senders = sorted(rim) + odd
        sizes = {u: min(3, available[u] - sent[u]) for u in senders}
        assert min(sizes.values()) >= 0
        # A full rotation sends the same three tickets whatever the first side.
        split = [u for u in senders if 0 < sizes[u] < 3 and u not in choices]
        for turns in product(range(3), repeat=len(split)):
            trial = choices | dict(zip(split, turns, strict=True))
            arriving = defaultdict(list)
            for u, v in outside.get(t, ()):
                arriving[v].append(u)
            paid = {}
            for u, n in sizes.items():
                hand = (trial.get(u, 0) + sent[u]) % 3
                doors = near[u]
                payees = tuple(doors[(hand + i) % 3] for i in range(n))
                paid[u] = tuple(sorted(payees))
                for v in payees:
                    if v in hidden or v in rim:
                        arriving[v].append(u)

            if t <= stop:
                # The prefix length follows from receipts and issues.
                fits = True
                for u in rim:
                    at = available[u] - 3 + sent[u]
                    if t % 2:
                        word = bytes(slots[u][v] for v in sorted(arriving.get(u, ())))
                    else:
                        word = bytes((trial[u] + sent[u] + k) % 3 for k in range(sizes[u]))
                    if not public[u].startswith(word, at) or (
                        t == stop and at + len(word) != len(public[u])
                    ):
                        fits = False
                        break
                if not fits:
                    checks["excluded"] += 3 ** (len(hidden) + len(rim) - len(trial))
                    continue
            next_available = available.copy()
            for v, contacts in arriving.items():
                next_available[v] += len(contacts)
            next_sent = sent.copy()
            for u, n in sizes.items():
                next_sent[u] += n
            yield from visit(t + 1, trial, next_available, next_sent, history + [paid])

    active = hidden | rim
    solutions = list(visit(1, first, dict.fromkeys(active, 3), dict.fromkeys(active, 0), []))
    checks["kept"] = sum(3 ** (len(active) - len(c)) for c, _ in solutions)
    assert checks["kept"] and checks.total() == 3 ** len(hidden)
    return solutions, checks


def public_prefix(pages, panel, stop):
    """Truncate the archived comparison steps before the reader is called."""
    words = {}
    for u in panel:
        word, advances = pages[str(u)]
        trim = 2 * sum(map(int, advances[stop - 56:]))
        words[u] = bytes.fromhex(word[:len(word) - trim])
    return words


def answer(pages, stop):
    _, _, _, panel = chart()
    return solve(public_prefix(pages, panel, stop), stop)


def truth(pages, near, hidden):
    """Open the held books only for scoring."""
    orders, actual = {}, defaultdict(dict)
    for u in hidden:
        raw, lengths = pages[str(u)]
        word = bytes.fromhex(raw)
        orders[u] = next(k for k in word if k < 3)
        at = len(word) - sum(map(int, lengths))
        for t, n in enumerate(map(int, lengths), 57):
            if t % 2 != u % 2:
                actual[t][u] = tuple(sorted(near[u][k] for k in word[at:at + n]))
            at += n
    return orders, actual


def verify_arrivals(pages, near, hidden, rim, stop, observed, options, tally):
    """Independently check the receivers, including every future absence."""
    positions = {}
    received = defaultdict(dict)
    for u in hidden | rim:
        word, advances = pages[str(u)]
        order = sorted(near[u])
        raw = bytes.fromhex(word)
        start = len(raw) - sum(map(int, advances))
        for t, n in enumerate(map(int, advances), 57):
            if t % 2 == u % 2:
                assert all(k >= 3 for k in raw[start:start + n])
                received[t][u] = tuple(order[k - 3] for k in raw[start:start + n])
            start += n
        positions[u] = 0

    for t, payments in enumerate(observed, 1):
        if t > 100:
            break
        incoming = defaultdict(list)
        for u, payees in payments.items():
            if u in hidden and t > stop:
                for v in near[u]:
                    assert (v in payees) == (u in received[t][v])
            for v in payees:
                if v in hidden:
                    incoming[v].append(u)
        # Through the cut and on the next step all ten stations have
        # complete inputs. On the following step only the centre does.
        if t <= stop + 2:
            for v in hidden:
                if v % 2 != t % 2 or (t == stop + 2 and v != CENTRE):
                    continue
                actual = tuple(sorted(incoming[v]))
                if t <= stop:
                    positions[v] += len(actual)
                if t > 56:
                    assert actual == received[t][v]
                if t > stop:
                    tally["future_intakes"] += 1
                    if all(len({v in sent for sent in options[t, s]}) == 1 for s in near[v]):
                        tally["fixed_intakes"] += 1
                        tally["short_intakes"] += int(len(actual) < 3)
    for u in hidden:
        word, lengths = pages[str(u)]
        end = len(word) // 2 - sum(map(int, lengths[stop - 56:]))
        assert positions[u] == sum(k >= 3 for k in bytes.fromhex(word)[:end])

def score(pages, stop, solutions):
    near, hidden, rim, _ = chart()
    options = defaultdict(set)
    for _, history in solutions:
        for t, payments in enumerate(history, 1):
            for u, destinations in payments.items():
                if u in hidden:
                    options[t, u].add(destinations)

    first, actual = truth(pages, near, hidden)
    matching = [h for c, h in solutions if all(c.get(u, first[u]) == first[u] for u in hidden)]
    observed, = matching
    tally = Counter()
    for (t, u), recipients in options.items():
        if t <= stop:
            tally["earlier"] += 1
            tally["ambiguous"] += int(len(recipients) > 1)
        if 56 < t <= 100:
            assert observed[t - 1][u] == actual[t][u]
        if stop < t <= 100:
            tally["tests"] += 1
            full = len(actual[t][u]) == 3
            tally["all_three"] += int(full)
            if len(recipients) == 1:
                assert actual[t][u] in recipients
                tally["unique"] += 1
                tally["short"] += int(not full)
                tally["advance_" + str(t - stop)] += 1
            else:
                tally["ties"] += 1
    # Given the same exterior opening, equal crossing sets at every
    # visit suffice for identical outside payment books on this domain.
    # This also checks that inferred ties survive the comparison cuts.
    for t in range(1, stop + 1, 2):
        for u in hidden:
            if u % 2 == 0:
                assert len({tuple(v for v in payees if v in rim)
                            for payees in options[t, u]}) == 1
    verify_arrivals(pages, near, hidden, rim, stop, observed, options, tally)
    return options, tally


def distinguish(solutions, stop, hidden):
    """Sets of first reports distinguishing alternatives with different forecasts."""
    for (a, left), (b, right) in combinations(solutions, 2):
        if left[stop:] == right[stop:]:
            continue
        # A direction never consulted on one branch can match any
        # value on the other. Only conflicting assigned readings count.
        separate = frozenset(u for u in hidden if u in a and u in b and a[u] != b[u])
        assert separate
        yield separate


def necessary(conflicts):
    required = {u for row in conflicts if len(row) == 1 for u in row}
    # For these samples the singletons already cover every conflict.
    assert all(required.intersection(row) for row in conflicts)
    return tuple(sorted(required))


def with_reports(public, stop, solutions):
    """Report only the first paid side at each additional station."""
    admitted = [history for choices, history in solutions
                if all(choices.get(u, k) == k for u, k in public.items())]
    assert admitted and all(h[stop:] == admitted[0][stop:] for h in admitted)
    return admitted[0][stop:]

def report(fresh):
    if fresh:
        lab = run_path(str(HERE / "hidden_run.py"))
        trials = json.loads(gzip.decompress(lab["FILE"].read_bytes()))
        assert [row[0] for row in trials] == list(lab["SEEDS"])
        data = ((seed, pages) for seed, _, _, pages in trials)
    else:
        raw = json.loads(gzip.decompress(meter["sample"]["FILE"].read_bytes()))
        data = ((seed, pages) for level, seed, _, pages in raw if level == 202)
    summary = Counter()
    observations = {}
    conflicts = set()
    near, hidden, _, _ = chart()
    for seed, pages in data:
        for stop in ((76, 80) if fresh else (76, 80, 100)):
            try:
                solutions, checks = answer(pages, stop)
            except Unplaced:
                summary["unplaced"] += 1
                observations[seed, stop] = None
                continue
            options, tally = score(pages, stop, solutions)
            if stop < 100:
                assert tally["tests"] == 11
                summary.update(tally)
                conflicts.update(distinguish(solutions, stop, hidden))
                needed = (123597, 123608, 123612, 123615, 129330)
                first = {u: next(k for k in bytes.fromhex(pages[str(u)][0]) if k < 3)
                         for u in needed}
                fixed = with_reports(first, stop, solutions)
                actual = truth(pages, near, hidden)[1]
                for t, payments in enumerate(fixed, stop + 1):
                    assert all(actual[t][u] == paid for u, paid in payments.items())
            observations[seed, stop] = checks["kept"], tally["unique"], tally["short"], tally["ambiguous"]
            if not fresh and seed == 86103:
                if stop == 76:
                    assert options[77, 123598] == {(123593,)}
                    assert options[78, 123597] == {(123608, 129330)}
                if stop == 80:
                    assert options[81, 123598] == {(123593, 123595)}
                    assert options[81, 123608] == {(123587, 123615)}
                    assert options[81, 129330] == {(123597, 129335, 129341)}
                    assert options[82, 123597] == {(123598,)}
    return summary, observations, necessary(conflicts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for fresh in (False, True):
        print(report(fresh))
