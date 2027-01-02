"""A reverse prediction of the first different crossing, on opening 1520."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
KEYS = ("2/0", "2/3")
A = (
    (26, 45),
    (26, 47),
    (30, 47),
    (150, 193),
    (154, 197),
    (154, 193),
    (152, 195),
    (156, 199),
)
B = (*A[:3], (64, 93), (66, 95), (66, 45), (62, 91), (120, 159))


def check(environment):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    env = run_path(str(environment / "read.py"))
    load, library = env["load"], env["R"]
    geo = load(library["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): data for h, data in geo["sites"].items()}
    sink = geo["sink"]
    doors = {h: data["near"] for h, data in sites.items()}
    cuts = list(
        run_path(str(library["CUT"] / "shared/measure.py"))["rims"](sites, sink)
    )
    inside, rim = cuts[8]
    assert len(inside) == 145 and len(rim) == 57
    assert set(rim) == {(h, v) for h in inside for v in doors[h] if v not in inside}
    assert all(h in doors[v] for h, v in rim)
    arms = load(library["FRESH"] / "books.json.gz")["1520"]["arms"]
    paid = [
        {int(h): bytes.fromhex(w) for h, w in arms[k]["source"].items()} for k in KEYS
    ]
    assert all(
        paid[0].get(h, b"") == paid[1].get(h, b"") for h in sites if h not in inside
    )

    # Keep only the paid inputs, each recorded on its own local journal.
    def intake(book):
        balance = Counter()
        entries = Counter()
        exits = Counter()
        for h in inside:
            for w in book.get(h, b""):
                side = w & 7
                if side < 3:
                    balance[h] += 1
                    v = doors[h][side]
                    if v not in inside:
                        exits[h, v] += 1
                else:
                    balance[h] -= 1
                    v = sites[h]["priority"][side - 3]
                    if v not in inside:
                        entries[h] += 1
        assert all(n >= 0 for n in balance.values())
        return +balance, entries, exits

    (ga, ha, ea), (gb, hb, eb) = map(intake, paid)
    assert ga == Counter((0, 4)) and gb == Counter((3, 4))
    assert ha == hb and ha.total() == 13 and ea == eb and ea.total() == 15
    warm = {
        int(h): int(w, 16) & 7
        for h, w in load(environment.parent / "prior-1520.json.gz").items()
    }

    def exit_edge(phase, h):
        assert h in inside
        while h in inside:
            u = h
            phase[u] = (phase[u] + 1) % 3
            h = doors[u][phase[u]]
        return u, h

    def forest(phase):
        for u in inside:
            seen = set()
            while u in inside:
                assert u not in seen
                seen.add(u)
                u = doors[u][phase[u]]

    source = []
    for row in paid:
        phase = warm.copy()
        for h, words in row.items():
            for w in words:
                if w & 7 < 3:
                    phase[h] = (phase[h] + 1) % 3
                    assert phase[h] == w & 7
        forest(phase)
        source.append(phase)
    assert [h for h in sites if source[0][h] != source[1][h]] == [0]

    # Reverse the two admissions. The extra donor follows all common
    # inputs in independent copies of this auxiliary, stopped-at-cut test.
    common = warm.copy()
    prior = Counter(exit_edge(common, h) for h in (ha + (ga & gb)).elements())
    assert prior + Counter([exit_edge(common.copy(), 0)]) == ea
    for donor, final in zip((0, 3), source, strict=True):
        test = common.copy()
        assert exit_edge(test, donor) == (66, 45)
        assert all(test[h] == final[h] for h in inside)

    # The case with the fixed donor at 3. Predict the entire first-entry
    # response from the earlier books, before reading any later native trip.
    same_donor = ("1/3", "2/3")
    left, right = [
        {int(h): bytes.fromhex(w) for h, w in arms[k]["source"].items()}
        for k in same_donor
    ]
    assert all(left.get(h, b"") == right.get(h, b"") for h in sites if h not in inside)
    (left_g, left_h, left_e), (right_g, right_h, right_e) = map(intake, (left, right))
    assert left_g == Counter([3, 9]) and right_g == Counter([3, 4])
    assert (
        left_h
        == right_h
        == Counter([66, 152, 156, 158, 160, 160, 162, 162, 164, 178, 178, 182, 182])
    )
    assert left_e == right_e
    base = warm.copy()
    outcomes = Counter(exit_edge(base, h) for h in [3, *left_h.elements()])
    phases = []
    for row, d in zip((left, right), (9, 4), strict=True):
        test = base.copy()
        assert exit_edge(test, d) == (66, 45)
        for h in inside:
            assert test[h] == (warm[h] + sum(w & 7 < 3 for w in row.get(h, b""))) % 3
        forest(test)
        phases.append(test)
    assert outcomes + Counter([(66, 45)]) == left_e
    recipients = {h for h, _ in rim}
    assert len(recipients) == 35
    first = {}
    eligible = []
    for h in recipients:
        probe = base.copy()
        sigma = exit_edge(probe, h)
        if sigma != (66, 45):
            first[h] = (sigma, sigma)
        else:
            eligible.append(h)
            first[h] = tuple(exit_edge(probe.copy(), d) for d in (9, 4))
    assert eligible == [66] and first[66] == ((64, 93), (26, 45))
    assert {(h, v) for h, v in rim if h in eligible} == {(66, 45), (66, 95)}
    # Separately check the theorem on both prepared cuts at each entrance.
    for h in recipients:
        assert first[h] == tuple(exit_edge(r.copy(), h) for r in phases)
    # Use only shared exterior issue positions to forecast which
    # launches enter, and the first contacts on those that do.
    outer = {
        h: (warm[h] + sum(w & 7 < 3 for w in left.get(h, b""))) % 3
        for h in sites
        if h not in inside
    }

    def enter(start):
        state = outer.copy()
        u = start
        while u != sink:
            state[u] = (state[u] + 1) % 3
            v = doors[u][state[u]]
            if v in inside:
                return u, v
            u = v
        return None

    forecast = {v: enter(v) for v in {v for _, v in rim}}
    assert len(forecast) == 40
    assert sum(t is not None for t in forecast.values()) == 35
    assert [v for v, t in forecast.items() if t is not None and t[1] in eligible] == [
        95
    ]
    native = load(environment / "all.json.gz")["1520"]
    hits = []
    first_entries = 0
    for start in sorted({v for h, v in rim}):
        trips = []
        for k in same_donor:
            path = library["R"]["trace"](native[k][str(start)], start, sites, sink)
            entry = next(((u, v) for u, v, _ in path if v in inside), None)
            first_out = next(((u, v) for u, v, _ in path if (u, v) in rim), None)
            assert (entry is None) == (first_out is None)
            trips.append((entry, first_out))
        (i1, o1), (i2, o2) = trips
        assert i1 == i2 == forecast[start]
        if i1 is not None:
            first_entries += 1
            assert first[i1[1]] == (o1, o2)
            if o1 != o2:
                hits.append((start, i1))
    assert hits == [(95, (95, 66))] and first_entries == 35
    print("40 starts", first_entries, "entries", hits)

    def trace(key, phase):
        path = library["R"]["trace"](native[key]["159"], 159, sites, sink)
        state = phase.copy()
        for u, v, w in path:
            state[u] = (state[u] + 1) % 3
            assert w & 7 == state[u] and doors[u][state[u]] == v
        return [(u, v) for u, v, _ in path]

    a = trace(KEYS[0], source[0])
    previous = []
    for v, h in a:
        if (h, v) not in rim:
            continue
        exit_edge(common, h)
        pred = tuple(exit_edge(common.copy(), i) for i in (0, 3))
        previous.append(pred)
        if pred[0] != pred[1]:
            break

    b = trace(KEYS[1], source[1])
    traces = [a, b]
    assert len(previous) == 4
    for index, (x, y) in enumerate(previous, 1):
        assert Counter(A[:index]) + Counter([y]) == Counter(B[:index]) + Counter([x])
    assert previous[-1] == (A[3], B[3])
    assert (len(a), len(b)) == (484, 875)
    assert a[:223] == b[:223] and (a[223], b[223]) == ((0, 5), (0, 3))
    ins = [[e for e in path if e[::-1] in rim] for path in traces]
    outs = [tuple(e for e in path if e in rim) for path in traces]
    assert outs == [A, B] and ins[0][:4] == ins[1][:4] == [
        (45, 26),
        (45, 66),
        (47, 30),
        (47, 26),
    ]
    assert ins[0][4] != ins[1][4] and (Counter(A) - Counter(B)).total() == 5
    # These are stopped-at-cut calculations. They are not additional
    # native whole-sphere flights. The proof covers any order of a sweep.
    for pair, reverse, expected in (
        (source, False, 11),
        (source, True, 0),
        (phases, False, 0),
        (phases, True, 10),
    ):
        sweep = []
        for initial in pair:
            state = initial.copy()
            outputs = [exit_edge(state, h) for h, _ in sorted(rim, reverse=reverse)]
            assert Counter(outputs) == Counter(rim) and state == initial
            sweep.append(outputs)
        x, y = sweep
        assert sum(u != v for u, v in zip(x, y, strict=True)) == expected
        assert max((Counter(x[:m]) - Counter(y[:m])).total() for m in range(58)) == int(
            expected > 0
        )
    print(
        "Fourth exit",
        previous[-1],
        "matched-prefix difference 1, whole flight 5, complete sweep 0",
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--environment", type=Path, default=HERE.parent)
    check(parser.parse_args().environment)
