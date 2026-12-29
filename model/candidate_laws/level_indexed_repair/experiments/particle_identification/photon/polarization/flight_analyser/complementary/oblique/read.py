"""Recover the two-input votes, two-step command results and the held decision bound."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
DECODE = OLD["BASE"]["decode"]
PAIRS = (3, 12, 5, 10, 9, 6)  # Z+, Z-, X+, X-, Y+, Y-
MASKS = (1, 2, 4, 8, 14, 13, 11, 7)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def tree_payments(routes, selected):
    # Expected receipt on a shared edge contains every enrolled upstream mark.
    bindings = {}
    for i, route in enumerate(routes):
        if selected & (1 << i):
            for u, v in zip(route, route[1:]):
                bindings[u, v] = bindings.get((u, v), 0) | (1 << i)
    return Counter((u, v, mark) for (u, v), mark in bindings.items())


def inspect(level, shot, runs, native, layout):
    filename = "small.json.gz" if level == 1 else "books.json.gz"
    ring = load(OLD["STATIC"] / filename)["sites"]
    catch, witness = layout["routes"][0][1][-1], layout["witness"]
    path = [ring[i] for i in OLD["UPSTREAM"]["READ_PATHS"](filename)[0]["far/0"][shot]]
    motor, source = ring[6], ring[0]
    assert path[-1] == catch
    votes, catches, tickets = {}, {}, {}
    assert set(runs) == {f"{s}/{f}/{on}" for s, f, on in product(MASKS, PAIRS, (0, 1))}
    for s, f, on in product(MASKS, PAIRS, (0, 1)):
        r = runs[f"{s}/{f}/{on}"]
        whole = DECODE(r["books"], native["chart"])
        prior = DECODE(r["before"], native["chart"])
        for u, prefix in prior.items():
            assert whole[u][: len(prefix)] == prefix
        assert r["before"] == runs[f"{s}/3/{on}"]["before"]
        assert r["ready"] == runs[f"1/{f}/1"]["ready"]
        assert catch not in prior and witness not in prior
        assert sum(not e[0] for e in prior.get(source, ())) == on
        left, right = zip(*layout["routes"])
        expected = tree_payments(left, s) + tree_payments(right, f)
        ticks = len(r["retired"]) // 3
        assert len(r["retired"]) == 3 * ticks
        for j in range(ticks):
            batch = r["retired"][3 * j : 3 * j + 3]
            assert {v for v, c, d in batch} == {source, ring[12], ring[13]}
            for v, c, d in batch:
                e = whole[v][c + d - 1]
                assert e[:4] == (1, motor, s, c)
                expected[motor, v, s] += 1
        time = 0
        dates = []
        for e in whole[source]:
            if e[0] and e[1] == motor:
                time += 1
            if not e[0]:
                dates.append(time)
        assert dates == ([1, 4] if on else [])
        assert r["ready"] == [
            1,
            native["chart"][str(catch)][0].index(witness),
            bytes([whole[catch][0][-1]]).hex(),
        ]
        assert whole[catch][0][:4] == (1, right[0][-2], f, 1)
        if on:
            assert len(whole[catch]) == 3 and len(whole[witness]) == 1
            incident = whole[catch][1]
            assert incident[:4] == (1, path[-2], s, 2)
            observed = incident[2]
            reference = whole[catch][0][2]
            votes[s, f] = int(
                2 * (observed & reference).bit_count() > observed.bit_count()
            )
            catches[s, f] = incident[-1]
            for u, v in zip(path, path[1:]):
                expected[u, v, s] += 1
            forwarded = whole[witness][0]
            assert forwarded[:4] == (1, catch, s | f, 1)
            tickets[s, f] = forwarded[-1]
            expected[catch, witness, s | f] += 1
            if s.bit_count() == 1:
                idx = s.bit_length() - 1
                cols = [i for i in range(4) if f & (1 << i)]
                ref = "".join(map(str, cols))
                original = native["arms"][f"{idx}/{ref}/on"]
                assert (
                    r["before"] == original["beforeChoice"]
                    and r["books"] == original["books"]
                )
        else:
            assert ticks == 12 and len(whole[catch]) == 1 and witness not in whole
        observed_edges = Counter(
            (u, v, m)
            for u, events in whole.items()
            for side, v, m, _, _ in events
            if not side
        )
        assert observed_edges == expected
    for s in MASKS:
        assert all(
            votes[s, a] + votes[s, b] == 1 for a, b in zip(PAIRS[::2], PAIRS[1::2])
        )
    triples = {s: tuple(votes[s, f] for f in PAIRS[::2]) for s in MASKS}
    assert set(triples.values()) == set(product((0, 1), repeat=3))
    # Even the full downstream first ticket cannot implement this vote on the new menu.
    for f in PAIRS:
        assert any(
            tickets[a, f] == tickets[b, f] and votes[a, f] != votes[b, f]
            for a, b in product(MASKS, repeat=2)
        )
    return votes, catches


def held_check(votes, catches):
    pools = {f: [s for s in MASKS if votes[s, f]] for f in PAIRS}
    for f in PAIRS:
        assert len(pools[f]) == 4
        for g in PAIRS:
            yes = sum(votes[s, g] for s in pools[f])
            assert yes == (4 if f == g else 0 if f ^ g == 15 else 2)

    # Use the same late AB reference. Only the catcher's credit-2 science word enters this decoder.
    def midpoint(s):
        observed = catches[s, 3] >> 3
        calibrated = 5 if observed.bit_count() == 1 else 3
        return 2 * (observed & calibrated).bit_count() > observed.bit_count()

    hits = tuple(sum(midpoint(s) for s in pools[f]) for f in PAIRS)
    assert hits == (3, 1, 3, 1, 2, 2)
    # Extremes suffice for any stochastic common binary effect.
    for assignment in product((0, 1), repeat=8):
        yes = dict(zip(MASKS, assignment, strict=True))
        contrast = sum(
            sum(yes[s] for s in pools[f]) * sign
            for f, sign in ((3, 1), (12, -1), (5, 1), (10, -1))
        )
        assert abs(contrast) <= 4
    return hits


def check_commands(
    key, rows, doubled, votes, catch, next_catch, second_votes, issued, arrived
):
    commands = ("cycle", "complement", "half")
    assert set(doubled) == {f"{s}/{f}" for s, f in product(MASKS, PAIRS)}
    half, full = {}, {}
    assert set(rows) == {f"{s}/{c}/{f}" for s, c, f in product(MASKS, commands, PAIRS)}
    for command in commands:
        for s in MASKS:
            spun = []
            for f in PAIRS:
                receiver, credit, word, reissue = rows[f"{s}/{command}/{f}"]
                assert (receiver, credit, word >> 3) == (catch, 2, s)
                assert word == issued[s, 3]
                assert reissue == rows[f"{s}/{command}/3"][3]
                spun.append(second_votes[reissue, f])
                if command == "half":
                    half[s] = reissue
                    station, ordinal, word2, repeat = doubled[f"{s}/{f}"]
                    assert (station, ordinal, word2 >> 3) == (next_catch, 2, reissue)
                    assert word2 == arrived[reissue, f]
                    assert (
                        repeat
                        == rows[f"{reissue}/half/{f}"][3]
                        == rows[f"{s}/complement/{f}"][3]
                    )
                if command == "complement":
                    full[s] = reissue
            if command == "half":
                assert spun[4:] == [votes[s, 6], votes[s, 9]]
                continue
            assert spun[:4] == [votes[s, 10], votes[s, 5], votes[s, 3], votes[s, 12]]
            assert spun[4:] == (
                [votes[s, 6], votes[s, 9]]
                if command == "cycle"
                else [votes[s, 9], votes[s, 6]]
            )
    poles = [[s for s in MASKS if votes[s, f]] for f in PAIRS]
    assert [sum(second_votes[half[s], 5] for s in sector) for sector in poles] == [
        3,
        1,
        3,
        1,
        2,
        2,
    ]
    # Exhaustive independent count of square roots of the measured complete command.
    roots = 0
    for perm in permutations(MASKS):
        action = dict(zip(MASKS, perm, strict=True))
        if all(action[action[s]] == full[s] for s in MASKS):
            roots += 1
            assert all(second_votes[action[s], 9] == votes[s, 6] for s in MASKS)
    assert roots == 4
    # Optimal simultaneous transfer of both linear directions and circular handedness.
    # For each original input, any original output can agree on at most two intended bits.
    for s, out in product(MASKS[:4], repeat=2):
        ideal = (votes[s, 10], votes[s, 3], votes[s, 9])
        got = tuple(second_votes[out, f] for f in PAIRS[::2])
        assert sum(a == b for a, b in zip(ideal, got, strict=True)) <= 2
    print(
        f"{key}: both commanded linear cycles perfect; circular retention 0/8 and 8/8. All four exact half-steps reverse the circular signs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    data = load(HERE / "books.json.gz")
    layouts = json.loads((HERE.parent / "layouts.json").read_text())
    original = load(HERE.parent / "books.json.gz")
    keys = {f"{level}/{shot}" for level in (1, 202) for shot in (22, 152)}
    assert (
        set(data["commands"])
        == set(data["doubled"])
        == set(data["flights"])
        == set(layouts)
        == keys
    )
    votes, contacts = {}, {}
    for k in sorted(keys):
        result, catches = inspect(
            *map(int, k.split("/")), data["flights"][k], original[k], layouts[k]
        )
        votes[k], contacts[k] = result, catches
        hits = held_check(result, catches)
        print(k, "held midpoint:", *(str(Fraction(x, 4)) for x in hits))
    for k in sorted(keys):
        level, shot = k.split("/")
        other = level + ("/22" if shot == "152" else "/152")
        check_commands(
            k,
            data["commands"][k],
            data["doubled"][k],
            votes[k],
            layouts[k]["routes"][0][1][-1],
            layouts[other]["routes"][0][1][-1],
            votes[other],
            contacts[k],
            contacts[other],
        )
