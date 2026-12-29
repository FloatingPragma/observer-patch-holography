"""Read two independently selected stars at the same observer, with paid local framing."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COLD = run_path(str(HERE / "star_read.py"))
load, peers, inbound = (COLD[k] for k in ("load", "peers", "inbound"))
C, T, Z, N, B, P, K = (COLD[k] for k in ("U", "S", "Z", "N", "B", "P", "K"))
D, W = 32676894, 32676868
STAR = (N, Z, D, W)
H = dict(zip(STAR, (3, 1, -1, 3), strict=True))
CYCLE = (Z, Z, D, W)


def potential(u, n, k):
    return H[u] * n + sum(H[u] - H.get(v, 0) for v in peers(u)[:k])


@cache
def structure():
    """Enumerate every full hand configuration and both fixed reader programmes."""
    assert set(peers(N)) == set(STAR) - {N}
    assert all(set(peers(u)) & set(STAR) == {N} for u in STAR[1:])
    assert set(peers(P)) & set(STAR) == {Z} and set(peers(K)).isdisjoint(STAR)
    char = COLD["BASE"]["BASE"]["BASE"]["CHARGE"]
    q, offsets = char["calibrate"](load(HERE.parents[2] / "charge/books.json.gz"))
    for u in STAR:
        assert H[u] % 3 == q.get(u, 0)
        assert (3 * H[u] - sum(H.get(v, 0) for v in peers(u))) % 6 == 0
        for k, v in enumerate(peers(u)):
            assert potential(u, 0, k) % 3 == offsets.get(u, (0, 0, 0))[k]
            assert (
                potential(u, 1, (k + 1) % 3) - potential(u, 2, k) + H.get(v, 0)
            ) % 6 == 0
    assert sum(H.values()) == 6 and sum(H[u] for u in CYCLE) % 6 == 4
    all_h = list(product(range(3), repeat=4))
    values = {
        s: sum(potential(u, 1, k) for u, k in zip(STAR, s, strict=True)) % 6
        for s in all_h
    }

    def step(s, source):
        doors = list(s)
        u = source
        while u in H:
            i = STAR.index(u)
            v = peers(u)[doors[i]]
            doors[i] = (doors[i] + 1) % 3
            u = v
        new = tuple(doors)
        assert (values[new] - values[s]) % 6 == H[source] % 6
        return new, int(u == P)

    trans = {(s, u): step(s, u) for s in all_h for u in (Z, D, W)}

    def families(program):
        by_word = defaultdict(set)
        for initial in all_h:
            current = initial
            bits = []
            for _ in range(54):
                for u in program:
                    current, bit = trans[current, u]
                    bits.append(bit)
            length = 18 * len(program)
            first, second = tuple(bits[length : 2 * length]), tuple(bits[2 * length :])
            assert first == second
            by_word[first].add(values[initial])
        return by_word

    weak = families((Z,))
    assert Counter(map(len, weak.values())) == {1: 18, 2: 18}
    strong = families(CYCLE)
    assert len(all_h) == 81 and len(strong) == 54
    assert all(len(v) == 1 and sum(w) == 16 for w, v in strong.items())
    table = {word: next(iter(v)) for word, v in strong.items()}
    assert set(table.values()) == set(range(6))
    # From the fixed post-warm start, the first 35 bits already identify F.
    for width, expected in ((34, False), (35, True)):
        partial = defaultdict(set)
        for word, phase in table.items():
            partial[word[:width]].add(phase)
        assert all(len(values) == 1 for values in partial.values()) == expected
    return table


def decode(raw):
    """Return the N-star's absolute residue from P's framed notebook."""
    hit, close = (3 + inbound(P).index(u) for u in (Z, K))
    assert (hit, close) == (5, 3)
    shots = []
    count = 0
    for byte in bytes.fromhex(raw):
        if byte == close:
            shots.append(count)
            count = 0
        else:
            assert byte == hit and not count
            count += 1
    assert not count and len(shots) == 216 and shots[72:144] == shots[144:]
    return structure()[tuple(shots[72:144])]


def routes(turn, case, original):
    get = COLD["BASE"]["BASE"]["decode_prefix"]
    standard = "miss" if case == "miss" else "direct" if case == "last" else "flight"
    ref = original["prefixes"][f"{turn}/{B}/{standard}"]
    start = B if case == "last" else (None if case == "blank" else 1940)
    path = get(ref, B if case == "last" else 1940)
    assert not path or path[-1] == (2011 if case == "miss" else T)
    if case == "blank":
        return start, {"base": [], "final": []}
    if case == "miss":
        return start, {"base": [], "final": path}
    assert path[-2:] == [B, T]
    stars = set(STAR) | set(COLD["STAR"])
    assert not set(path[:-1]).intersection(stars)
    if case == "bypass":
        prefix = path[:-1] + [D]
        return start, {
            "base": [],
            "entry": path[:-1],
            "at_D": prefix,
            "final": prefix + [N],
        }
    out = {"base": [], "at_T": path, "back_B": path + [B], "at_D": path + [B, D]}
    if case != "last":
        out["entry"] = path[:-1]
    out["final"] = out["at_D"] if case == "capture" else out["at_D"] + [N]
    return start, out


def ingress(path, weights):
    cnt = Counter(
        (u, v) for u, v in zip(path, path[1:]) if u not in weights and v in weights
    )
    return cnt, sum(n * weights[v] for (_, v), n in cnt.items()) % 6


def price_panel(panel):
    """Apply star_read.local_panel's paired-debit test to this eight-payer collar."""
    assert set(map(int, panel)) == set(H) | set(COLD["H"]) | {B}
    paid = {}
    for name, (free, rescue, last) in panel.items():
        u = int(name)
        assert rescue in (1, 2) and (not free or rescue == 1)
        first = (free or [last])[0][0]
        assert first in range(3)
        for step, (door, receipt) in enumerate([*free, last]):
            assert door == (first + step) % 3
            assert receipt == COLD["from_payer"](u, peers(u)[door])
        paid[u] = len(free) + 2 - rescue, first
    return paid


def compare_prices(row, paths, readings, case):
    assert set(row["prices"]) == set(paths)
    states = {k: price_panel(row["prices"][k]) for k in paths}
    base = states["base"]
    for cut, path in paths.items():
        expected = base.copy()
        if path and path[0] in base:
            u = path[0]
            n, k = expected[u]
            expected[u] = n + 1, k
        for u, v in zip(path, path[1:]):
            if u in expected:
                n, k = expected[u]
                assert n >= 2 and peers(u)[k] == v
                expected[u] = n - 1, (k + 1) % 3
            if v in expected:
                n, k = expected[v]
                expected[v] = n + 1, k
        assert states[cut] == expected
        for i, (weights, value) in enumerate(
            ((COLD["H"], COLD["local_value"]), (H, potential))
        ):
            observed = {u: value(u, *states[cut][u]) for u in weights}
            assert sum(observed.values()) % 6 == readings[cut][i]
            delta = {u: (v - value(u, *base[u])) % 6 for u, v in observed.items()}
            if i == 0:
                result = {T: 1} if T in path else {}
            elif D not in path:
                result = {}
            elif N in path:
                result = {D: 2, N: 3}
            else:
                result = {D: 5}
            assert {u: v for u, v in delta.items() if v} == result
    if case in ("flight", "last", "bypass", "capture"):
        live = case != "capture"
        assert (states["at_D"][D][0], states["at_D"][N][0]) == (1 + int(live), 0)
        assert (states["final"][D][0], states["final"][N][0]) == (1, int(live))


def verify(data):
    assert set(data) == {"standards", "trials"}
    tests = data["standards"]
    expected = {"base", "D+W", *(f"{u}/{n}" for u in (Z, D, W) for n in (1, 2))}
    assert set(tests) == expected
    base = decode(tests["base"])
    for u in (Z, D, W):
        for n in (1, 2):
            assert (decode(tests[f"{u}/{n}"]) - base) % 6 == (n * H[u]) % 6
    assert decode(tests["D+W"]) == decode(tests[f"{Z}/2"]) != decode(tests[f"{D}/1"])
    mixed, doubled = (bytes.fromhex(tests[k]).split(b"\x03") for k in ("D+W", f"{Z}/2"))
    assert mixed[:5] == doubled[:5] and mixed[5] != doubled[5]
    assert all(w.count(b"\x05") == 48 for w in map(b"".join, (mixed, doubled)))
    original = load(HERE.parent / "recoil_spectrum/books.json.gz")
    readings = {}
    for turn in (-1, 1):
        for case in ("flight", "last", "blank", "miss", "capture", "bypass"):
            key = f"{turn}/{case}"
            row = data["trials"][key]
            start, paths = routes(turn, case, original)
            assert row["start"] == start
            assert set(row["cuts"]) == set(paths)
            assert set(row["prefixes"]) == set(paths)
            assert row["books"] == row["prefixes"]["final"]
            now = {}
            for cut, path in paths.items():
                raw = row["prefixes"][cut]
                assert COLD["BASE"]["BASE"]["decode_prefix"](raw, start) == path
                c, n = row["cuts"][cut]
                now[cut] = (COLD["decode"](c), decode(n))
            compare_prices(row, paths, now, case)
            for cut, path in paths.items():
                changes = []
                for i, weights in enumerate((COLD["H"], H)):
                    incurs, change = ingress(path, weights)
                    expected = (
                        {(B, T): 1}
                        if i == 0
                        and case not in ("blank", "miss", "bypass")
                        and cut not in ("base", "entry")
                        else {}
                    )
                    if i == 1:
                        expected = {(B, D): 1} if path and D in path else {}
                    assert incurs == expected
                    assert (now[cut][i] - now["base"][i]) % 6 == change
                    changes.append(change)
                if cut == "final":
                    readings[key] = tuple(changes)
    assert tests["base"] == data["trials"]["1/blank"]["cuts"]["base"][1]
    assert set(readings) == set(data["trials"])
    for turn in (-1, 1):
        assert {
            c: readings[f"{turn}/{c}"]
            for c in ("flight", "last", "blank", "miss", "capture", "bypass")
        } == {
            "flight": (1, 5),
            "last": (1, 5),
            "blank": (0, 0),
            "miss": (0, 0),
            "capture": (1, 5),
            "bypass": (0, 5),
        }
    return readings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "paired_star.json.gz"))
    print(
        "Two equal-work standards share phase 4; P distinguishes their raw books at slot 6."
    )
    print(
        "D first gains −1. After D pays N, their increments are +2 and +3 modulo six; holdings are 1 and 1."
    )
    print(
        "One receiver decodes each selected star. The mixed second-star window identifies all six values."
    )
    print(
        "Both optical senses: +1/−1 on the two stars, 0/−1 on the bypass, 0/0 in the dark."
    )
