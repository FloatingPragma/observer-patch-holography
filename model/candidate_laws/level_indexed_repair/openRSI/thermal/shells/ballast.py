"""Signed impulse paths and symbolic displacement predictions. See BALLAST.md."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import chain, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE / "crossing_return.py"))
L, R = X["L"], X["R"]
Y, Z, D, E = (1350,), (1852,), (720,), (4230,)
YZ = Y + Z


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def panel(links, hand, loads, rev, trials, support, crossing):
    slots = {
        u: sorted((v for v in row if v in links), reverse=rev)
        for u, row in links.items()
    }
    low = L["CHECK"]["A"]["start"](links, hand, loads, trials, "low", False)
    advance, examine, _ = X["readers"](links, slots, loads, low, rev)
    assert len(low[1]) == 79
    routes, runs = {}, {}

    def record(key, doses, state, path):
        # The same initial housing coefficient H and one term per admission.
        start = key[0]
        mass = Counter(chain.from_iterable(doses))
        assert low[1] >= state[1] and len(low[1] - state[1]) == mass.total()
        assert path[0] == start and path[-1] == {649: 122, 2893: 3422}[start]
        assert set(path) & state[1] == {path[-1]}
        mass.update(("H", start))
        n = len(path) - 1
        assert routes.setdefault(n, path) == path
        assert key not in runs
        runs[key] = (mass, n)

    quiet = []
    for j, k, arm, prep, first, pulse, last in support:
        doses = R["schedule"](tuple(arm), j, k)
        state = advance(low, doses, prep)
        before = L["inventory"](first, slots, links, loads, *state)
        path = L["decode"](pulse, slots, links)
        if k == 0:
            assert not any(prep) and not set(path).intersection(Y + Z + D)
            quiet.append(pulse)
        record((649, j, k, tuple(arm)), doses, state, path)
        end = advance(state, [[649]], [pulse])
        after = L["inventory"](last, slots, links, loads, *end)
        assert after.keys() == before.keys() | {122}
    assert len(quiet) == 6 and all(b == quiet[0] for b in quiet)
    assert len(runs) == 54

    common, donors, earlier = crossing
    base = advance(low, R["common"](), common)
    for j, arm, prep, trial in earlier:
        doses = R["common"](tuple(arm), j)
        state = advance(low, doses, prep)
        _, _, path = examine(state, prep, trial)
        record((2893, j, 20, tuple(arm)), doses, state, path)
    assert len(runs) == 74
    for u, block, trial in donors:
        state = advance(base, [[u]], [block])
        _, _, path = examine(state, [*common, block], trial)
        record((2893, 0, 21, (u,)), R["common"]() + ((u,),), state, path)
    assert len(runs) == 283 and set(routes) == {3, 29, 81, 89, 91, 95}

    # Exact cancellation of the uniform first moment. The coordinates never enter.
    for path in routes.values():
        flux = Counter()
        for u, v in pairwise(path):
            flux[u] += 1
            flux[v] -= 1
        assert flux == Counter({path[0]: 1, path[-1]: -1})
    return runs


def difference(a, b):
    # Keep negative coefficients. Ordinary Counter subtraction drops them.
    out = a.copy()
    out.subtract(b)
    return out


def certificate(runs):
    """Check all formal rest-energy coefficients, keeping the route gains unknown."""
    refs = set()

    def read(key, route):
        refs.add(key)
        mass, n = runs[key]
        assert n == route
        return mass

    # One inverse displacement on 95 and one more with a silent job.
    blank = read((649, 0, 0, ()), 95)
    y = difference(read((649, 0, 0, Y), 95), blank)
    remote = read((2893, 2, 20, ()), 91)

    # With uniform prices, substitute H plus the number of paid units.
    # Independent synthetic unit-price check. H=41, one job costs three.
    def example(home, inventory):
        length = 11 if home == 649 else -7
        return F(length * 3, 41 + 3 * (1 + inventory))

    a, b, c = example(649, 0), example(649, 1), example(2893, 20)
    ratio = a / b - 1
    assert ratio == F(3, 44)
    for (home, _, k, arm), (mass, _) in runs.items():
        assert mass["H"] == 1 and y.total() == 1
        n = k + len(arm) if k != 21 else 21
        base, offset = (blank, 0) if home == 649 else (remote, 20)
        assert mass.total() == base.total() + (n - offset) * y.total()
        forecast = (a if home == 649 else c) * (1 + offset * ratio) / (1 + n * ratio)
        assert forecast == example(home, mass.total() - 2)
    assert len(refs) == 3

    # With site prices, compare formal coefficient vectors, leaving all prices free.
    z = difference(read((649, 0, 0, Z), 95), blank)
    inc = {1350: y, 1852: z, 720: difference(read((649, 0, 0, D), 95), blank)}
    first = read((649, 2, 3, ()), 95)
    detour = read((649, 5, 3, ()), 95)
    top = difference(read((649, 2, 5, ()), 95), first)
    # The mass of this short-route anchor is known from three long-route readings.
    assert read((649, 2, 3, Z), 29) == first + z
    # Difference of these two short-route readings calibrates the relative gain.
    one = read((2893, 2, 20, Y), 81)
    both = read((2893, 2, 20, YZ), 81)
    assert difference(both, one) == z and z == Counter({1852: 1})
    assert difference(one, y) == remote
    inc[4230] = difference(read((2893, 2, 20, E), 91), remote)
    assert len(refs) == 12
    for (home, j, k, arm), (mass, route) in runs.items():
        if k == 21:
            continue
        common = detour if j == 5 else first
        if home == 649:
            predicted = blank.copy() if k == 0 else common.copy()
            if k == 5:
                predicted.update(top)
            assert route == (29 if k and 1852 in arm else 95)
        else:
            predicted = difference(remote, first)
            predicted.update(common)
            assert route == (81 if 1852 in arm or 1350 in arm else 91)
        for u in arm:
            predicted.update(inc[u])
        assert mass == predicted


def check():
    _, links, hand, _, loads, _, stored = R["A"]["load"]()
    small = archive(R["FILE"], L["DIGEST"])
    large = archive(R["CROSS_FILE"], X["DIGEST"])
    assert [rev for rev, _ in stored] == [False, True]
    reference = None
    for (rev, trials), (flag, support), (key, crossing) in zip(
        stored, small, large, strict=True
    ):
        assert rev == flag == key
        runs = panel(links, hand, loads, rev, trials, support, crossing)
        if reference is not None:
            assert reference == runs
        reference = runs
        certificate(runs)
        print("Reversed", rev, "six pulse paths, 283 count and 74 site-price checks.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
