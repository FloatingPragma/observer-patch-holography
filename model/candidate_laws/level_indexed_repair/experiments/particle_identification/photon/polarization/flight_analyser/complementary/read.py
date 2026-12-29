"""Independent scoring from the witness's incoming byte and the catcher's finer record."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
STATIC, SPATIAL, UPSTREAM = (BASE[k] for k in ("STATIC", "SPATIAL", "UPSTREAM"))
SETS = {
    "Z+": (0, 1),
    "Z-": (2, 3),
    "X+": (0, 2),
    "X-": (1, 3),
    "Y+": (0, 3),
    "Y-": (1, 2),
}
LABELS = (1, 2, 4, 8)
PAIRS = list(combinations(range(4), 2))


def verify(run, chart, layout, path, ring, x, pair, lit, old_prices):
    whole = BASE["decode"](run["books"], chart)
    prior = BASE["decode"](run["beforeChoice"], chart)
    source, motor = ring[0], ring[6]
    witness, catch = layout["witness"], path[-1]
    for h, n in prior.items():
        assert whole[h][: len(n)] == n
    assert witness not in prior and catch not in prior
    assert sum(e[0] == 0 for e in prior[source]) == int(lit)
    seen = defaultdict(set)

    def mark(u, e):
        assert e in whole[u] and e not in seen[u]
        seen[u].add(e)

    def check_path(notes, route, labels, early):
        for (u, v), (au, av, wo, wi, du, cv) in zip(
            zip(route, route[1:]), notes, strict=True
        ):
            assert (au, av) == (u, v) and wi >> 3 == wo >> 3 == labels
            out = (0, v, labels, du, wo)
            inc = (1, u, labels, cv, wi)
            mark(u, out)
            mark(v, inc)
            assert (out in prior.get(u, [])) == early and (
                inc in prior.get(v, [])
            ) == early

    a, b = pair
    tag = LABELS[x]
    mask = LABELS[a] | LABELS[b]
    check_path(run["source"], layout["routes"][x][0], tag, True)
    ref = run["reference"]
    paths = [r[1] for r in layout["routes"]]
    joins = {next(v for v in paths[i] if v in paths[j]) for i, j in PAIRS}
    junction = next(v for v in paths[a] if v in paths[b])
    assert ref["junction"] == junction and set(ref["fill"]) == joins - {junction}
    assert ref["before"] == {str(v): int(v != junction) for v in joins}
    for k, notes in zip(pair, ref["branches"], strict=True):
        branch = paths[k][: paths[k].index(junction) + 1]
        check_path(notes, branch, LABELS[k], False)
    brief = ref["joined"]
    assert brief[1] == 2 and brief[3] == mask
    assert len(bytes.fromhex(brief[0])) == 2 and brief[-1] == [
        [BASE["PAIRS"].index(mask), 2, junction]
    ]
    check_path(ref["trunk"], paths[a][paths[a].index(junction) :], mask, False)
    ready, untouched = ref["ready"]
    assert (
        ready[1] == 1
        and ready[3] == mask
        and ready[0] == bytes([whole[catch][0][-1]]).hex()
    )
    assert (
        untouched[0] == ""
        and untouched[1] == 0
        and untouched[3] == 16
        and not untouched[-1]
    )
    ticks = len(run["turns"])
    assert len(run["retires"]) == 3 * ticks
    tips = set(chart[str(motor)][0])
    assert tips == {source, ring[12], ring[13]}
    for i, (v, c, d, stock, sink) in enumerate(run["retires"]):
        assert v in tips and sink == i and stock >= 1
        e = next(e for e in whole[v] if e[0] and e[3] == c)
        assert e[1:3] == (motor, tag) and sum(not w[0] for w in whole[v][: c + d]) == d
        mark(v, e)
    for j in range(0, 3 * ticks, 3):
        assert {r[0] for r in run["retires"][j : j + 3]} == tips
    for e in whole[motor]:
        if e[0] == 0:
            assert e[1] in tips and e[2] == tag
            mark(motor, e)
    assert sum(e[0] == 0 for e in whole[motor]) == 3 * ticks
    dates = []
    time = 0
    for e in whole[source]:
        if e[0] and e[1] == motor:
            time += 1
        elif not e[0]:
            dates.append(time)
    assert dates == run["dates"]
    expected = defaultdict(list)
    close, w = run["closed"]
    if lit:
        assert dates == [1, 4] and close[1] == w[1] == 1
        assert whole[catch][1][:4] == (1, path[-2], tag, 2)
        assert len(whole[catch]) == 3 and len(whole[witness]) == 1
        # Read the witness FIRST. Its bit comes only from the population of its arrived word.
        forwarded = whole[witness][0]
        assert forwarded[0] == 1 and forwarded[1] == catch and forwarded[3] == 1
        count = forwarded[2].bit_count()
        assert count in (2, 3)
        accept = int(count == 2)
        joined = mask | tag
        assert forwarded[2] == joined and whole[catch][-1][:4] == (
            0,
            witness,
            joined,
            1,
        )
        for u, v in zip(path, path[1:]):
            expected[u].append((0, v, tag))
            expected[v].append((1, u, tag))
        expected[catch].append((0, witness, joined))
        expected[witness].append((1, catch, joined))
        r0, r1 = [BASE["menu"](run["prices"][str(i)], ring, chart) for i in (0, 1)]
        assert [v - u for u, v in zip(r0, r1)] == old_prices
        fine = whole[catch][1][2]
        assert fine in LABELS
    else:
        assert (
            dates == []
            and ticks == 12
            and close == ready
            and w == untouched
            and not run["prices"]
        )
        assert len(whole[catch]) == 1 and witness not in whole
        accept = fine = None
    for u in set(whole) | set(expected):
        assert [e[:3] for e in whole.get(u, []) if e not in seen[u]] == expected[u]
    return accept, fine


def analyze(level, shot, archive, layout):
    name = "small.json.gz" if level == 1 else "books.json.gz"
    old = json.loads(gzip.decompress((STATIC / name).read_bytes()))
    ring = old["sites"]
    path = [ring[i] for i in UPSTREAM["READ_PATHS"](name)[0]["far/0"][shot]]
    carts = UPSTREAM["chart"](old, False)
    prices = json.loads(
        gzip.decompress((SPATIAL / f"level{level}.json.gz").read_bytes())
    )[f"{shot}/native"]["gates"]
    r0, r1 = [UPSTREAM["prices"](prices[str(i)]["prices"], carts) for i in (0, 1)]
    work = [v - u for u, v in zip(r0, r1)]
    routes = layout["routes"]
    roots = {r[0][0] for r in routes}
    left, right = ({u for r in routes for u in r[j]} for j in (0, 1))
    assert len(roots) == 4 and left & right == roots
    assert (set(ring[:12]) & (left | right)) == {ring[6]} and layout[
        "witness"
    ] not in set(path) | left | right
    assert len({r[1][-2] for r in routes}) == 1
    trials = archive["arms"]
    assert len(trials) == 30
    science = {}
    for a, b in PAIRS:
        ref = f"{a}{b}"
        assert all(
            trials[f"0/{ref}/on"]["reference"]["ready"]
            == trials[f"{x}/{ref}/on"]["reference"]["ready"]
            for x in range(4)
        )
        for x, lit in [*((x, True) for x in range(4)), (a, False)]:
            row = trials[f"{x}/{ref}/" + ("on" if lit else "off")]
            result = verify(
                row, archive["chart"], layout, path, ring, x, (a, b), lit, work
            )
            if lit:
                assert row["beforeChoice"] == trials[f"{x}/01/on"]["beforeChoice"]
                science[x, (a, b)] = result
        assert len({science[x, (a, b)][1] for x in range(4)}) == 4
        end_states = [trials[f"{x}/{ref}/on"]["closed"][1] for x in range(4)]
        assert (
            end_states[a] == end_states[b]
            and len({json.dumps(w) for w in end_states}) == 3
        )
    matrix = {}
    for prep, members in SETS.items():
        for query, registered in SETS.items():
            probability = F(sum(science[x, registered][0] for x in members), 2)
            matrix[prep, query] = probability
            assert probability == (
                int(prep == query) if prep[0] == query[0] else F(1, 2)
            )
        # The catcher's actual four outcomes resolve both members of an offered ensemble.
        for singleton in range(4):
            prob = F(
                sum(science[x, SETS["Z+"]][1] == LABELS[singleton] for x in members), 2
            )
            assert prob == (F(1, 2) if singleton in members else 0)
    middle = {prep: (matrix[prep, "X+"] + matrix[prep, "Z+"]) / 2 for prep in SETS}
    assert [middle[k] for k in SETS] == [
        F(3, 4),
        F(1, 4),
        F(3, 4),
        F(1, 4),
        F(1, 2),
        F(1, 2),
    ]
    return matrix, work


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    all_runs = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    setups = json.loads((HERE / "layouts.json").read_text())
    assert (
        set(all_runs)
        == set(setups)
        == {f"{level}/{shot}" for level in (1, 202) for shot in (22, 152)}
    )
    first = None
    for k in sorted(all_runs):
        matrix, work = analyze(*map(int, k.split("/")), all_runs[k], setups[k])
        assert first is None or first == matrix
        first = matrix
        print(
            f"{k}: all 36 one-shot frequencies, four finer outcomes and three-tick prices {work}."
        )
    for prep in SETS:
        print(prep, " ".join(str(first[prep, q]) for q in SETS))
