"""Identify earlier passages separately from a preset change of door."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
FILE = HERE / "passages.json.gz"
# Stage index, paired control registers, common outlet ending beside a collector.
CELLS = [
    [3, [113318, 113315], [113317, 114370, 114393, 114398, 114397]],
    [20, [125990, 125985], [
        125987, 126340, 126343, 126338, 126149, 126172, 126175, 126170,
        126155, 126196, 126199, 126194, 126101, 126106, 126111, 126104,
        126083, 126724, 126727,
    ]],
    [40, [125934, 125929], [
        125931, 125908, 125911, 125906, 125917, 125892, 125731, 125734,
        125733, 120002, 120025, 120030, 120027, 120020, 120043, 120046,
    ]],
    [55, [121830, 121827], [121829, 121738, 121743, 121736, 121553, 121576]],
    [72, [121326, 121321], [
        121323, 121300, 121303, 121298, 121309, 121284, 121123, 121126,
        121125, 115394, 115417, 115422, 115419, 115412,
    ]],
]
BANKS = ("0123", "1234")
SETTINGS = (1, 3, 2, "tag")


def arm(a, paths, bank, setting):
    """Four stations at C and one to three comparison stations at A."""
    test, ref, pockets, out = paths
    claimed = set(test + ref + out + [h for _, x, y in pockets for h in (x, y)])
    program = ["B"] * len(pockets)
    for i, _, _ in bank:
        program[i] = "C"
    for i in (10, 30, 50)[:3 if setting == "tag" else setting]:
        assert program[i] == "B"
        program[i] = "A"
    g = A["configure"](a, pockets, program)
    if setting == "tag":
        sources = [pockets[i][2] for i, _, _ in bank] + [ref[1]]
        assert all(u % 2 == 0 for u in sources)
        mask = a.mask.copy()
        mask.fill(0)
        mask[sources] = [1, 2, 4, 8, 16]
        g = replace(g, sources=sources, mask=mask)
    for index, (q, p), drain in bank:
        for u in [q, p, *drain]:
            assert g.active[u] and u not in claimed and not g.mask[u]
            claimed.add(u)
        _, x, y = pockets[index]
        g.hand[p] = g.near[p].tolist().index(q)
        g.hand[q] = g.near[q].tolist().index(p)
        for u in (q, y):
            assert g.near[u, (int(g.hand[u])+1) % 3] == drain[0]
        assert g.near[y, g.hand[y]] == x
        for u, v in zip(drain, drain[1:] + [a.sink], strict=True):
            g.hand[u] = g.near[u].tolist().index(v)
    return g


def prepare_source(g, pockets, bank, states):
    stock, hand = g.stock.copy(), g.hand.copy()
    for (index, (q, _), _), state in zip(bank, states, strict=True):
        u, x, y = pockets[index]
        # Active, preset, or control. Each adds exactly one unit.
        assert state in "APC"
        stock[y if state == "A" else q] += 1
        if state == "P":
            hand[x] = g.near[x].tolist().index(u)
    return replace(g, stock=stock, hand=hand)


def witness(run, pockets, bank):
    """Identify the first payer and payee at each x from its own journal."""
    result = ""
    for i, _, _ in bank:
        u, x, y = pockets[i]
        rows = iter(run.journal(x))
        opening, first, second = (next(rows) for _ in range(3))
        assert opening["stock"] == 1
        assert first["kind"] == "credit" and second["kind"] == "debit"
        pairs = {"A": (y, y), "C": (u, y), "P": (u, u)}
        state, = [s for s, (v, w) in pairs.items()
                  if (first["peer"], second["peer"]) == (run.a.address(v), run.a.address(w))]
        result += state
    return result


def decode(one, tagged):
    """Use only the first delivered masks at 115318 in two releases."""
    if tagged == 16:
        count = 0
    elif tagged & 16:
        count = 1
    else:
        count = {2: 2, 3: 3, 1: 4}[one]
    assert 0 <= tagged < 32 and one == (2 if count < 3 else 3 if count == 3 else 1)
    preset = 0 if count == 0 else 15 ^ (tagged & 15)
    assert preset.bit_count() <= count
    return count - preset.bit_count(), preset


def check_tagged(ordinary, tagged, preset):
    """Same ordered contacts as the ordinary three-setting release."""
    u, v, raw, _ = ordinary
    assert tagged[:2] == [u, v]
    slots = [b % 8 for b in bytes.fromhex(raw)]
    labels = {u: 15 ^ preset, v: 16}
    seen = 0
    for slot, ticket in zip(slots, bytes.fromhex(tagged[2]), strict=True):
        assert ticket % 8 == slot
        if slot in labels:
            assert ticket >> 3 == labels[slot]
            seen |= labels[slot]
        else:
            assert ticket >> 3 == seen == tagged[3]


def check(data):
    assert set(data) == set(BANKS)
    for bank in BANKS:
        groups, replies = {}, {}
        states = ("".join(w) for w in product("CAP", repeat=4))
        for expected, (truth, records) in zip(states, data[bank], strict=True):
            assert expected == truth
            assert len(records) == 2
            for runs, slots in zip(records, ([5, 3], [3, 5]), strict=True):
                assert len(runs) == 4
                one, three, two, tagged = [row[0] for row in runs]
                count, preset = decode(one[3], tagged[3])
                fast = count + preset.bit_count()
                assert count == truth.count("A")
                assert preset == sum(1 << i for i, s in enumerate(truth) if s == "P")
                for a, reading in enumerate((one, two, three), start=1):
                    delta = 4 - a - fast
                    assert A["R"]["result"](reading) == (delta > 0) - (delta < 0)
                check_tagged(three, tagged, preset)
                for reading, local, depth, digest in runs:
                    assert reading[:2] == slots
                    assert local == truth and depth == 129
                    assert len(bytes.fromhex(digest)) == 32
                groups.setdefault(fast, set()).add((one[3], three[3], two[3]))
                replies.setdefault((count, preset), set()).add((one[3], tagged[3]))
        assert len(groups) == 5 and all(len(values) == 1 for values in groups.values())
        assert len(replies) == 48 and all(len(values) == 1 for values in replies.values())
        yield bank, len(data[bank])


def misplaced(settlement, configs, paths, bank, reverse, depth):
    """Move a single spare to x instead of y. Keep every other station at control."""
    test, ref, pockets, out = paths
    for i, (q, _), _ in bank:
        x = pockets[i][1]
        reports = []
        for g in configs:
            mesh = prepare_source(g, pockets, bank, "CCCC")
            mesh.stock[q] -= 1
            mesh.stock[x] += 1
            run = settlement(mesh).advance(reverse=reverse)
            assert run.settled and int(depth[run.debit[:-1] > 0].max()) == 129
            events = iter(run.journal(x))
            assert next(events)["stock"] == 2 and next(events)["kind"] == "debit"
            reports.append(A["delivered"](run, test, ref, out)[3])
            del run
        yield i, reports


def acquire(settlement):
    root = A["REGION"]
    dist = run_path(str(root / "joint_sphere.py"))["certificate"]()
    region = run_path(str(root / "gap_cones.py"))["prepare_region"]
    data = {name: [["".join(states), []] for states in product("CAP", repeat=4)] for name in BANKS}
    for reverse, radius in ((False, 144), (True, 150)):
        original, local, depth = A["interior"](region, radius, dist)
        paths = local(A["R"]["PATHS"]["202"])
        a = A["install"](original, paths)
        if reverse:
            a = replace(a, priority=A["opposite"](a.priority))
        test, ref, pockets, out = paths
        for name in BANKS:
            bank = [(i, local(pair), local(drain)) for j in name for i, pair, drain in [CELLS[int(j)]]]
            configs = [arm(a, paths, bank, s) for s in SETTINGS]
            for states, pair in data[name]:
                rows = []
                for g in configs:
                    mesh = prepare_source(g, pockets, bank, states)
                    run = settlement(mesh).advance(reverse=reverse)
                    assert run.settled
                    reach = int(depth[run.debit[:-1] > 0].max())
                    assert reach < radius
                    rows.append([A["delivered"](run, test, ref, out), witness(run, pockets, bank),
                                 reach, run.fingerprint()])
                    del run
                pair.append(rows)
            faults = dict(misplaced(settlement, configs, paths, bank, reverse, depth))
            # One misplaced spare can imitate three or four real passages.
            by_stage = {3: [3, 1, 1, 15], 20: [1, 1, 1, 15], 72: [1, 1, 1, 15]}
            for i, expected in by_stage.items():
                if i in faults:
                    assert faults[i] == expected
            print(radius, name, len(data[name]), faults, flush=True)
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.path.insert(0, str(HERE.parents[1]))
    from engine import Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    trials = acquire(Settlement)
    print(list(check(trials)))
    raw = json.dumps(trials, separators=(",", ":"), sort_keys=True).encode()
    if "--record" in sys.argv:
        with FILE.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
