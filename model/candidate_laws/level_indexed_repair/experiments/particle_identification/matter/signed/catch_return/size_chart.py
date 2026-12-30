"""Audit the level transfer of the optical X experiment and the side measurements."""

from functools import cache
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
geom = run_path(str(HERE.parents[2] / "levels.py"))
work = run_path(str(HERE / "work.py"))
REF = 202
LEVELS = (*range(12, 20), 26, 201, 202, 210)
# Face, test neighbour, payer, two witnesses and their respective catchers.
TESTS = (
    (2, 275, 284, 261, 287, 1794, 280),
    (4, 246, 243, 148, 252, 155, 229),
    (2, 214, 211, 396, 220, 399, 197),
    (3, 409, 396, 211, 399, 220, 394),
    (2, 282, 277, 370, 278, 381, 273),
    (2, 294, 291, 452, 312, 455, 301),
    (4, 406, 403, 44, 412, 47, 389),
    (2, 21, 114, 125, 119, 100, 116),
)


def address(level, u):
    face, local = divmod(u, 2 * 4**REF)
    if level < 12 or local >= 2 * 4**12:
        raise ValueError("Address outside the common twelve-digit chart")
    return face * (2 * 4**level) + local


def gates(level):
    return [tuple(2 * f * 4**level + v for v in group) for f, *group in TESTS]


@cache
def stations():
    used = set()
    for sense in (-1, 1):
        path, ref = work["check"](sense)
        used.update(path)
        used.update(map(int, ref["roster"]))
    return frozenset(used)


def links(level, u):
    return tuple(geom["door"](level, u, i)[0] for i in range(3))


def structure():
    used = stations()
    halo = used | {v for u in used for v in links(REF, u)}
    assert (len(used), len(halo)) == (5188, 10363)
    sites = {x for group in gates(REF) for x in group}
    assert len({x // 2 for x in sites}) == 48
    assert {x // 2 for x in sites}.isdisjoint(x // 2 for x in halo)
    # Check every possible root call after stripping twelve child digits.
    # An additional zero child must return the same parent contact and back side.
    for face in range(5):
        for slot in (0, 2):
            other, back = geom["roots"][face][slot]
            assert other < 5 and back == 2 - slot
            assert geom["peer"](geom["cfg"], 1, 4 * face, slot) == (4 * other, back)
    # Face-zero is the only one with a protected source close enough
    # to require the explicit Level 12 check below.
    assert all(home % 4**175 == 0 for home in geom["source_homes"])
    assert pow(4, 8, 257) == 1
    assert all(pow(4, r, 257) != 1 for r in range(1, 8))
    whole = used | sites
    checks = whole | {v for u in whole for v in links(REF, u)}
    assert {x // (2 * 4**REF) for x in checks} == set(range(5))
    assert max(x % (2 * 4**REF) for x in checks) < 2 * 4**12
    assert all(not geom["drains"](REF, u) for u in used)
    assert sum(geom["drains"](REF, u) for u in halo) == 39
    for level in LEVELS:
        homes = {address(level, u) // 2 for u in checks}
        sources = {h * 4**level // 4**REF for h in geom["source_homes"]}
        assert homes.isdisjoint(sources)
        for u in whole:
            for k in range(3):
                v, back = geom["door"](REF, u, k)
                assert geom["door"](level, address(level, u), k) == (address(level, v), back)
        assert all(geom["drains"](level, address(level, u)) == geom["drains"](REF, u)
                   for u in halo)
        for j, (t, a, b, c, d, e) in enumerate(gates(level)):
            assert geom["drains"](level, t) == (j == level % 8)
            assert all(not geom["drains"](level, u) for u in (a, b, c, d, e))
            around = links(level, a) * 2
            i = around.index(t)
            assert around[i:i + 3] == (t, b, c)
            assert d in links(level, b) and e in links(level, c)
    # Check the growth argument for all levels above the finite table.
    for h in geom["source_homes"]:
        face, tail = divmod(h, 4**REF)
        if face in range(5):
            assert face == 0 and tail // 4**(REF - 13) >= 4**12
    print("All 5,188 optical and meter stations, 10,363 with neighbours. Eight side tests.")


def result(reports):
    """Only payment entries in the fixed channel order reach this decoder."""
    assert len(reports) == 8
    first, second = [], []
    for channel, (payer, witness) in enumerate(reports):
        issues = [v for v in payer if v < 3]
        assert len(issues) in (5, 6)
        assert issues == [(issues[0] + j) % 3 for j in range(len(issues))]
        if issues[-1] == issues[1]:
            first.append(channel)
        credits = sum(3 <= v < 6 for v in witness)
        assert credits in (1, 2)
        if credits == 1:
            second.append(channel)
    assert len(first) == 1 and first == second
    return first[0]


def reports(level, local):
    """Match both ends and compare the two lists of readings separately."""
    from collections import Counter

    groups = gates(level)
    which = {u for group in groups for u in group}
    assert set(local) <= which
    first = [(local[a], local[c]) for _, a, _, c, _, _ in groups]
    selected = result(first)
    sent, received, lost = Counter(), Counter(), Counter()
    for u, entries in local.items():
        assert entries and not geom["drains"](level, u)
        targets = links(level, u)
        incoming = sorted(v for v in targets if not geom["drains"](level, v))
        for byte in entries:
            if byte < 3:
                v = targets[byte]
                assert v in which
                if geom["drains"](level, v):
                    lost[u, v] += 1
                else:
                    sent[u, v] += 1
            else:
                assert 0 <= byte - 3 < len(incoming)
                received[incoming[byte - 3], u] += 1
    assert sent == received and sum(sent.values()) == 67
    t, a, *_ = groups[selected]
    assert lost == {(a, t): 2}
    for j, (t, a, b, c, d, e) in enumerate(groups):
        common = {(a, b): 2, (b, d): 1, (a, c): 1}
        if j != selected:
            common.update({(a, t): 2, (t, a): 1, (a, c): 2, (c, e): 1})
        assert all(sent[k] == value for k, value in common.items())
        # Check the ordered books against a legal admission and clearance
        # replay, including the two lost contributions at the selected row.
        trace = {i: bytearray() for i in (t, a, b, c, d, e)}
        for u, v in [(a, t), (a, b), (a, c), (a, t)] + (
            [(a, b), (b, d)] if j == selected else
            [(t, a), (a, b), (b, d), (a, c), (c, e)]
        ):
            trace[u].append(links(level, u).index(v))
            if not geom["drains"](level, v):
                senders = sorted(z for z in links(level, v) if not geom["drains"](level, z))
                trace[v].append(3 + senders.index(u))
        assert all(stream == local.get(u, b"") for u, stream in trace.items())
    return selected


def audit():
    import json
    data = json.loads((HERE / "size_words.json").read_text(encoding="utf-8"))
    assert set(data) == set(map(str, LEVELS))
    classes = {}
    for level in LEVELS:
        local = {int(u): bytes.fromhex(w) for u, w in data[str(level)].items()}
        assert len(local) == 46 and sum(map(len, local.values())) == 136
        channel = reports(level, local)
        assert channel == level % 8
        words = tuple(tuple(local.get(u, b"") for u in group) for group in gates(level))
        if channel in classes:
            assert classes[channel] == words
        else:
            classes[channel] = words
    assert len(set(classes.values())) == 8
    print("Both readers recover all eight residues. All entries repeat within a class.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    structure()
    audit()
