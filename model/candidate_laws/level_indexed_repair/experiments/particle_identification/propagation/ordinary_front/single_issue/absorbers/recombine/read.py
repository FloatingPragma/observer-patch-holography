"""Read the paired native journals and test predictions at the held receiver."""

from collections import Counter, defaultdict
from itertools import product, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
S, F, J, V, GUARD = 158, 155, 238, 233, 215
FACES = ((148, 243, 246, 241, 144, 151), (138, 143, 136, 225, 230, 229))
LEADS = ((241, 200, 207, 202, 219, 212, 235, J), (225, 176, 183, 180, 227, 248, 237, J))
OUTPUTS = (
    (V, 208, 393, 398, 397, 408, 387, 390),
    (
        V,
        168,
        175,
        170,
        187,
        190,
        189,
        164,
        1603,
        1606,
        1605,
        1628,
        1619,
        1622,
        1617,
        1640,
    ),
)
MODES = ("dark", "left-ref", "right-ref", "left", "right", "both")
TARGET, WATCH, PILOT = (OLD[k] for k in ("TARGET", "WATCH", "PILOT"))


def records(shot, roster, marks):
    sent, got = Counter(), Counter()
    local = defaultdict(list)
    for name, book in shot["science"].items():
        u = int(name)
        for t, words in book:
            for b in bytes.fromhex(words):
                slot, mark = b % 8, b // 8
                if slot < 3:
                    v = roster[u][0][slot]
                    sent[t, u, v, mark] += 1
                    assert mark == marks[u]
                else:
                    v = roster[u][1][slot - 3]
                    got[t, v, u, mark] += 1
                    marks[u] |= mark
                local[u].append((t, v, mark, slot < 3))
    assert sent == got
    return local, Counter({(t, u, v): n for (t, u, v, _), n in sent.items()})


def expected_paths(mode, bits, output):
    contacts = Counter()

    def add(route, start=0):
        contacts.update(
            (start + t, u, v) for t, (u, v) in enumerate(pairwise(route), 1)
        )

    if mode == "dark":
        return contacts
    ref = mode.endswith("-ref")
    both = mode == "both"
    active = (0, 1) if both else (int(mode.startswith("right")),)
    if not ref:
        add((S, F))
    for a in active:
        f = FACES[a]
        limb = [f[0], f[-1], f[-2], f[3]] if bits[a] else list(f[:4])
        if not ref:
            add((F, f[0]), 1)
        add(limb + list(LEADS[a][1:]), 0 if ref else 2)
    add((J, *output), 10 if ref else 12)
    if both:
        add((J, 235, 212, GUARD), 12)
    return contacts


def tally(archive):
    rows = archive["rows"]
    roster = {int(k): v for k, v in archive["roster"].items()}
    old = OLD["load"](HERE.parents[2] / "books.json.gz")
    assert all(
        list(OLD["PEERS"](u)) == r[0] and r == old["charts"][str(u)]
        for u, r in roster.items()
    )
    for face in FACES:
        for k, u in enumerate(face):
            doors = roster[u][0]
            assert (doors.index(face[(k + 1) % 6]) - doors.index(face[k - 1])) % 3 == 2
    assert len(rows) == 96
    training = {}
    for bit, i, j, port, mode in product(range(2), range(2), range(2), range(2), MODES):
        bits = (i, j)
        shot = rows[f"{bit}/{i}{j}/{port}/{mode}"]
        marks = defaultdict(int, {S: 1})
        if bit:
            for f in FACES:
                marks[f[1]] = 2
                marks[f[-1]] = 4
        local, edges = records(shot, roster, marks)
        assert edges == expected_paths(mode, bits, OUTPUTS[port])
        flows = Counter()
        for (_, u, v), n in edges.items():
            flows[u, v] += n
        currents = tuple(
            sum(flows[u, v] - flows[v, u] for u, v in pairwise(f + (f[0],)))
            for f in FACES
        )
        active = (
            ()
            if mode == "dark"
            else (0, 1)
            if mode == "both"
            else (int(mode.startswith("right")),)
        )
        assert currents == tuple(
            (3 - 6 * bits[a]) if a in active else 0 for a in (0, 1)
        )
        occupied = tuple(
            sum(flows[v, u] - flows[u, v] for v in roster[u][0])
            for u in (*TARGET, GUARD)
        )
        assert occupied == tuple(int(mode != "dark" and p == port) for p in (0, 1)) + (
            int(mode == "both"),
        )
        # Score both jobs on independent witness clocks, including a paid close on dark.
        for a, (u, w, p) in enumerate(zip(TARGET, WATCH, PILOT)):
            bought = occupied[a]
            sx = 8 * marks[u] + roster[u][0].index(w)
            rx = 8 * marks[u] + 3 + roster[w][1].index(u)
            expected_job = [str(u), str(w), sx, rx, 1, 1] if bought else None
            cx = roster[p][0].index(w)
            cr = 3 + roster[w][1].index(p)
            assert shot["jobs"][a] == expected_job
            assert shot["closes"][a] == [str(p), str(w), cx, cr, 1, 1 + bought]
            assert bytes.fromhex(shot["witness"][str(w)]) == bytes(
                ([rx] if bought else []) + [cr]
            )
        if mode == "dark":
            continue
        target = TARGET[port]
        ((t, donor, label, issue),) = local[target]
        assert not issue and donor == OUTPUTS[port][-2]
        assert t == len(OUTPUTS[port]) + 12 - 2 * mode.endswith("-ref")
        if bit and not port and mode.endswith("-ref"):
            a = active[0]
            training[a, bits[a]] = label
        if port:
            # Trained only on the single-arm reference exposures at the other port.
            # Iteration order interleaves signs; read the other port's own one word.
            predicted = 0 if mode.endswith("-ref") else 1
            if bit:
                for a in active:
                    r = rows[f"1/{i}{j}/0/{('left-ref', 'right-ref')[a]}"]
                    observed = bytes.fromhex(r["science"]["390"][0][1])[0] // 8
                    predicted |= observed
            assert label == predicted
        if mode == "both":
            arrivals = tuple(z for z in local[J] if not z[-1])
            assert tuple((t, v) for t, v, _, _ in arrivals) == ((12, 235), (12, 237))
            joined = arrivals[0][2] | arrivals[1][2]
            assert local[J][2:] == [(13, V, joined, True), (13, 235, joined, True)]
    assert training == {(0, 0): 2, (1, 0): 2, (0, 1): 4, (1, 1): 4}
    for bit, port in product(range(2), range(2)):

        def get(i, j, m):
            return rows[f"{bit}/{i}{j}/{port}/{m}"]

        for k in range(2):
            for m in ("left", "left-ref"):
                assert get(k, 0, m) == get(k, 1, m)
            for m in ("right", "right-ref"):
                assert get(0, k, m) == get(1, k, m)
        # Even an observer granted every newly written journal has this parity tie.
        bins = defaultdict(Counter)
        for i, j, m in product(range(2), range(2), ("left", "right")):
            bins[json.dumps(get(i, j, m), sort_keys=True)][i ^ j] += 1
        assert sum(max(c.values()) for c in bins.values()) == 4
        labels = {}
        for i, j in product(range(2), repeat=2):
            s = get(i, j, "both")
            labels[i, j] = bytes.fromhex(s["science"][str(TARGET[port])][0][1])[0] // 8
        assert labels == {
            (i, j): (1 | ((2 << i) | (2 << j)) if bit else 1)
            for i, j in product(range(2), repeat=2)
        }
        if not bit:

            def downstream(s):
                return (
                    [s["science"].get(str(u)) for u in (V, *OUTPUTS[port][1:])],
                    s["witness"],
                    s["jobs"],
                    s["closes"],
                )

            assert all(
                downstream(get(i, j, "both")) == downstream(get(0, 0, "both"))
                for i, j in product(range(2), repeat=2)
            )
    print(
        "96 exposures; complementary face current +3/-3; held 1640 receives once in every active shot."
    )
    print(
        "Balanced single release: at most 4/8 setting-parity successes, even with every new journal."
    )
    print(
        "Two paid inputs, marked: parity 4/4 on 1640 credit 1. Unmarked paths: 2/4, identical downstream. Work 1 in all four."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tally(OLD["load"](HERE / "books.json.gz"))
