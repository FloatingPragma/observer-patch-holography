"""Compare exterior receipt words on two reciprocal drives and a restored control."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("Enable assertions.")

LAW = Path(__file__).resolve().parents[3]
PICKUP = LAW / "experiments/particle_identification/energy/rest_pair/outlet_calibration"
BONDS = PICKUP / "reciprocal_bonds"
R = run_path(str(BONDS / "read.py"))
REF, A, B, CREW, DOSE = (R[k] for k in ("REF", "A", "B", "CREW", "DOSE"))
N = 32674335
PATH = (A, 32676893, 32676868, 32674307, 32674328, N, B)
BUYER = {A: 32676891, N: 32674332, B: 32674315}


def panel(old, nearby, bonds, original):
    # The original reader checks the single catches, their flight prefixes, the
    # local substitutions, warmup and restored A and B purchases.
    REF["check"](old, original)
    roster = {int(u): faces for u, faces in old["roster"].items()}
    exits = set(roster) - set(CREW)
    assert old["fill"] == nearby["fill"] == bonds["fill"]
    assert old["warm"] == nearby["warm"] == bonds["warm"]
    assert old["warm_survey"] == nearby["start"] == bonds["start"]
    ready = REF["survey"](bonds["start"], roster)
    assert all(v in roster[u][0] and u in roster[v][0] for u, v in zip(PATH, PATH[1:]))
    for u, out in BUYER.items():
        assert [v for v in CREW if out in roster[v][0]] == [u]

    def clear(words, final, load):
        stock = {u: 1 + load.get(u, 0) for u in CREW}
        end, _ = REF["clearance"](words, ready, stock, roster, exits)
        assert end == REF["survey"](final, roster)
        return end, R["tickets"](roster, words)

    def cut(u):
        return len(bytes.fromhex(old["warm"][str(u)]))

    # One extra admission per exterior door. Each worker bought one full turn.
    cycle = bonds["arms"]["boundary"]
    load = {u: sum(v in exits for v in roster[u][0]) for u in CREW}
    assert sum(load.values()) == 15
    assert cycle["admissions"] == [
        [u, cut(u), load[u]] for u in sorted(CREW) if load[u]
    ]
    end, sent = clear(cycle["paid"], cycle["final"], load)
    assert end == ready
    assert all(sent[u, v] == 1 for u in CREW for v in roster[u][0])
    # The same cost at B breaks the matched-door and zero-current conditions.
    other = bonds["arms"]["all_at_B"]
    assert other["admissions"] == [[B, cut(B), 15]]
    end, paid = clear(other["paid"], other["final"], {B: 15})
    assert end != ready and paid[B, N] - paid[N, B] == 4
    counts = [len(bytes.fromhex(other["paid"].get(str(v), ""))) for v in BUYER.values()]
    assert counts == [0, 3, 6]

    drives, turns = {}, {}
    for u, name in ((A, "A"), (B, "B"), (N, None)):
        if name is None:
            shot = nearby["periods"][str(u)]
            assert shot["admission"] == [u, cut(u), DOSE]
            words = shot["paid"]
        else:
            shot = old["period"][name]
            words = shot["observations"]
        end, sent = clear(words, shot["final"], {u: DOSE})
        assert end == ready
        drives[u] = words
        h = {v: sent[v, roster[v][0][0]] for v in CREW}
        assert all(sent[v, w] == h[v] for v in CREW for w in roster[v][0])
        turns[u] = h

    assert [[turns[v][u] for u in (A, N, B)] for v in (A, N, B)] == [
        [1548, 18, 6],
        [18, 1773, 591],
        [6, 591, 1541],
    ]
    for left, n in ((A, 6), (N, 591)):
        for source, target in ((left, B), (B, left)):
            v = BUYER[target]
            ticket = bytes.fromhex(cycle["paid"][str(v)])
            assert len(ticket) == 1 and 3 <= ticket[0] < 6
            assert roster[v][1][ticket[0] - 3] == target
            assert bytes.fromhex(drives[source][str(v)]) == ticket * n
            assert turns[source][target] == n

    # Symmetric response in a different charge scale. The only mismatch in
    # the distributed control is a potential step across N--B at zero net.
    d = {u: Fraction(1) if u == B else Fraction(1, 2) for u in CREW}
    q = {u: 1 / (2 * d[u]) for u in CREW}
    assert q[A] == q[N] == 2 * q[B] == 1
    for u in turns:
        for v in turns:
            kernel = 2 * d[v] * turns[u][v] * d[u]
            assert kernel == 2 * d[u] * turns[v][u] * d[v]
            assert kernel * q[u] == d[v] * turns[u][v]
    for left, n in ((A, 6), (N, 591)):
        path = PATH[PATH.index(left) :]
        error = sum(abs(d[u] - d[v]) * n for u, v in zip(path, path[1:]))
        assert error == n * abs(d[left] - d[B])
        assert error / abs(n * d[B]) == abs(q[B] / q[left] - 1) == Fraction(1, 2)

    # On the actual single catches the crossed outlets get no raw payments.
    # The reciprocal door calibration accounts for the entire small reading.
    for source, target in (("A", B), ("B", A)):
        out = BUYER[target]
        h = turns[target] | {v: DOSE * int(v == out) for v in exits}
        assert all(3 * h[u] == sum(h[v] for v in roster[u][0]) for u in CREW)
        trial = old["singles"]["flight/" + source]
        assert not trial["observations"].get(str(out))
        before, after = (REF["survey"](trial[k], roster) for k in ("initial", "final"))
        assert REF["correction"](h, roster, before, after) == 6


def main():
    load = REF["load"]
    old = load(PICKUP / "books.json.gz")
    nearby = load(PICKUP / "adjacent.json.gz")
    bonds = load(BONDS / "books.json.gz")
    original = load(PICKUP.parent / "reset.json.gz")
    assert set(old) == set(nearby) == set(bonds) == {"0/0", "0/1", "1/0", "1/1"}
    for key in old:
        panel(old[key], nearby[key], bonds[key], original[int(key[0])])
    print("Four panels. Cross receipts A/B = 6 each and N/B = 591 each.")
    print("Single A/B catches. Raw 0 each, door correction", Fraction(6, DOSE), "each.")
    print("Fifteen at B instead of the distributed control gives 4 net B to N.")
    print("Reciprocal half account reaches relative error 1/2 on the N to B bond.")


if __name__ == "__main__":
    main()
