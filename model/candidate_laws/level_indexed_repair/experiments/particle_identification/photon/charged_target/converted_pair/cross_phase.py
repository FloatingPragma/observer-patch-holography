"""Cross three independently assayed donors onto both landings of one five-site reader."""

from collections import Counter, defaultdict
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T, B, D = 32676884, 32676891, 32676894
A, N = 32676979, 32676893
Y, V, M, C, Z = 32676982, 32676977, 32676880, 32676887, 32676882
P, K = 32674317, 32674318
CORE = (Y, V, M, C, Z)
LEAD = (T, A, B, D, N)
ROUTES = {
    (B, Y): (B, T, A, Y),
    (B, Z): (B, D, N, Z),
    (T, Y): (T, A, Y),
    (T, Z): (T, B, D, N, Z),
    (D, Y): (D, B, T, A, Y),
    (D, Z): (D, N, Z),
}


def take(width, readout):
    """Return raw receipts, source and detector prices, and framed receiver words."""
    drive = run_path(str(HERE / "drive.py"))
    lab, price = drive["LAB"], drive["EXP"]["assay"]
    mesh, ids, starts = drive["mount"](width, 1, "blank", "V-first")
    assert not starts
    stock = mesh.stock.copy()
    for u in LEAD:
        stock[ids[u]] = 1
    out = {}
    for (source, destination), route in ROUTES.items():
        hand = mesh.hand.copy()
        for u, v in zip(route, route[1:]):
            assert u not in CORE
            hand[ids[u]] = lab["peers"](u).index(v)
        cold = lab["SP"]["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
        assert cold.settled and not lab["book"](cold)
        sites = sorted(set(route) | set(CORE))

        def panels(b):
            return {str(u): price(b, ids, u) for u in sites}

        row = {"route": list(route), "opening": panels(cold), "arms": {}}
        for label, grants in (("blank", []), ("source", [ids[source]])):
            bank = lab["reserve"](cold, grants)
            lab["admit"](bank, grants, limit=0)
            donor = price(bank, ids, source)
            bank.advance()
            assert bank.settled
            words = {str(u): t for u, t in lab["book"](bank).items()}
            row["arms"][label] = {
                "donor": donor,
                "words": words,
                "cut": panels(bank),
                "receiver": readout(bank, ids),
            }
        out[f"{source}/{destination}"] = row
    return out


def verify(data):
    """Archive-only verification; all comparisons use raw bids or physical words."""
    phase = run_path(str(HERE / "phase_read.py"))
    drive = phase["DRIVE"]
    meter = drive["Detector"]([], "V-first")
    q, offset, peers = (drive[k] for k in ("Q", "OFFSET", "peers"))
    assert [q.get(u, 0) for u in (T, D, B, Y, Z)] == [1, 2, 0, 2, 1]

    assert set(data) == {f"{u}/{v}" for u, v in ROUTES}
    dark, by_site = set(), defaultdict(set)
    drifts = {}
    for (source, dest), route in ROUTES.items():
        row = data[f"{source}/{dest}"]
        assert row["route"] == list(route)
        assert set(route[:-1]).isdisjoint(CORE) and P not in route
        sites = set(route) | set(CORE)
        assert set(map(int, row["opening"])) == sites
        cold = {u: meter.price(row["opening"][str(u)], u) for u in sites}
        assert all(cold[u][0] == int(u not in (Y, Z, M)) for u in sites)
        assert [peers(u)[cold[u][1]] for u in CORE] == [V, M, 32674313, M, C]
        assert set(row["arms"]) == {"blank", "source"}
        phases = {}
        for name, arm in row["arms"].items():
            active = name == "source"
            n, h = cold[source]
            assert meter.price(arm["donor"], source) == (n + int(active), h)
            events = defaultdict(bytearray)
            state = cold.copy()
            state[source] = n + int(active), h
            charge = Counter({source: q.get(source, 0) * int(active)})
            if active:
                for u, v in zip(route, route[1:]):
                    s, k = state[u]
                    m, j = state[v]
                    assert s >= 2 and peers(u)[k] == v
                    op, got = k, 3 + meter.priority(v).index(u)
                    events[u].append(op)
                    events[v].append(got)
                    state[u] = (s - 1, (k + 1) % 3)
                    state[v] = (m + 1, j)
                    charge[u] -= q.get(v, 0)
                    charge[v] += q.get(v, 0)
            assert arm["words"] == {str(u): w.hex() for u, w in events.items()}
            assert set(map(int, arm["cut"])) == sites
            assert {u: meter.price(arm["cut"][str(u)], u) for u in sites} == state
            for u, (s, k) in state.items():
                m, h = cold[u]
                f = offset.get(u, (0, 0, 0))
                assert s - m == int(active and u == dest)
                assert (q.get(u, 0) * (s - m) + f[k] - f[h] - charge[u]) % 3 == 0
            assert (
                charge[dest] % 3 == q[dest] * active
                and sum(charge.values()) % 3 == q.get(source, 0) * active % 3
            )
            word = arm["receiver"]
            phases[name] = phase["peak"](word)
            if active:
                by_site[dest].add(word)
            else:
                dark.add(word)
        drift = (phases["blank"] - phases["source"]) % 144
        assert drift == {Y: 1, Z: 55}[dest]
        drifts[source, dest] = drift
    assert len(dark) == len(by_site[Y]) == len(by_site[Z]) == 1
    assert by_site[Y].isdisjoint(by_site[Z]) and dark.isdisjoint(
        by_site[Y] | by_site[Z]
    )
    return drifts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run with assertions and no arguments.")
    readout = run_path(str(HERE / "phase.py"))["readout"]
    data = take(3, readout)
    assert data == take(4, readout)
    print("Six crossed releases with six matched blanks on each collar.", verify(data))
