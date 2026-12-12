"""Exchange the recorded lower with a vacancy across two neutral rings."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from .....ring_reference import measure as ring

OUT = Path(__file__).with_name("readings.json")
V, U, L, D = 0, 4, 5, 6
N = (0, 1, 1, 1, 1, 1, 2)
Q = ring.native.Q
A, B = ring.FACES
PARK = [(A[5], 1553752690), (B[5], 1553752645)]
EDGES = ring.EDGES + PARK
ROUTE = [(A[1], A[0]), (A[0], B[0]), (B[0], B[5]), (A[0], B[0]), (A[1], A[0])]


def preparation(target, withhold):
    """Fresh double and vacancy at each opening. Keep the two no-current records."""
    w = {
        x: v
        for face in (A, B)
        for x, v in zip(face, [V, D, 1, 2, 3, target], strict=True)
    }
    w.update({x: V for _, x in PARK})
    assert ring.active(w) == [(f[0], f[1]) for f in (A, B)]
    faces = [B] if withhold else [A, B]
    p = F(0)
    for terms in product(ring.STRICT, repeat=len(faces)):
        if any(t[2] for t in terms):
            continue
        weight = F(1)
        for x, y, change, coin, contrast, twice in terms:
            assert (x, y, change, contrast, twice) == (L, U, 0, 2, -1)
            assert coin in (0, 1)
            weight *= F(twice**2, 4)
        p += weight
    for f in faces:
        w[f[1]], w[f[0]] = L, U
    return w, p


def contact(w, edge):
    """Sharp contrast and twice the dressed odd probability."""
    x, y = (w[i] for i in edge)
    return (N[x] - N[y]) ** 2, int(x != y)


def read(w, e):
    links = []
    for face in (A, B):
        values = [contact(w, pair) for pair in ring.support.walk(face)]
        c, o = zip(*values, strict=True)
        links.append(
            dict(
                squared_contrast=list(c),
                twice_odd=list(o),
                mean=str(8 * sum(c) + F(sum(o), 2)),
            )
        )
    # Only the main rings, bridge and parking links are open. The latter carry
    # zero field whenever this reader is used. Their contact terms are separate.
    assert not any(e[-2:])
    r = ring.gradient(w)
    costs = [ring.work(r[i : i + 6, :]) for i in (0, 6)]
    field = ring.ElectricField(EDGES, dict(zip(EDGES, e, strict=True)), faces=(A, B))
    assert field.divergence() == {x: Q[v] for x, v in w.items()}
    trace = [[], []]
    for _ in range(3):
        assert field.read(*ring.BRIDGE) == r[-1]
        for f, t in zip((A, B), trace, strict=True):
            t.append(field.read(f[0], f[1]))
        field.step()
    for t, i in zip(trace, (0, 6), strict=True):
        assert (3 * t[0] - 4 * t[1] + 3 * t[2]) / 2 == r[i]
    assert sum(costs) + r[-1] ** 2 / 36 == ring.work(r)
    return dict(
        stocks=[[w[x] for x in f] for f in (A, B)],
        parked=[w[x] for _, x in PARK],
        loads=[sum(N[w[x]] for x in f) for f in (A, B)],
        charge_thirds=[sum(Q[w[x]] for x in f) for f in (A, B)],
        strict_if_released=[list(edge) for edge in ring.active(w)],
        contacts=links,
        other_contacts=[list(contact(w, edge)) for edge in [ring.BRIDGE, *PARK]],
        electric=dict(
            initial_means=list(map(str, e)),
            bridge_thirds=int(r[-1]),
            entrance_traces=[list(map(str, t)) for t in trace],
            interiors=list(map(str, costs)),
            bridge=str(r[-1] ** 2 / 36),
            stationary=str(ring.work(r)),
            radiation=str(sum(x * x for x in e) / 36 - ring.work(r)),
        ),
    )


def trial(hubs, target=V, withhold=False):
    w, p = preparation(target, withhold)
    e = list(map(F, ring.gradient(w))) + [F(0)] * 2
    inventory = sorted(w.values())

    def exchange(x, y):
        a, b, d = ring.SWAPS[w[x], w[y]]
        w[x], w[y] = a, b
        if (x, y) in EDGES:
            e[EDGES.index((x, y))] += d
        else:
            e[EDGES.index((y, x))] -= d
        return d

    for f, h, (_, park) in zip((A, B), hubs, PARK, strict=True):
        if h == "V" and w[f[0]] == U:
            assert w[f[5]] == w[park] == V
            writes = [exchange(f[0], f[5]), exchange(f[5], park)]
            assert writes == [0, 0]
        assert w[f[0]] == {"U": U, "V": V}[h]
    assert sorted(w.values()) == inventory
    start = read(w, e)
    old = w.copy()
    kicks = [exchange(*edge) for edge in ROUTE]
    old[A[1]], old[B[5]] = old[B[5]], old[A[1]]
    assert w == old and kicks == [3, 3, 3, 0, 0]
    end = read(w, e)
    changes = [
        F(b["mean"]) - F(a["mean"])
        for a, b in zip(start["contacts"], end["contacts"], strict=True)
    ]
    off = sum(
        8 * (b[0] - a[0]) + F(b[1] - a[1], 2)
        for a, b in zip(start["other_contacts"], end["other_contacts"], strict=True)
    )
    undo = [exchange(*edge) for edge in reversed(ROUTE)]
    assert undo == [-x for x in kicks[::-1]] and read(w, e) == start
    return dict(
        keep=str(p),
        before=start,
        after=end,
        signed_writes=kicks,
        ring_changes=list(map(str, changes)),
        both_rings=str(sum(changes)),
        including_bridge_and_parking=str(sum(changes) + off),
    )


def run(collider=None):
    raw = ring.support.OUT.read_bytes()
    data = json.loads(raw)
    ring.check_source(data, collider)
    faces = [n["face"] for n in data["source"]["neighbours"] if not n["abstentions"]]
    assert all(
        any(
            (x, y) in set(ring.support.walk(f)) or (y, x) in set(ring.support.walk(f))
            for f in faces
        )
        for x, y in PARK
    )
    trials = {h: trial(h) for h in ("UU", "UV", "VU", "VV")}
    trials["upper_target"] = trial("UU", target=U)
    trials["double"] = trial("VV", withhold=True)
    for k, t in trials.items():
        for cut in ("before", "after"):
            assert t[cut]["electric"] == trials["UU"][cut]["electric"]
            assert bool(t[cut]["strict_if_released"]) == (k == "double")
    return dict(
        **{k: data[k] for k in ("release", "run", "lead", "manifest_sha256")},
        support_sha256=sha256(raw).hexdigest(),
        faces=[A, B],
        parking_edges=[list(e) for e in PARK],
        route=[list(e) for e in ROUTE],
        primary_terms=ring.STRICT,
        trials=trials,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    result = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert result == OUT.read_text()
    else:
        OUT.write_text(result)
