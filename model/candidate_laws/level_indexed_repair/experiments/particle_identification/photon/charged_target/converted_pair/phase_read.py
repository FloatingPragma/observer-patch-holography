"""Recover the phase from P alone and predict it independently from paid tickets."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DRIVE = run_path(str(HERE / "drive_read.py"))
Detector, peers, inbound, load = (
    DRIVE[k] for k in ("Detector", "peers", "inbound", "load")
)
Y, V, M, C, Z, P, K = (DRIVE[k] for k in ("Y", "V", "M", "C", "Z", "P", "J"))
PATH = (Y, V, M, C, Z)
H = dict(zip(PATH, (1, 3, 8, 21, 55), strict=True))
PERIOD = 144


def peak(raw):
    """Return the zero-based shot of the unique hit after 21 closing receipts."""
    hit, close = (3 + inbound(P).index(u) for u in (Z, K))
    shots = []
    count = 0
    for word in bytes.fromhex(raw):
        if word == close:
            shots.append(count)
            count = 0
        else:
            assert word == hit
            count += 1
    assert count == 0 and len(shots) == 21 + 2 * PERIOD
    first, second = shots[21 : 21 + PERIOD], shots[21 + PERIOD :]
    assert first == second and sum(first) == 1
    return first.index(1)


def potential(u, stock, door):
    return H[u] * stock + sum(H[u] - H.get(v, 0) for v in peers(u)[:door])


def structure():
    assert set(peers(P)) & set(PATH) == {Z}
    assert P in peers(K) and set(peers(K)).isdisjoint(PATH)
    for u in PATH:
        assert len(peers(u)) == 3
        assert (3 * H[u] - sum(H.get(v, 0) for v in peers(u))) % PERIOD == 0

    # One extra admission moves through full workers until it leaves the path.
    def step(hand):
        h = list(hand)
        u = Y
        while u in H:
            i = PATH.index(u)
            v = peers(u)[h[i]]
            h[i] = (h[i] + 1) % 3
            u = v
        return tuple(h), u == P

    states = set(product(range(3), repeat=len(PATH)))
    transitions = {s: step(s) for s in states}
    recurring = states
    transients = 0
    while True:
        image = {transitions[s][0] for s in recurring}
        if image == recurring:
            break
        recurring = image
        transients += 1
    assert transients == 21 and len(recurring) == PERIOD
    assert sum(transitions[s][1] for s in recurring) == 1
    phases = {
        sum(potential(u, 1, h) for u, h in zip(PATH, s)) % PERIOD for s in recurring
    }
    assert len(phases) == PERIOD
    for s, (t, _) in transitions.items():
        assert (
            sum(potential(u, 1, j) - potential(u, 1, i) for u, i, j in zip(PATH, s, t))
            - 1
        ) % PERIOD == 0


def verify():
    structure()
    db = load(HERE / "phase.json.gz")
    base = {key: peak(word) for key, word in db["baselines"].items()}
    assert set(base) == {
        f"{t}/{c}" for t in (1, -1) for c in ("flight", "blank", "last")
    }
    original = load(HERE / "drive.json.gz")
    for key in base:
        assert db["flights"][key] == original["flights"][key]
    for u in PATH:
        doses = (1, 2, 4, 6, 8, 12, 55, 143) if u in (Y, Z) else (1,)
        for n in doses:
            w = db["standards"][f"{u}/{n}"]
            assert (base["1/blank"] - peak(w)) % PERIOD == n * H[u] % PERIOD

    measured = {}
    assert len(db["trials"]) == 18
    for key, cuts in db["trials"].items():
        turn, case, a, n = key.split("/")
        source = f"{turn}/{case}"
        route = DRIVE["route"](db, int(turn), case)
        d = Detector(route, "V-first")
        initial = {u: d.price(db["prices"][source][str(u)], u) for u in PATH}
        for cut, row in cuts.items():
            states = {u: d.price(row["prices"][str(u)], u) for u in PATH}
            ingress = Counter()
            balance = Counter()
            for u in PATH:
                for word in bytes.fromhex(row["books"].get(str(u), "")):
                    if word < 3:
                        balance[u] -= 1
                    else:
                        payer = d.priority(u)[word - 3]
                        balance[u] += 1
                        if payer not in H:
                            ingress[u] += 1
            for u in PATH:
                assert states[u][0] - initial[u][0] == balance[u]
            if cut != "final":
                u, credit = map(int, cut.split("/"))
                assert states[u][0] == credit and states[u][1] == initial[u][1]
                assert all(x >= 3 for x in bytes.fromhex(row["books"][str(u)]))
            change = sum(
                potential(u, *states[u]) - potential(u, *initial[u]) for u in PATH
            )
            paid = sum(H[u] * k for u, k in ingress.items())
            shift = (base[source] - peak(row["receiver"])) % PERIOD
            assert shift == change % PERIOD == paid % PERIOD
            measured[key, cut] = shift

    for u, a, n in ((Y, 3, 0), (Z, 0, 5)):
        for turn in (1, -1):
            for receipt in (1, 2):
                key = f"{turn}/flight/{a}/{n}"
                assert measured[key, f"{u}/{receipt}"] == H[u] * receipt % PERIOD
    return db, measured


if __name__ == "__main__":
    assert __debug__
    db, measured = verify()
    print(
        len(measured),
        "science cuts and",
        len(db["standards"]),
        "physical standards agree with P's phase.",
    )
