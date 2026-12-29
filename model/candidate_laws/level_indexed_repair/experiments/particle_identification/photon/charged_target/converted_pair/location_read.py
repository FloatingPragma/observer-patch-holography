"""Check sign positions, probe paths, local dates and the originals received at X."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "joint_read.py"))
EXP = RIG["EXP"]
load, peers, ticket = (EXP[k] for k in ("load", "peers", "ticket"))
T, B, N, D, W, A = (EXP[k] for k in ("T", "B", "N", "D", "W", "A"))
J, X, LEFT, RIGHT = (RIG[k] for k in ("J", "X", "LEFT", "RIGHT"))
Z, C, M, V = 32676882, 32676887, 32676880, 32676977
ORDERS = ("joint", "earlyT", "earlyD")


def stock_and_door(panel):
    state = {}
    for key, (free, cost, payment) in panel.items():
        u = int(key)
        assert not free and cost in (1, 2)
        assert payment == ticket(u, peers(u)[payment[0]])
        state[u] = 2 - cost, payment[0]
    return state


def locations(db, original):
    charge = load(HERE.parents[2] / "charge/books.json.gz")
    q, offsets = EXP["BASE"]["BASE"]["CHARGE"]["calibrate"](charge)
    assert [q.get(i, 0) for i in (T, B, D, N, Z, W, 1940)] == [1, 0, 2, 0, 1, 0, 0]
    opening = stock_and_door(db["panels"]["opening"])
    assert {u for u, (n, _) in opening.items() if n} == {T, B, D}
    for turn, label in product((1, -1), ("far", "near")):
        far = label == "far"
        raw = db["flights"][f"{turn}/{label}"]
        route = EXP["BASE"]["decode_prefix"](raw, 1940 if far else N)
        if far:
            assert raw == original["flights"][f"{turn}/flight"]
            assert route[-5:] == [B, T, B, D, N]
        else:
            assert route == [N, D, N, Z]
        state = opening.copy()
        grants = Counter((1940, W) if far else (N, N))
        for u, (n, h) in opening.items():
            state[u] = n + grants[u], h
        flow = Counter()
        for u, v in zip(route, route[1:]):
            flow[u] -= q.get(v, 0)
            flow[v] += q.get(v, 0)
            if u in state:
                s, h = state[u]
                assert s == 2 and peers(u)[h] == v
                state[u] = 1, (h + 1) % 3
            if v in state:
                s, h = state[v]
                state[v] = s + 1, h
        assert state == stock_and_door(db["panels"][label])
        delta = {}
        for u, (n, k) in opening.items():
            s, h = state[u]
            hand = offsets.get(u, (0, 0, 0))
            delta[u] = (s - n) * q.get(u, 0) + hand[h] - hand[k]
        assert (
            EXP["nonzero"](delta) == EXP["nonzero"](flow) == {T if far else Z: 1, D: 2}
        )


def expected_report(label, first, order, marks):
    """Assemble the expected bilateral words, including held return and tie control."""
    own_date = marks in ("guard", "plain", "silent")
    tape = defaultdict(bytearray)
    masks = Counter()
    if marks in ("plain", "guard"):
        masks.update({C: 3, M: 1, V: 1, A: 4 if marks == "guard" else 0})
    elif marks == "junction":
        masks.update({LEFT[-2]: 2, J: 1})

    def pay(u, v):
        out, inc = ticket(u, v)
        if v == J and first == LEFT[-2]:
            assert inc in (3, 4)
            inc = 7 - inc
        tape[u].append(out + 8 * masks[u])
        tape[v].append(inc + 8 * masks[u])
        masks[v] |= masks[u]

    if own_date:
        pay(C, T)
    if label == "near":
        pay(T, B)
        pay(B, T)
    left_first = order == "earlyT" or (
        order == "joint" and label == "far" and first == LEFT[-2]
    )
    paths = ((T, *LEFT), (D, *RIGHT))
    for path in paths if left_first else reversed(paths):
        for u, v in zip(path, path[1:]):
            pay(u, v)
    pay(J, X)
    return {str(u): v.hex() for u, v in tape.items()}, 1 if left_first else 2


def main():
    original = load(HERE / "joint.json.gz")
    db = load(HERE / "location.json.gz")
    guard = load(HERE / "guard.json.gz")
    target = load(HERE / "target.json.gz")
    for marks in ("plain", "guard", "silent"):
        tag = 0 if marks == "silent" else 8
        a, b = ticket(M, C)
        h, k = ticket(M, V)
        assert (a + 1) % 3 == h and peers(M)[(h + 1) % 3] == LEFT[4]
        assert target["primers"][marks] == {
            str(M): bytes([a + tag, h + tag]).hex(),
            str(C): bytes([b + tag]).hex(),
            str(V): bytes([k + tag]).hex(),
        }
    locations(db, original)
    for name in ("flights", "panels"):
        assert db[name] == guard[name]
    assert len(db["cases"]) == 48 and len(guard["cases"]) == 24
    assert len(target["cases"]) == 72
    for turn, label, first, order in product(
        (1, -1), ("far", "near"), (LEFT[-2], RIGHT[-2]), ORDERS
    ):
        key = f"{turn}/{label}/{first}"
        for armed in (0, 1):
            index = f"{key}/{armed}/{order}"
            row = db["cases"][index]
            expected, tick = expected_report(
                label, first, order, "junction" if armed else "off"
            )
            assert row["books"] == expected
            assert row["written"] == ([J, tick] if armed else None)
            assert row["delivered"] == ([X, 1] if armed else None)
            if armed:
                assert guard["cases"][index] == dict(row, delivered=[J, tick])
        for mode in ("guard", "plain", "silent"):
            case = target["cases"][f"{key}/{mode}/{order}"]
            expected, tick = expected_report(label, first, order, mode)
            assert case["reports"] == expected
            date = [T, 2 if label == "far" else 1]
            pages = {C: [C, 1], T: date, A: date, J: date, X: date}
            if mode == "plain":
                pages.update({A: [A, 1], J: [J, tick], X: [X, 1]})
            assert case["pages"] == {
                str(u): None if mode == "silent" else p for u, p in pages.items()
            }
    print(
        "Both neutral preparations give a joint hit. J dates the left report at 1 or 2."
    )
    print(
        "All 24 guarded target dates at X identify the positive location on the enrolled pair."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
