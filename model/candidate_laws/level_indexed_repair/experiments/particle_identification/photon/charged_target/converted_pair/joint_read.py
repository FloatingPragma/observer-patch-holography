"""Recover joint reporter books from endpoint prices and the two funding choices."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXP = run_path(str(HERE / "read.py"))
T, D, W, B = (EXP[k] for k in ("T", "D", "W", "B"))
peers, ticket, load = (EXP[k] for k in ("peers", "ticket", "load"))
J, X, CLOSE, TRAP = 32674328, 32674335, 32674330, 32674309
LEFT = (32676979, 32676982, 32676977, 32676880, 32674313, 32674318, 32674317, J)
RIGHT = (32676889, 32676866, 32676871, 32676864, 32674305, 32674310, 32674307, J)


def detector(data, block):
    state = {}
    for key, (free, cost, payment) in data.items():
        u = int(key)
        assert not free and cost in (1, 2)
        assert payment == ticket(u, peers(u)[payment[0]])
        state[u] = (2 - cost, payment[0])
    assert set(state) == {*LEFT, *RIGHT, W, TRAP, X, CLOSE}
    for u, (s, _) in state.items():
        assert s == int((u == J and block == J) or u not in (J, W, TRAP, X, block))
    for path in (LEFT, RIGHT, (J, X), (CLOSE, X)):
        for u, v in zip(path, path[1:]):
            assert peers(u)[state[u][1]] == v
    return state


def predict(state, grants):
    stock, hand = ({u: pair[i] for u, pair in state.items()} for i in (0, 1))
    tape = defaultdict(bytearray)

    def pay(u):
        k = hand[u]
        v = peers(u)[k]
        assert stock[u] > 1 and v in stock
        stock[u] -= 1
        hand[u] = (k + 1) % 3
        tape[u].append(k)
        return v, ticket(u, v)[1]

    for u in grants:
        stock[u] += 1
    while any(n > 1 for n in stock.values()):
        # Both probes start on lane zero. Every generation has at most two units
        # and visits only the opposite lane. Within a receiver use its input order.
        payers = [u for u, n in stock.items() if n > 1]
        assert len({u % 2 for u in payers}) == 1
        batch = [pay(u) for u in payers for _ in range(stock[u] - 1)]
        assert 0 < len(batch) <= 2
        for v, code in sorted(batch):
            stock[v] += 1
            tape[v].append(code)
        assert sum(map(len, tape.values())) <= 60
    assert not tape[CLOSE]
    stock[CLOSE] += 1
    v, code = pay(CLOSE)
    assert v == X
    tape[X].append(code)
    return {str(u): t.hex() for u, t in tape.items()}


def main():
    EXP["main"]()
    db = load(HERE / "joint.json.gz")
    original = load(HERE / "books.json.gz")
    assert db["flights"].keys() == original["cases"].keys()
    checked = set()
    for key, row in original["cases"].items():
        turn, case = key.split("/")
        prefix = row["suffix"]
        if case in EXP["LIVE"] or case == "miss":
            arm = "flight" if case == "capture" else case
            prefix = original["prefixes"][f"{turn}/{arm}"]
            prefix += b"".join(bytes(t) for t in row.get("steps", [])).hex()
        assert db["flights"][key] == prefix
        blocks = (None, LEFT[3], RIGHT[3], J) if case == "flight" else (None,)
        for block in blocks:
            setup = detector(db["panels"][str(block)], block)
            state = setup | EXP["panel"](row["final"])
            for probes in ((), (T,), (D,), (T, D)):
                name = f"{key}/{block}/{len(probes)}-{int(D in probes)}"
                checked.add(name)
                reports = db["trials"][name]
                assert reports == predict(state, probes)
                events = bytes.fromhex(reports.get(str(J), ""))
                incoming = EXP["inbound"](J)
                assert Counter(incoming[x - 3] for x in events if x >= 3) == Counter(
                    u for u in (LEFT[-2], RIGHT[-2]) if str(u) in reports
                )
                paid = list(bytes.fromhex(reports[str(X)]))
                sources = [EXP["inbound"](X)[code - 3] for code in paid]
                positive = case in ("flight", "last", "both")
                expected = positive and len(probes) == 2 and block is None
                if block == J:
                    expected = bool(probes)
                assert sources == ([J, CLOSE] if expected else [CLOSE])
                if expected and block is None:
                    assert list(events) == [3, 4, peers(J).index(X)]
                if case in ("blank", "miss") and T in probes:
                    # T's second issue is a positive on the left arm even in the dark.
                    assert bytes.fromhex(reports[str(T)]) == bytes(
                        [peers(T).index(B), ticket(B, T)[1], peers(T).index(LEFT[0])]
                    )
    assert checked == set(db["trials"]) and len(checked) == 104
    print(
        "All 104 reports match. With J empty, X hears J on both sign reports together."
    )
    print(
        "Preloading J makes either single report sufficient. A dark T can reach the left input."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
