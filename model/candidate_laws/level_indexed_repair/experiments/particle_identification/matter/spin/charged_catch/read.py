"""Read the same-target signed contrast and decode three settings on paid clocks."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CATCH = HERE.parents[2] / "photon/charged_target/converted_pair"
OLD = run_path(str(CATCH / "opened_x_read.py"))
X, D, N = (OLD[key] for key in ("X", "D", "N"))
peers, slot, load = (OLD[key] for key in ("peers", "SLOT", "load"))
PORTS = tuple(peers(X))
PILOTS = dict(zip(PORTS, (32670739, 32676891, 32670725), strict=True))
ORIGINS = {
    "flight": ("flight", X),
    "substitute": ("last", X),
    "diverted": ("flight", N),
    "dark": ("blank", X),
}


def price(stock, door):
    return [2 - stock, door, slot(X, PORTS[door])]


def clocks(stage):
    return {int(u): (a, b, bytes.fromhex(w)) for u, (a, b, w) in stage.items()}


def continue_clocks(first, second):
    for u, (a, b, word) in first.items():
        issues = sum(v < 3 for v in word)
        assert second[u][:2] == (a + issues, b + len(word) - issues)


def prepare(stage, grants, turns):
    # Reconstruct work deltas at every funded or paid home.
    delta = Counter(grants)
    assert stage[X][2] == bytes(turns)
    delta[X] -= len(turns)
    for i, u in enumerate(PORTS):
        n = turns.count(i)
        assert stage[u][2] == bytes([slot(X, u)]) * n
        delta[u] += n
    assert all(not stage[p][2] for p in PILOTS.values())
    return delta


def decode(test):
    selected = []
    for u, p in PILOTS.items():
        # A full cycle of this pilot delivers one closure at its adjacent counter.
        a, _, sent = test[p]
        assert set(peers(p)).intersection({X, *PORTS}) == {u}
        assert sent == bytes((a + j) % 3 for j in range(3))
        raw = test[u][2]
        assert raw and raw[-1] == slot(p, u) != slot(X, u)
        if raw[:-1]:
            assert raw[:-1] == bytes([slot(X, u)])
            selected.append(u)
    assert len(selected) <= 1
    assert test[X][2] == bytes(PORTS.index(u) for u in selected)
    return selected


def main():
    calibration = load(CATCH / "opened_x.json.gz")
    h = OLD["calibrate"](calibration["settings"])
    OLD["flights"](calibration["flights"], h)
    value = OLD["BASE"]["value"]
    rows = load(HERE / "books.json.gz")
    settings = list(product(range(3), (0, 1)))
    assert set(rows) == {f"{s}/{name}" for s in (-1, 1) for name in ORIGINS}
    for sense in (-1, 1):
        contributions = {}
        for name, (case, target) in ORIGINS.items():
            source = rows[f"{sense}/{name}"]
            original = calibration["flights"][f"{sense}/{case}/{target}"]
            filled = int(case != "blank" and target == X)
            arrival, payout = original["arrive"], original["pay"]
            expected = {
                str(X): bytes([payout[3]]).hex() if filled else "",
                str(D): bytes([arrival[3], payout[2]]).hex() if payout else "",
            }
            assert source["opening"] == expected
            initial = OLD["PRICED"](original["clear"], {D, X, N, *PORTS, OLD["B"]})
            assert initial[X] == (filled, 0)
            arms = source["arms"]
            assert set(arms) == {f"{k}/{e}" for k, e in settings}
            for k, e in settings:
                arm = arms[f"{k}/{e}"]
                assert arm["opening"] == price(filled, 0)
                assert len(arm["write"]) == 3 and len(arm["reset"]) == 3 * e
                write, reset, test = (
                    clocks(arm["stages"][a]) for a in ("write", "reset", "test")
                )
                continue_clocks(write, reset)
                continue_clocks(reset, test)
                for u in (X, D):
                    old = bytes.fromhex(source["opening"][str(u)])
                    debit = sum(v < 3 for v in old)
                    assert write[u][:2] == (debit, len(old) - debit)
                delta = prepare(write, arm["write"], list(range(k)))
                assert delta == Counter({X: 1, PORTS[0]: 1, PORTS[1]: 1})
                assert arm["after_write"] == price(1 + filled, k)
                delta.update(
                    prepare(reset, arm["reset"], list(range(k, 3)) if e else [])
                )
                assert delta == Counter(
                    {X: 1, PORTS[0]: 1 + e, PORTS[1]: 1 + e, PORTS[2]: e}
                )
                door = 0 if e else k
                assert arm["before_read"] == price(1 + filled, door)
                contributions[name, k, e] = value(X, (filled + delta[X], door), h)
                assert decode(test) == ([PORTS[door]] if filled else [])
                if e:
                    assert arm["stages"]["test"] == arms["0/1"]["stages"]["test"]
        for lit, blank in (("flight", "diverted"), ("substitute", "dark")):
            for k, e in settings:
                assert contributions[lit, k, e] - contributions[blank, k, e] == -3
    print(
        "X's captured contribution is −3 for every priced door. Filled releases identify 3/3 settings; vacant releases give only closures."
    )
    print(
        "Completing a full paid turn restores identical challenge books for all three settings of each origin and circulation."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
