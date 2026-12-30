"""Check bilateral books, age brackets, prices, inventories and old-order controls."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
A, B, M, W, K, BUYER, load, ordinary, incoming = (
    BASE[n] for n in ("A", "B", "M", "W", "K", "PAYEE", "load", "read", "incoming")
)
X, L, R, D, T = 32676889, 32676876, 32676866, 32676891, 32676884
RIGHT = 32674325


def manual(roster, start, grants, actions, words):
    """Each (payer, collect) is one native issue; a (None, station) recovers a unit."""
    state = {u: list(value) for u, value in start.items()}
    for u, n in grants.items():
        state[u][0] += n
    result = {}
    for u, setting in actions:
        if u is None:
            assert state[setting][0] >= 1
            state[setting][0] -= 1
            continue
        stock, door = state[u]
        assert stock >= 2
        v = roster[u][0][door]
        state[u] = [stock - 1, (door + 1) % 3]
        state[v][0] += int(not setting)
        result.setdefault(str(u), bytearray()).append(door)
        result.setdefault(str(v), bytearray()).append(3 + roster[v][1].index(u))
    assert {u: data.hex() for u, data in result.items()} == words
    return {u: tuple(value) for u, value in state.items()}


def listen(stages, roster, watch, motor, ack):
    seq = (
        ("before", "capture", "ack", "inside", "probe")
        if ack
        else ("before", "capture", "inside", "release")
    )
    tape = bytes.fromhex("".join(stages[name].get(str(watch), "") for name in seq))
    mark = 3 + roster[watch][1].index(motor)
    release = roster[watch][0].index(A)
    if ack:
        start = tape.index(3 + roster[watch][1].index(A))
        stop = tape.index(release)
    else:
        start, stop = (k for k, op in enumerate(tape) if op == release)
    assert start < stop and tape.count(mark) == 6
    return tape[start + 1 : stop].count(mark)


def check(ack):
    archive = load(HERE / ("ack.json.gz" if ack else "books.json.gz"))
    original = load(HERE.parent / "reset.json.gz")
    assert len(archive) == len(original) == 2
    watch, motor = (D, T) if ack else (X, L)
    for panel, prior in zip(archive, original, strict=True):
        roster = {int(u): v for u, v in panel["roster"].items()}
        for u in set(panel["roster"]) & set(prior["roster"]):
            assert panel["roster"][u] == prior["roster"][u]
        rows = panel["rows"]
        assert set(rows) == {
            f"{c}/{bid}/{age}" for c in (0, 1) for bid in range(3) for age in range(7)
        }
        if ack:
            assert panel["historian_off"] == {str(i): {} for i in range(7)}
        endpoint = None
        prices = {}
        prefixes = {}
        for c in (0, 1):
            old = prior["tests"]["flight"]["A" if c else ""]
            for age in range(7):
                results = []
                for bid in range(3):
                    stages = rows[f"{c}/{bid}/{age}"]
                    expected = {
                        "before",
                        "capture",
                        "inside",
                        "probe",
                        "bid",
                        "close",
                        "restore",
                        "report",
                        "ack" if ack else "release",
                    }
                    assert set(stages) == expected
                    order = (
                        ("before", "capture", "ack", "inside")
                        if ack
                        else ("before", "capture", "inside")
                    )
                    sites = set().union(*(stages[k] for k in order))
                    prefix = {
                        u: "".join(stages[k].get(u, "") for k in order) for u in sites
                    }
                    reference = prefixes.setdefault((c, bid), prefix)
                    different = {
                        u
                        for u in sites | set(reference)
                        if prefix.get(u) != reference.get(u)
                    }
                    expected_difference = {str(watch)} if age and (ack or c) else set()
                    assert different == expected_difference
                    first = {int(u): tuple(t) for u, t in old["first"].items()}
                    state = {
                        u: first.get(u, (0, 0)) for u in roster.keys() | first.keys()
                    }
                    assert state[motor] == (0, 0)
                    state[motor] = (1, 0)

                    def ticks(state, name, n):
                        return manual(
                            roster,
                            state,
                            {motor: 3 * n},
                            [(motor, True)] * (3 * n),
                            stages[name],
                        )

                    state = ticks(state, "before", 6 - age)
                    assert stages["capture"] == old["capture"]
                    state = ordinary(
                        roster, state, [32670726] if c else [], stages["capture"]
                    )
                    assert state[A][0] == c
                    if ack:
                        actions = [(A, True), (A, True)]
                        refund = (None, A)
                        actions.extend(
                            [refund, (A, True)] if c else [(A, True), refund]
                        )
                        state = manual(roster, state, {A: 4}, actions, stages["ack"])
                        assert incoming(roster, D, stages["ack"]) == [A]
                        assert state[A][0] == c and state[A][1] == first[A][1]
                    state = ticks(state, "inside", age)
                    assert str(A) not in stages["inside"]
                    if c or ack:
                        assert listen(stages, roster, watch, motor, ack) == age
                    if not ack:
                        state = manual(
                            roster,
                            state,
                            {X: 3},
                            [(X, True), (X, True), (X, False)],
                            stages["release"],
                        )
                        # Compare the canonical probe after replacing its paid D -> A inlet.
                        expected_probe = old["probe"].copy()
                        expected_probe.pop(str(D))
                        original_at_a = bytes.fromhex(expected_probe.pop(str(A)))
                        assert original_at_a[0] == 3 + roster[A][1].index(D)
                        if original_at_a[1:]:
                            expected_probe[str(A)] = original_at_a[1:].hex()
                        assert stages["probe"] == expected_probe
                    else:
                        assert stages["probe"] == old["probe"]
                    state = ordinary(
                        roster, state, [D, RIGHT] if ack else [RIGHT], stages["probe"]
                    )
                    obid, oclose, routes = old["tests"][bid]
                    assert [stages["bid"], stages["close"]] == [obid, oclose]
                    state = ordinary(roster, state, [M] * bid, stages["bid"])
                    state = ordinary(roster, state, [K], stages["close"])
                    heard = incoming(
                        roster, W, stages["probe"], stages["bid"], stages["close"]
                    )
                    ok = heard == [M, K]
                    assert ok or heard == [K]
                    assert incoming(roster, BUYER, stages["close"]) == (
                        [W] if ok else []
                    )
                    results.append(ok)
                    assert stages["restore"] == routes["B" if c else "AB"]
                    state = ordinary(
                        roster,
                        state,
                        [B, M if c else A],
                        stages["restore"],
                        lane=int(ok),
                    )
                    if bid == 2 - c:
                        if endpoint is None:
                            endpoint = state
                        assert state == endpoint
                        assert incoming(roster, 32674317, stages["restore"]) == [
                            32674328
                        ]
                        assert incoming(roster, 32676871, stages["restore"]) == [
                            32676868
                        ]
                    signal = c and bid == 1 and age % 2
                    if signal:
                        manual(
                            roster,
                            state,
                            {watch: 1},
                            [(watch, False)],
                            stages["report"],
                        )
                        recipient = 32676874 if ack else R
                        assert incoming(roster, recipient, stages["report"]) == [watch]
                    else:
                        assert stages["report"] == {}
                assert results == sorted(results)
                prices[c, age] = results.index(True)
        assert all(prices[0, i] == 2 and prices[1, i] == 1 for i in range(7))
    print(
        ("Acknowledged" if ack else "Direct"),
        "holds 0–6, all original W prices, restoration and odd reports verified.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] == ["--direct"]:
        check(False)
    elif not sys.argv[1:]:
        check(False)
        check(True)
    else:
        raise SystemExit(
            "Use no arguments for both panels or --direct for the direct panel."
        )
