"""Verify all endpoint words, two-source controls and the free catcher's threshold test."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H, C, A, B = 32676887, 32676882, 32676884, 32676880
M, N = 32674317, 32676893


def words(book, u):
    return bytes.fromhex(book.get(str(u), ""))


def tickets(book, charts):
    sent, received = Counter(), Counter()
    for name, raw in book.items():
        u = int(name)
        assert raw
        doors, payers = charts[name]
        for code in bytes.fromhex(raw):
            if code < 3:
                sent[u, doors[code]] += 1
            else:
                assert 3 <= code < 3 + len(payers)
                received[payers[code - 3], u] += 1
    assert sent == received
    return sent


def verify_circuit(book, charts, inventory, ready):
    """Check each local payment at its actual position among that writer's receipts."""
    tickets(book, charts)
    for name in book:
        u = int(name)
        for code in words(book, u):
            if code < 3:
                assert inventory[u] >= 2 and code == ready[u]
                inventory[u] -= 1
                ready[u] = (code + 1) % 3
            else:
                inventory[u] += 1


def bid(probe, u, charts, stock, ready):
    assert [status for status, _ in probe] == [8] * max(0, 2 - stock) + [0]
    assert all(not book for _, book in probe[:-1])
    v = charts[str(u)][0][ready]
    assert tickets(probe[-1][1], charts) == {(u, v): 1}
    return len(probe) - 1


def verify(row, phase, p, q, mode, charts, offsets):
    source = [A] * p + [B] * q
    if mode == "reverse":
        source.reverse()
    doors = {u: charts[str(u)][0] for u in (H, A, B, C)}
    state = Counter({u: 1 for u in doors})
    ready = Counter({u: doors[u].index(H) for u in (A, B)})
    ready[H] = (doors[H].index(C) - phase) % 3
    ready[C] = doors[C].index(M)
    if mode == "bypass":
        assert row["grants"] == [v for u in source for v in doors[u]]
        assert row["incoming"] == {}
    else:
        assert row["grants"] == [u for u in source for _ in range(3)]
        assert tickets(row["incoming"], charts) == Counter(
            (u, v) for u in source for v in doors[u]
        )
        assert [charts[str(H)][1][w - 3] for w in words(row["incoming"], H)] == source
    state.update(row["grants"])
    verify_circuit(row["incoming"], charts, state, ready)
    assert state[H] == 1 + p + q
    assert all(state[u] == 1 for u in (A, B, C))
    free, free_ready = state.copy(), ready.copy()
    status, forward = row["forward"]
    assert status == 8
    expected = [doors[H][(ready[H] + j) % 3] for j in range(p + q)]
    assert tickets(forward, charts) == Counter((H, v) for v in expected)
    verify_circuit(forward, charts, state, ready)
    assert state[H] == 1
    status, out = row["out"]
    expected_out = [M, N][: expected.count(C)]
    assert status == 8 and expected.count(C) <= 2
    assert tickets(out, charts) == Counter((C, v) for v in expected_out)
    verify_circuit(out, charts, state, ready)
    assert state[C] == 1
    held_prices = [
        bid(probe, u, charts, state[u], ready[u])
        for u, probe in zip((M, N), row["bids"], strict=True)
    ]
    assert (held_prices == [1, 1]) == (p + q >= phase + 4)
    verify_circuit(row["natural"], charts, free, free_ready)
    assert all(0 <= n <= 1 for n in free.values())
    assert sum(free.values()) == sum(state.values()) == 4 + 3 * (p + q)
    free_prices = [
        bid(probe, u, charts, free[u], free_ready[u])
        for u, probe in zip((M, N), row["natural_bids"], strict=True)
    ]
    local = []
    for probe, holding, door in zip(
        row["distributor"],
        (1, state[C], free[C]),
        (doors[C].index(M), ready[C], free_ready[C]),
        strict=True,
    ):
        price = bid(probe, C, charts, holding, door)
        assert price in (1, 2)
        (paid_side,) = words(probe[-1][1], C)
        local.append((2 - price + offsets[C][paid_side]) % 3)
    for after, book in zip(local[1:], (forward, row["natural"]), strict=True):
        received = sum(x >= 3 for x in words(book, C))
        assert (after - local[0]) % 3 == received % 3
    return held_prices, free_prices


def check():
    calibration = HERE.parents[2] / "charge"
    q, offsets = run_path(str(calibration / "read.py"))["calibrate"](
        json.loads(gzip.decompress((calibration / "books.json.gz").read_bytes()))
    )
    assert q[C] == q[A] == q[B] == 1 and all(q.get(u, 0) == 0 for u in (H, M, N))
    panels = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert len(panels) == 2
    for priority, panel in enumerate(panels):
        rows, charts = panel["rows"], panel["charts"]
        for doors, payers in charts.values():
            assert len(doors) == len(set(doors)) == 3
            assert payers == sorted(payers, reverse=bool(priority))
            assert set(payers) <= set(doors)
        assert len(rows) == 252
        prices = {}
        for phase in range(3):
            for total in range(7):
                for p in range(total + 1):
                    q = total - p
                    source = rows[f"{phase}/{p}/{q}/sources"]
                    for mode in ("sources", "reverse", "bypass"):
                        row = rows[f"{phase}/{p}/{q}/{mode}"]
                        prices[phase, p, q] = verify(
                            row, phase, p, q, mode, charts, offsets
                        )
                        for k in (
                            "forward",
                            "out",
                            "bids",
                            "natural",
                            "natural_bids",
                            "distributor",
                        ):
                            assert row[k] == source[k]
                    # The mounted station responds only to the total admission.
                    reference = rows[f"{phase}/0/{total}/sources"]
                    assert all(
                        reference[k] == source[k] for k in ("forward", "out", "bids")
                    )
        assert prices[1, 2, 2][0] == prices[1, 1, 3][0] == [1, 2]
        assert prices[1, 1, 4][0] == prices[1, 5, 0][0] == [1, 1]
        assert prices[2, 3, 0][1] == prices[2, 0, 3][1] == [1, 1]
        assert prices[2, 2, 1][1] == prices[2, 1, 2][1] == [1, 2]
        for p, q in ((3, 0), (0, 3), (1, 2), (2, 1)):
            feed = rows[f"2/{p}/{q}/sources"]["natural"]
            incoming = [charts[str(C)][1][x - 3] for x in words(feed, C) if x >= 3]
            assert incoming == [H] * (2 if min(p, q) == 0 else 1)
            emitted = [charts[str(C)][0][x] for x in words(feed, C) if x < 3]
            assert emitted == ([M, N] if min(p, q) == 0 else [M])
    print("504 native exposures. The mounted pair first appears at 4, 5 or 6 payments.")
    print("Free phase 2 at total 3: two catches at both ends, one at both mixtures.")
    print(
        "Direct funding predicts every fresh bilateral word and task price in each replay."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
