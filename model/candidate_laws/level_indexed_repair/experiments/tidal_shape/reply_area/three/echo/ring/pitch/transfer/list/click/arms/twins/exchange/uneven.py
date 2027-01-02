"""Freeze the prediction before measuring two uneven sequences of pulses."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fit.py"))
PREDICTION = "307deed66d536fddea3b29d353b1bbd895a66dc9e754700d49049acf56d3728b"


def cases():
    return product(
        (False, True),
        (3, 11),
        (0, 1),
        (0, 1),
        (0, 1),
        ("000", "001", "010", "011", "100", "101", "110", "111"),
    )


def orders(s, a, c, n, bits):
    base = 30 + 3 * s
    d = (2 * a - 1) * c
    agenda = {
        u: [(base * (2 if u in (8, 23) else 1), v)]
        for u, v in zip(F["U"][1:-1], (1, 1, 1, 1, 1 + d, 1 - d), strict=True)
        if v
    }
    # Regular response windows with unequal gaps, then stagger both relays.
    delays = (((0, 0), (11, 11), (46, 46)), ((0, 0), (31, 33), (51, 48)))[n]
    for (x, y), b in zip(delays, bits, strict=True):
        agenda[8].append((114 + 6 * s + x, 1))
        agenda[23].append((117 + 6 * s + y + int(b), 1))
    return agenda


def stop_at(s, n, i):
    return 42 + 2 * s + ((0, 4, 16), (0, 12, 18))[n][i]


def forecast(case, flight=1):
    pr, s, a, c, n, bits = case
    raw, r, paid, reserve, dates, _ = F["forecast"](
        *case, orders(s, a, c, n, bits), flight
    )
    b = bytes.fromhex(raw[0])
    stopped = []
    positions = [j + 1 for j, x in enumerate(b) if x >= 3]
    for i in range(3):
        k = stop_at(s, n, i)
        stop = positions[k - 1]
        price = reserve[stop]
        assert (stop - k) % 3 == 0
        stopped.append([stop, bytes(z % 3 for z in range(price)).hex(), 8])
    return [list(case), raw, r[0], r[7], sorted(paid), stopped]


def predicted():
    rows = [forecast(case) for case in cases()]
    h = sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
    print(len(rows), "predictions", h, flush=True)
    assert h == PREDICTION
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    predicted()
