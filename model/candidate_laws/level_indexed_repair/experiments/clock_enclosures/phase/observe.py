"""What can station 539 learn at its first dispatch? Standard library only."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
PINS = {
    "dispatch": "576e31279020b7fab07f1ecdc59493681b8e64fb9a3391707a918c61311d76c7",
    "four": "3dbb85213040e4b509f99f36b6187127159f716abefde2aa020f5db176ea1d83",
}


def records(panel):
    raw = gzip.decompress((HERE / (panel + ".json.gz")).read_bytes())
    if sha256(raw).hexdigest() != PINS[panel]:
        raise ValueError("Check the native replay")
    return json.loads(raw)


def forecast(supply, at535, at541, at527=None):
    """No target record, opening variant, hand or worker date enters."""
    m = at535[-1]["clock"]["credit"]
    j = at527[-1]["clock"]["credit"] if at527 else 0
    payee = at541[-1]["peer"]
    # Full Level 3 addresses of registers 516 and 542.
    assert payee in (["258", 0], ["271", 0])
    b = int(payee == ["258", 0])
    k = 3 - j - m
    return b, k, k + supply*b


def check(row):
    """Check all three views of 539, from the sector to the ordered payers."""
    supply, reverse, variant, to, *extra = row["opening"]
    books, addresses = row["entries"], row["addresses"]
    b, k, n = forecast(supply, books["535"], books["541"], books.get("527"))
    actual = books["539"]
    clock = actual[-1]["clock"]
    assert clock["credit"] == n and clock["sector"] == n % 3
    assert b == variant
    assert books["541"][-1]["clock"]["credit"] == 1
    senders = []
    if not extra or extra[0] == 539:
        senders.append(522)
    if to == 539:
        senders.append(532)
    assert len(senders) == k
    if b and supply:
        senders.append(542)
    if reverse:
        senders.reverse()
    assert [r["peer"] for r in actual[:-1]] == [addresses[str(u)] for u in senders]
    return b, k, n, clock["sector"], tuple(senders)


def views(panel, reverse=False):
    """Changed supply. At each path weight each possible k equally."""
    selected = [check(row) for row in records(panel) if row["opening"][:2] == [True, reverse]]
    frequencies = Counter((b, k) for b, k, *_ in selected)
    routes = {k for b, k in frequencies}
    assert routes == ({0, 1, 2} if panel == "four" else {1, 2})
    for b, k, n, sector, payers in selected:
        yield b, k, n, sector, payers, F(1, len(routes)*frequencies[b, k])


def basis(panel, column, reverse=False):
    """Two probability laws for a named reading on the calibrated paths."""
    laws = Counter(), Counter()
    for b, _, n, sector, payers, weight in views(panel, reverse):
        outcome = {"click": n == 2, "count": n, "sector": sector, "payers": payers}[column]
        laws[b][outcome] += weight
    assert all(sum(law.values()) == 1 for law in laws)
    return laws


def coupling(sectors, routing=(F(1, 3),)*3, path=F(1, 2)):
    """Recover P(B,k=j) or return None if the measured marginals cannot fit."""
    if len(sectors) != 3 or len(routing) != 3:
        raise ValueError("Three sectors and three possible incoming counts required")
    if not 0 <= path <= 1 or any(min(v) < 0 or sum(v) != 1 for v in (sectors, routing)):
        raise ValueError("Use exact normalized probabilities")
    residual = [F(s) - F(h) for s, h in zip(sectors, routing)]
    q = tuple((F(path) + residual[(j+1) % 3] - residual[j])/3 for j in range(3))
    if all(0 <= p <= h for p, h in zip(q, routing)):
        return q
    return None


def mix(q, reverse=False):
    """Apply a proposed joint preparation to the measured dial outcomes."""
    result = [F(0)]*3
    for b, k, _, sector, _, weight in views("four", reverse):
        result[sector] += 3*weight*(q[k] if b else F(1, 3) - q[k])
    return tuple(result)


def sampled_clock():
    """Exact sector probabilities at multiples of a half step."""
    twice_cos = (2, 1, -1, -2, -1, 1)
    for t in range(6):
        sectors = tuple(F(2 + twice_cos[(t-2*j) % 6], 6) for j in range(3))
        q = coupling(sectors)
        assert q is not None
        assert mix(q) == mix(q, True) == sectors
        yield sectors, q


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for panel in PINS:
        rows = records(panel)
        for row in rows:
            check(row)
        print(panel, len(rows), "forecasts correct")
        for column in ("click", "sector", "count", "payers"):
            a, b = basis(panel, column)
            print(column, len(a.keys() & b.keys()), "common outcomes")
    for probabilities, weights in sampled_clock():
        print("Sectors", *probabilities, "joint weights on B", *weights)
