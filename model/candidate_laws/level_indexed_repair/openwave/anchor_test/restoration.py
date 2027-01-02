"""Can any nonnegative continuation both deliver W's job and restore the blank?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("collision.py")))
DATA, pay, arrivals = (C[k] for k in ("DATA", "pay", "arrivals"))
A, B, M, W, K, OUT, SIDE, SPILL = (
    C[k] for k in ("A", "B", "M", "W", "K", "OUT", "SIDE", "SPILL")
)
N, Y, Z = 32674335, 32676882, 32674332
STANDARD = "f6428b81551b7ae4966f1ca4460cc723c652cc2c9ee42dec454a9a8384772550"


def load(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest
    first, second = json.loads(decompress(raw))
    return first, second


def launch(chart, panel, key, rule):
    row = panel["tests"]["flight"][key]
    start = {int(u): v for u, v in row["first"].items()}
    assert Y not in start and Z not in start
    stock = Counter({u: v[0] for u, v in start.items()})
    hands = {u: start.get(u, (0, 0))[1] for u in chart}
    rest, flight = pay(chart, (stock, hands, 0), [C["DONOR"][c] for c in key], rule)
    assert flight == row["capture"]
    ready, probe = pay(chart, rest, C["PROBES"], rule)
    return rest, ready, probe


def prefix(chart, ready, target, u, least):
    """Every possible restoring issue list starts with these destinations."""
    assert ready[0][u] == target[0][u] == 1
    d = ready[1][u]
    length = least + (target[1][u] - d - least) % 3
    return [chart[u][0][(d + i) % 3] for i in range(length)]


def obstruction(chart, ready, target, sign):
    assert ready[0][W] == 0
    assert all(ready[0][v] == target[0][v] == 0 for v in (Y, Z))
    # The job needs M -> W. Occupied stations cannot turn on receipt.
    to_w = (chart[M][0].index(W) - ready[1][M]) % 3 + 1
    m = prefix(chart, ready, target, M, to_w)
    r = prefix(chart, ready, target, SIDE, m.count(SIDE))
    n = prefix(chart, ready, target, N, r.count(N))
    assert (len(m), m.count(SIDE), len(r)) == ((3, 1, 3) if sign < 0 else (4, 2, 4))
    assert W in m and N in r and len(n) == 3 and Z in n
    if sign < 0:
        assert SPILL in r and chart[SPILL][0][ready[1][SPILL]] == Y
        assert ready[0][SPILL] == target[0][SPILL] == 1
    return m, r, n


def check(panel, wider):
    assert panel["roster"].items() <= wider["roster"].items()
    assert panel["tests"]["flight"]["AB"]["capture"] == wider["capture"]
    chart = {int(u): entry for u, entry in wider["roster"].items()}
    # Separate ordinary paid receipts establish Y and Z are working contacts.
    rest, _, _ = launch(chart, panel, "AB", (0, True))
    for u, payer, receiver in ((C["DONOR"]["B"], SPILL, Y), (N, N, Z)):
        fill, arms = wider["tests"][str(u)]
        assert not fill and rest[0][u] == 1 and rest[0][receiver] == 0
        end, word = pay(chart, rest, [u] * 3, (0, True))
        assert word == arms[0][0] and end[0][receiver] == 1
        assert arrivals(chart, receiver, word) == [payer]
    found = []
    for sign in (0, -1, 1):
        rule = (sign, True)
        _, blank, probe0 = launch(chart, panel, "", rule)
        funded, bid0 = pay(chart, blank, [M, M], rule)
        won, close0 = pay(chart, funded, [K], rule)
        assert C["purchase"](chart, probe0, bid0, close0)
        target, _ = pay(chart, won, [A, B], rule)
        _, ready, probe = launch(chart, panel, "AB", rule)
        if sign == 0:
            won, close = pay(chart, ready, [K], rule)
            assert C["purchase"](chart, probe, {}, close)
            actual, _ = pay(chart, won, [M, M], rule)
            assert actual == target
            continue
        assert not arrivals(chart, W, probe)
        found.append(obstruction(chart, ready, target, sign))
        # Without M's ticket, even the exact endpoint and OUT's ticket can match.
        fake, bid = pay(chart, ready, [W, 32676868 if sign < 0 else M], rule)
        fake, close = pay(chart, fake, [K], rule)
        assert fake == target and arrivals(chart, W, probe, bid, close) == [K]
        assert arrivals(chart, OUT, probe, bid, close) == [W]
    return found


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    inputs = load(DATA, C["DIGEST"])
    controls = load(DATA.with_name("standard.json.gz"), STANDARD)
    first, second = [check(x, y) for x, y in zip(inputs, controls, strict=True)]
    assert first == second
    for sign, paths in zip((-1, 1), first, strict=True):
        print(sign, "required prefixes at M, 32674328, 32674335:", *paths)
    print(
        "Both priorities: ordinary restores, guarded pair cannot restore with W's job."
    )
