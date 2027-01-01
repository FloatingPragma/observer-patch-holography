"""Compare paired starts and bound the number of observations with a hidden phase."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "adaptive/check.py"))
N = BASE["N"]
GAP = N // 4
JUMP = BASE["FIX"]["JUMP"]
FIRST = BASE["READER"]["FIRST"]


def word(s):
    return (s >> (10 if s & 1 else 1)) & 511


def detector():
    native, _ = run_path(str(BASE["STREAM"].parent / "read.py"))["archive"]()
    get = BASE["FIX"]["SOURCE"]["table"]
    for axis in (0, 1, 2, 4, 7):
        for pole in (0, 1):
            t = get(native, axis, pole)
            for w in range(512):
                u = (w + 384) % 512
                assert t[w][0] == t[u][0]
                if w % 128 >= 96:
                    assert t[w] == t[u]
    return get(native, 1, 0)


def change(s):
    return bool((s & 1) and s % GAP < 3 * GAP // 4)


def theory(table):
    assert (JUMP * GAP) % N == 3 * GAP and (2 * JUMP) % GAP == 57462
    for w in range(512):
        diff = tuple(
            a ^ b for a, b in zip(table[w], table[(w + 384) % 512], strict=True)
        )
        assert diff == ((0, 4, 3) if w % 128 < 96 else (0, 0, 0))
    for s in range(N):
        if s % 2 == 0:
            assert word(s) == word(s + 3 * GAP)
        else:
            assert word(s + 3 * GAP) == (word(s) + 384) % 512
            assert change(s) or change(s + 2 * JUMP)
    # For every odd displacement in phase, either parity can produce
    # the pair (96,96). The high word follows the carry of the low sum.
    for step in range(1, N, 2):
        for parity in (0, 1):
            low = (2 * 96 - parity * step) % 1024
            high = (96 - ((low + step) // 1024 if not parity else 0)) % 512
            s = 1024 * high + low
            assert s % 2 == parity and word(s) == word(s + step) == 96
    # If the first gap is even, let the first two use the low word.
    # Pick the high word so the third test is blind if it is odd.
    assert all(table[96] == table[(96 + 384 * k) % 512] for k in range(4))


def paired(row, table):
    phases = BASE["READER"]["marks"](row, extra=GAP + 3, deposit=1_760_000)
    assert len(phases) == N + GAP + 3 and len(set(phases[:N])) == N
    flags = bytearray()
    for s, t in zip(phases[: N + 3], phases[GAP:], strict=True):
        assert (t - s) % N == 3 * GAP
        u, v, turned = table[word(s)]
        x, y, rotated = table[word(t)]
        assert x == u
        hit = change(s)
        assert (y ^ v) == 4 * hit and (turned ^ rotated) == 3 * hit
        flags.append(hit)
    misses = [sum(not any(flags[i : i + j]) for i in range(N)) for j in range(1, 5)]
    assert misses == [327680, 131072, 65536, 0]
    assert sum(flags[:N]) == 196608
    print("All four U signs agree. Missed windows at C", misses, flush=True)


def main():
    table = detector()
    theory(table)
    raw = decompress((HERE.parent / "adaptive/long.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == BASE["LONG"]
    rows = json.loads(raw)
    assert len(rows) == 4
    for row in rows:
        paired(row, table)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
