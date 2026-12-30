"""Audit the two reports, repeated source and guide pilot in the joined run."""

from fractions import Fraction as Q
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
F, P, R, B = (LAB[k] for k in ("F", "P", "R", "B"))
positions, load = LAB["positions"], LAB["load"]


def source(raw, log, n):
    # The opening at each central site is repeated in full. At F and P
    # retain the last announcement and relay too, before the trailing spill.
    for u, period, extra in ((F, "450132", 4), (P, "123045", 4),
                             (R, "134205", 0), (B, "045123", 0)):
        word = bytes.fromhex(raw[str(u)])
        assert word.startswith(bytes(map(int, period*n + period[:extra])))
    # At a mirror pair the two books certify a real intervening round trip.
    for u, m, aux in ((P, 63119, 63114), (R, 62741, 62746), (R, 62739, 63116),
                      (B, 62839, 62834), (B, 62793, 62798)):
        get = positions(log[m], "in", u)
        ask = positions(log[m], "out", aux)
        answer = positions(log[m], "in", aux)
        send = positions(log[m], "out", u)
        seeded = int(m in (62739, 62839, 62793))
        assert len(ask) == len(answer) == n and len(send) == n + seeded
        assert all(get[i] < ask[i] < answer[i] < send[i+seeded] < get[i+1]
                   for i in range(n))
        a = positions(log[aux], "in", m)
        b = positions(log[aux], "out", m)
        assert all(a[i] < b[i] < (a+[len(log[aux])])[i+1] for i in range(n))


def reports(log, line, n, cut):
    for j, u in enumerate(line):
        prev = P if j == 0 else line[j-1]
        after = 1945 if j == len(line)-1 else line[j+1]
        get = positions(log[u], "in", prev)
        send = positions(log[u], "out", after)
        if j == 0:
            assert len(get) == len(send) == n+1
        elif j == 1:
            assert len(get) == n+1 and len(send) == 2
            assert get[0] < send[0] < get[1] and get[n] < send[1]
            continue
        else:
            assert len(get) == 2 - int(cut and j > 1+len(line[1:])//2)
            assert len(send) == 2 - int(cut and j >= 1+len(line[1:])//2)
        assert all(get[i] < t < (get+[len(log[u])])[i+1] for i, t in enumerate(send))


def upper(n, marks, drift):
    """Mean in G assuming a uniform pilot. Drift bounds the first delay minus the last."""
    return Q(marks + 1 + drift, n)


def check():
    rows = json.loads(lzma.decompress((HERE / "long.json.xz").read_bytes()))
    reference = load(LAB["COMMON"] / "clocks.json.gz")
    line = load(HERE / "books.json.gz")["line"]
    assert len(line) == 364 and line[:2] == [63201, 63206] and line[-1] == 1932
    cases = product((8, 256, 512), (1603, 189), ("plain", "first", "late", "cut"))
    assert set(rows) == {f"{n}/{t}/{c}" for n, t, c in cases}
    for key, raw in rows.items():
        size, target, control = key.split("/")
        n = int(size)
        log, _ = LAB["GUIDE"]["signed"](raw, False)
        source(raw, log, n)
        reports(log, line, n, control == "cut")
        mask = 1 if target == "1603" else 2
        old = reference[f"4/{mask}/{target}"]["shots"]["2"]
        assert all(raw[u].startswith(word) for u, word in old.items())
        ticks = positions(log[1950], "in", 1945)
        assert len(ticks) == 216 + 2*n
        out, = positions(log[1950], "out", 1947)
        back, = positions(log[1950], "in", 1949)
        assert sum(out < j < back for j in ticks) == 23 + int(target == "189")
        stamps = LAB["dates"](log[1945], 1932)
        if control == "cut":
            assert len(stamps) == 1
            continue
        a, b = stamps
        assert 0 < a < b < len(ticks)
        assert b-a == 2*n + (control == "late") - (control == "first")
        if control == "plain" and n >= 256:
            assert upper(n, b-a, n//128-1) == Q(257, 128) < Q(200785, 100000)
    print("Both guide returns. 16, 512 and 1024 marks. One late report changes the count by one.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
