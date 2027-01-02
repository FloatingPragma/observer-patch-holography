"""One-grant energy test at U on the two independently probed openings."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

SOURCE = (Path(__file__).resolve().parents[2] / "experiments/collective_current"
          / "phase_transport/half_rate/independent_time")
READ = run_path(str(SOURCE / "transfer_price.py"))
C = READ["C"]


def records():
    raw = decompress((SOURCE / "second_start.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READ["FOLLOW"]
    rows = [r for r in C["archive"](False) if r[3] == 1]
    rows.extend(json.loads(raw))
    seen = {}
    table = Counter()
    for lev, rev, pr, case, arms in rows:
        chart, roles = C["panel"](lev, pr)
        at = C["address"](lev, pr)[1]
        y, g = roles[5], roles[11]
        assert len(arms) == 2 and case in (1, 2)
        for occupied, (pre, bid, probe, end, _, _) in enumerate(arms):
            before = C["pages"](roles, pre)
            assert before[g] == bytes((1, 2, 0))*occupied
            assert before[y] == bytes([C["arrivals"](chart, g, y)])*occupied
            assert sum(map(len, before.values())) == 6*occupied
            job = C["after"](roles, before, probe)
            assert bid == 2-occupied
            assert len(job[y]) == C["issues"](job[y]) == 1
            assert sum(map(len, job.values())) == 2
            released = C["after"](roles, before, end)
            for books in (before, job, released):
                C["check_books"](chart, books)
            dates = C["clock"](chart, roles, released, 6)
            path = READ["EXT"]["traces"](chart, at, released)[5]
            word = C["marks"](chart, roles, released, 6)[0][8:12]
            assert word == (("1100" if case == 1 else "0101") if occupied else "1010")
            table[lev, rev, pr, case, occupied, word] += 1
            if not occupied:
                blank = job
            else:
                assert job == blank
            key = (lev, rev, pr)
            assert seen.setdefault(key, (dates, path)) == (dates, path)
    assert len(rows) == 12 and len(seen) == 6

    assert len(table) == 24 and set(table.values()) == {1}
    assert set(seen) == {(lev, rev, pr) for lev, rev in ((202, False), (202, True), (5, False))
                         for pr in (0, 1)}
    print("6 mountings. P5 S5 P6 S6: 1100 and 0101, both vacancies 1010.")


def controls():
    # Exact amplitudes. In the 4-cycle, one half-period advances the
    # phase of component k by -k quarter-turns. Measure in the orbit basis.
    for n, letters in ((4, "1100"), (2, "01")):
        spectrum = [4*k//n for k in range(n)]  # units pi*hbar/T
        assert Q(sum(spectrum), n) == (Q(3, 2) if n == 4 else Q(1))
        answer = ""
        for tick in range(12):
            probabilities = []
            for j in range(n):
                z = Counter((w*(tick-j)) % 4 for w in spectrum)
                probabilities.append(Q((z[0]-z[2])**2+(z[1]-z[3])**2, n*n))
            assert probabilities.count(1) == 1 and sum(probabilities) == 1
            answer += letters[probabilities.index(1)]
        assert answer == (letters*6)[:12]
    # Payer-dependent control. The analyser undoes the fractional phase
    # at S. On the two-energy sector the remaining relative phase is a
    # multiple of pi. A second, stationary sector uses the payer bit.
    assert (Q(1, 2)+Q(3, 2))/2 == 1
    for s in (Q(1, 7), Q(1, 2), Q(6, 7)):
        a, b = "", ""
        for j in range(12):
            payer = j % 2
            x = j//2 + s*payer
            residual = x - s*payer
            a += str(int(residual % 2 == 0))
            b += str(payer)
        assert a == "1100"*3 and b == "01"*6


def bounds():
    c = Q(1, 3)
    # Maximum of 4/3+y-4y^2/3 and derivative at the right endpoint.
    assert 4*c + 1/(16*c) == Q(73, 48) < Q(31, 20)
    assert 1-4*c == -Q(1, 3)
    assert c/(1+c) == Q(1, 4)
    assert c/(1+2*c) == Q(1, 5)
    # Upper bound on pi suffices for conservative numerical margins.
    p = Q(22, 7)
    assert Q(1, 4) > p*Q(795, 10000)
    assert Q(1, 5)/p > Q(636, 10000)
    eta = Q(1, 50)
    assert eta**2 == 4*Q(1, 10000)
    assert 2*c-(p+2+2*c)*eta > Q(14, 100)
    assert Q(1, 4)-(p+2+Q(1, 4))*eta > Q(14, 100)


def check():
    records()
    controls()
    bounds()
    print("Exact excess bound 1/4. Both detector controls pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
