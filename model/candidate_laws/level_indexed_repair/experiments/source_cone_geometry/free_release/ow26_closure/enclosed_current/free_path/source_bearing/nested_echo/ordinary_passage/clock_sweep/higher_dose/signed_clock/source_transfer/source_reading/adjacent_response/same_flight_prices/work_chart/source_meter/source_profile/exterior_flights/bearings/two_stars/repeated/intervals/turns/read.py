"""Test phase clocks against paid contacts and closed paths in the free exposures."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = run_path(str(HERE / "routes.py"))
ROSTER = FREE["ROSTER"]
SOURCE = run_path(str(HERE.parent / "read.py"))
PAID_HASH = "ca44f74cd851cdd35b5ad50332d61bcf1da014a9385f10ec2e526304c2383bb4"
FREE_HASH = "0a0073765131e57ded9c6e820ca64b99bd009e5964a81e4dafb54a374cb37aa4"
T, PHASE = 30, (0, 2, 6, 20, 22, 26)


def connected(sites, edges):
    seen = {7}
    while True:
        larger = seen | {v for u, v in edges if u in seen}
        if larger == seen:
            return seen == sites
        seen = larger


def phases(row, sites):
    """The issue order starts at the measured hand. Receipt labels stay fixed."""
    assert set(map(int, row["hands"])) == set(map(int, row["words"])) == sites
    assert set(row["payers"]) == sites | {v for u in sites for v in ROSTER[u][0]}
    ports = {}
    for u in sorted(sites):
        hand = row["hands"][str(u)]
        w = bytes.fromhex(row["words"][str(u)])
        assert hand in range(3)
        order = [(x-hand) % 3 if x < 3 else x for x in w]
        assert order == [(j + (0 if u % 2 else 3)) % 6 for j in range(12)]
        for v in sites.intersection(ROSTER[u][0]):
            ports[u, v] = ((ROSTER[u][0].index(v)-hand) % 3, 3+ROSTER[u][1].index(v))
    assert all(ports[e] == (2, 4) for e in [(55, 74), (74, 55)])
    assert ports[7, 16] == (1, 4) and ports[16, 7] == (2, 3)
    return ports


def fit(sites, ports, edges, phase, period, pair_delay=None):
    """Adjust each reader's origin so every measured delivery is strictly positive."""
    # Work in fine integer units. A returned assignment is checked edge by edge.
    scale = 2*len(sites)
    zero = {u: 0 for u in sites}
    costs = {}
    for u, v in sorted(edges):
        issue, receipt = ports[u, v][0], ports[v, u][1]
        costs[u, v] = scale*(phase[issue]-phase[receipt]+period//2)+1
    if period == T:
        pair_delay = 2
    if pair_delay is not None:
        # Fix both 7/16 deliveries to their common value on the smaller copy.
        for u, v in ((16, 7), (7, 16)):
            costs[u, v] += scale*pair_delay-1
        assert costs[16, 7]+costs[7, 16] == 0
    for _ in range(len(sites)):
        changed = False
        for (u, v), cost in costs.items():
            if zero[v] < zero[u]+cost:
                zero[v] = zero[u]+cost
                changed = True
        if not changed:
            break
    assert all(zero[v] >= zero[u]+c for (u, v), c in costs.items())
    return scale, {u: z-(0 if u % 2 else period//2*scale) for u, z in zero.items()}


def grant_clocks(sites, ports):
    """Test the additional phase assignments from the grant experiment at P."""
    # The 51-slot fourth phase fails on the 1/2 link alone.
    assert {ports[1, 2], ports[2, 1]} == {(0, 3), (2, 3)}
    assert 2*51-5-102 < 0
    for period, phase, delay in (
        (122, (0, 4, 30, 90, 92, 118), 13),
        (204, (0, 4, 10, 114, 116, 122), 6),
        (204, (0, 4, 10, 114, 128, 134), 12),
    ):
        scale, origin = fit(sites, ports, ports, phase, period, delay)
        for u, v in ports:
            start = phase[ports[u, v][0]] + period*(u % 2 == 0)
            end = phase[ports[v, u][1]]
            elapsed = origin[v]-origin[u]+scale*(end-start)
            assert elapsed > 0
            if {u, v} == {7, 16}:
                assert elapsed == scale*delay


def paid_delays(sites, ports):
    scale, origin = fit(sites, ports, ports, PHASE, T)
    period = scale*T
    p = [scale*x for x in PHASE]
    # Local positions 0..11, keeping each reader's own first event.
    def date(u, i):
        n, code = divmod(i+(0 if u % 2 else 3), 6)
        return origin[u]+n*period+p[code]

    delay = {}
    assert connected(sites, ports)
    # Removing both repeats on the one edge at 45 isolates it.
    assert sum(u == 45 for u, v in ports) == 1
    assert not connected(sites, [e for e in ports if 45 not in e])
    for u, v in ports:
        assert (u-v) % 2 == 1
        i = ports[u, v][0] + (0 if u % 2 else 3)
        j = ports[v, u][1] - (3 if v % 2 == 0 else 0)
        d = date(v, j)-date(u, i)
        assert date(v, j+6)-date(u, i+6) == d > 0
        if {u, v} == {7, 16}:
            assert d == 2*scale
        delay[u, v] = d
        # Stretch 45 about its first mark by 1/100000. Positivity remains,
        # but only edges with a second observation can detect the drift.
        def drift(x, k):
            return 100000*date(x, k) + int(x == 45)*(date(x, k)-date(x, 0))
        d1, d2 = [drift(v, j+b)-drift(u, i+b) for b in (0, 6)]
        assert min(d1, d2) > 0 and (d1 == d2) == (45 not in (u, v))
    for (u, v), d in delay.items():
        i, r = ports[u, v]
        j, s = ports[v, u]
        assert d+delay[v, u] == p[r]+p[s]-p[i]-p[j]-period
    return origin, period, p, delay


def excursion(walk, ports, clock, skip):
    """Date a complete single-surplus sequence including each internal relay."""
    origin, period, p, delay = clock
    first = ports[walk[0], walk[1]][0]
    last = ports[walk[-1], walk[-2]][1]
    start = now = origin[walk[0]]+p[first]
    for j, (u, v) in enumerate(zip(walk, walk[1:])):
        issue, receipt = ports[u, v][0], ports[v, u][1]
        if j:
            wait = period+p[issue]-p[previous]
            assert 0 < wait < period
            now += wait + (skip*period if j == 1 else 0)
        assert (now-origin[u]) % period == p[issue]
        now += delay[u, v]
        assert (now-origin[v]) % period == p[receipt]
        previous = receipt
    n = len(walk)-1
    assert n % 2 == 0 and walk[-1] == walk[0]
    assert now-start == p[last]-p[first]+(n//2-1+skip)*period
    return n//2-1


def panel(key, row):
    routes = list(FREE["paths"](key))
    sites = {u for *_, path in routes for u in path}
    selected = {(u, v) for *_, path in routes for u, v in zip(path, path[1:])}
    assert connected(sites, selected)
    ports = phases(row, sites)
    assert selected <= ports.keys() and (55, 74) not in selected
    # Fourteen succeeds on the selected paths alone. The extra pair has
    # zero round-trip slack there, independently of the two origins.
    old = (0, 2, 6, 18, 20, 24)
    fit(sites, ports, selected, old, 28)
    assert 2*(old[4]-old[2]) == 28
    grant_clocks(sites, ports)
    clock = paid_delays(sites, ports)
    assert Counter(w[0] for *_, w in routes) == {7: 38, 16: 19}
    answers = []
    for pair, emitter, _, walk in routes:
        k = excursion(walk, ports, clock, 0)
        excursion(walk, ports, clock, 1)
        if walk[0] == emitter == 7 and pair in (1, 63):
            answers.append((pair, k))
    return len(sites), len(selected), len(ports), max((len(w)-3)//2 for *_, w in routes), answers


def check():
    assert SOURCE["original"](T, PHASE, 6) == 115971
    assert SOURCE["check"](T, PHASE, -14, 2) == {
        "3,3,0,0,0": 1200, "4,1,1,0,0": 1088, "4,0,1,0,1": 1200}
    archive = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(archive).hexdigest() == PAID_HASH
    assert sha256(decompress((HERE.parents[1] / "books.json.gz").read_bytes())).hexdigest() == FREE_HASH
    rows = json.loads(archive)
    assert rows.keys() == FREE["RAW"]["pairs"].keys()
    a, b = rows["3,3,0,0,0"], rows["4,0,1,0,1"]
    assert {k for k in a if a[k] != b[k]} == {"settled"}
    shot = FREE["RAW"]["pairs"]["3,3,0,0,0"]["train"]["shots"][0]["books"]
    assert list(bytes.fromhex(shot["7"])[:8]) == [1, 4, 2, 5, 0, 3, 1, 4]
    assert list(bytes.fromhex(shot["16"])[:8]) == [3, 2, 3, 0, 4, 1, 5, 2]
    return {k: panel(k, row) for k, row in rows.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
