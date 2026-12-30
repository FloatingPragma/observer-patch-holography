"""Cross-clock test for selected legs. No unseen waiting time is counted as a flight."""

from collections import defaultdict, deque
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRAIN = run_path(str(HERE / "late.py"))
OLD = TRAIN["OLD"]
FIRST = TRAIN["FIRST"]
RELAY = OLD["relay"]


def extensible(logs, transfers, sequence):
    """Can any strict dates on the supplied chain extend to these complete books?"""
    links = defaultdict(list)
    degree = {(h, n): 0 for h in logs for n in range(len(logs[h]))}

    def add(x, y):
        assert x in degree
        degree[y] += 1
        links[x].append(y)

    for h in logs:
        for i in range(1, len(logs[h])):
            add((h, i-1), (h, i))
    for target, source in transfers.items():
        add(source, target)
    for x, y in zip(sequence, sequence[1:]):
        add(x, y)
    work = deque(k for k in degree if not degree[k])
    done = 0
    while work:
        k = work.popleft()
        done += 1
        for other in links[k]:
            degree[other] -= 1
            if not degree[other]:
                work.append(other)
    return done == len(degree)


def phases(key, ticks, raw, bare):
    log, matched = RELAY["L"]["signed"](raw, False)
    path = RELAY["L"]["R"]["free_path"](bare, 1950)
    anchors = []
    for u, v in zip(path, path[1:]):
        j, = [j for j, (side, p, _) in enumerate(log[v]) if side == "in" and p == u]
        tx = matched[v, j]
        assert tx[0] == u
        anchors.extend((tx, (v, j)))
    marks = [(1950, j) for j, (s, p, _) in enumerate(log[1950]) if s == "in" and p == 1945]
    assert len(anchors) == 4*ticks and len(marks) == 36
    assert marks[1] < anchors[0] < marks[2]
    assert marks[1+ticks] < anchors[-1] < marks[2+ticks]
    # Put every intermediate science entry before all interior marks,
    # then after all of them. Neither ordering can introduce a cycle.
    left = marks[:2] + anchors[:1]
    right = anchors[-1:] + marks[2+ticks:]
    flight = anchors[1:-1]
    inside = marks[2:2+ticks]
    for middle in (flight + inside, inside + flight):
        assert extensible(log, matched, left + middle + right), key
    assert not extensible(log, matched, [anchors[-1], marks[1+ticks]])


def clock_bounds():
    routes = OLD["guides"]()
    data = OLD["load"](FIRST / "labels.json.gz")
    phase = OLD["load"](FIRST.parents[1] / "phase.json.gz")
    for key, (ticks, _, _, _) in routes.items():
        phases(key, ticks, data[key]["3"], phase[key]["bare"])

    windows = [TRAIN["witness"](win, *shot) for win, shot in enumerate(TRAIN["load"]())]
    critical = "1/4/2/189"
    t, _, ll, lh = routes[critical]
    assert t == 24
    xlo, xhi = (t-1)/lh, (t-1)/ll
    assert all((u-1)/lo < xlo for key, (u, _, lo, _) in routes.items() if key != critical)
    assert all(xhi < (u+1)/hi for u, _, _, hi in routes.values())
    ceilings = []
    for n, kl, kh in windows:
        assert all(m*kh < n*lo for u, m, lo, hi in routes.values())
        lo, hi = 1/(kh*xhi), 1/(kl*xlo)
        assert hi-lo < Q(1, 10**11)
        ceilings.append((lo, hi))
        print("F interval", n, "g below", float(1/kl), "r supremum", float(lo), float(hi))
    assert ceilings[0][1] < ceilings[1][0]

    # A strictly feasible interior point with positive, common handling time.
    r, g, h = Q(1, 10), Q(3, 50), Q(7, 10000)
    assert all(g*kh + n*h < 1 for n, kl, kh in windows)
    for t, m, ll, lh in routes.values():
        assert (t-1)*r < g*ll + m*h <= g*lh + m*h < (t+1)*r
    return ceilings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    clock_bounds()
