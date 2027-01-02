"""Predict eight local histories with one optical length and one recovery law."""

from collections import defaultdict
from heapq import heappop, heappush
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parents[1] / "plan.py"))
U, NEAR = P["IDS"], P["NEAR"]
# (x, y*sqrt(3), z)/2 in units of one optical length.
CHART = (
    (2, 0, 2),
    (2, 0, 0),
    (1, 1, 0),
    (-1, 1, 0),
    (-2, 0, 0),
    (-1, -1, 0),
    (1, -1, 0),
    (-2, 0, -2),
)


def distance2(i, j):
    x, y, z = (a - b for a, b in zip(CHART[i], CHART[j], strict=True))
    return x * x + 3 * y * y + z * z


def forecast(pr, s, a, c, n, choices, orders, flight=1):
    """Only opening, instructions and chart. No native dates or incoming words."""
    inbox = defaultdict(list)
    dates = []

    def book(t, i, kind, *args):
        if t >= 800:
            return
        event = t, i, kind
        if event not in inbox:
            heappush(dates, event)
        inbox[event].append(args)

    # Opening direct or through 3. The latter can send before the two sponsors start.
    book(-4, 6 if a else 5, 0, 1)
    book(0, 0, 0, 600)
    book(2, 7, 0, 600)
    stock = [1, 1, 1, 1, 1, 0, 1, 1]
    door = [0, 1, 1, 0, 0, 0, 1, 0]
    ready = [-4] * 8
    slots = P["slots"](pr)
    word = [bytearray() for _ in U]
    eyes = [[0, 0] for _ in U]
    reports = {0: [], 7: []}
    dates_in = [[] for _ in U]
    dates_out = [[] for _ in U]
    log = []
    reserve = {}
    seen = [0] * 8

    def request(t, i):
        if stock[i] > 1:
            book(max(t, ready[i]), i, 2)

    while dates:
        event = heappop(dates)
        t, i, kind = event
        arrivals = inbox.pop(event)
        u = U[i]
        if kind == 0:
            stock[i] += arrivals[0][0]
            request(t, i)
        elif kind == 1:
            # One detector response per arrival, receiver's own order on ties.
            for slot, r0, r7 in sorted(arrivals):
                word[i].append(3 + slot)
                dates_in[i].append(t)
                seen[i] += 1
                for h, m in enumerate((r0, r7)):
                    eyes[i][h] = max(eyes[i][h], m)
                if i in reports:
                    d = int(i == 7)
                    eyes[i][d] = seen[i]
                    reports[i].append(eyes[i][1 - d])
                stock[i] += 1
                if not i:
                    reserve[len(word[i])] = stock[i] - 1
            line = orders.get(u)
            if line and seen[i] >= line[0][0]:
                _, units = line.pop(0)
                log.append([u, len(word[i]), units])
                stock[i] += units
            request(t + 1, i)
        else:
            assert t >= ready[i]
            ready[i] = t + 4
            for _ in range(min(3, stock[i] - 1)):
                h = door[i]
                v = NEAR[i][h]
                word[i].append(h)
                dates_out[i].append(t)
                door[i] = (h + 1) % 3
                stock[i] -= 1
                if v != 42:
                    j = U.index(v)
                    assert distance2(i, j) == 4
                    book(t + flight, j, 1, slots[v].index(u), *eyes[i])
            if not i:
                reserve[len(word[i])] = stock[i] - 1
            request(t + 4, i)
    return [w.hex() for w in word], reports, log, reserve, dates_in, dates_out
