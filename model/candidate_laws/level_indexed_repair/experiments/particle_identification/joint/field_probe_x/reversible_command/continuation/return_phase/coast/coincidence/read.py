"""Bracket N's actual receipts using only locally ordered words and paired contacts."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
N, W, P, Z = OLD["CREW"]
H = OLD["H"]


def decode(trial, chart):
    # Reconstruct issue and receipt ordinals at each site on separate axes.
    parts = defaultdict(lambda: [[], []])
    pilot = trial["pilot"]
    assert len(pilot) == 756 and all(t[0] == H for t in pilot)
    assert len(trial["science"]) == 288
    assert all(t[0] in (N, W, P, Z) for t in trial["science"])
    start = trial["before"]
    stock = Counter({int(k): n for k, (n, _) in start.items()})
    hands = {int(k): h for k, (_, h) in start.items()}
    assert all(stock[u] == 1 for u in (N, W, P, Z))
    assert stock[H] == 1
    stock[Z] += 144
    stock[H] += len(pilot)
    for u, v, op, inc, di, ci in trial["science"] + pilot:
        assert 0 <= op < 3 <= inc < 6
        assert chart[str(u)][0][op] == v and chart[str(v)][1][inc - 3] == u
        parts[u][0].append((di, op))
        parts[v][1].append((ci, inc))
        stock[u] -= 1
        if u != H:
            stock[v] += 1
    assert set(parts) == set(map(int, trial["pages"]))
    for u, pair in parts.items():
        for stream in pair:
            stream.sort()
            assert all(i > 0 for i, _ in stream)
            assert all(y[0] == x[0] + 1 for x, y in zip(stream, stream[1:]))
        pos = [0, 0]
        for entry in bytes.fromhex(trial["pages"][str(u)]):
            side = int(entry >= 3)
            assert entry == pair[side][pos[side]][1]
            pos[side] += 1
            if not side:
                assert entry == hands[u]
                hands[u] = (hands[u] + 1) % 3
        assert pos == list(map(len, pair))
    assert trial["after"] == {str(u): [stock[u], hands[u]] for u in hands}
    assert all(stock[u] == 1 for u in (N, W, P, Z))
    assert stock[H] == 1 + sum(t[1] == H for t in trial["science"])


def events(trial, chart, who):
    row = chart[str(who)]
    return [
        (k < 3, row[int(k >= 3)][k % 3])
        for k in bytes.fromhex(trial["pages"][str(who)])
    ]


def paths(trial, chart):
    """Project every paid path onto N and Z credits, including indirect relays."""
    back = defaultdict(set)
    streams = defaultdict(lambda: [[], []])
    science = [t for _, t in trial["science"]] if "chart" in trial else trial["science"]
    for u, v, _, _, debit, credit in science + trial["pilot"]:
        issue = (u, 0, debit)
        receipt = (v, 1, credit)
        streams[u][0].append((issue, v))
        streams[v][1].append((receipt, u))
        back[receipt].add(issue)

    fixed = {}
    for who, pair in streams.items():
        queue = [iter(sorted(stream)) for stream in pair]
        last = None
        n = p = s = 0
        for issue, peer in events(trial, chart, who):
            event, dest = next(queue[int(not issue)])
            assert peer == dest
            if last is not None:
                back[event].add(last)
            last = event
            if issue:
                continue
            if who == N:
                n += 1
                fixed[event] = (n, 0, 0)
            elif who == Z:
                p += peer == H
                s += peer == N
                fixed[event] = (0, p, s)
        assert all(next(q, None) is None for q in queue)
    # All earlier credits at one site form a chain. The componentwise
    # maximum therefore identifies the latest reachable credit there.
    lower, upper, prior = [], [], {}
    for event in TopologicalSorter(back).static_order():
        n, p, s = [max((prior[e][i] for e in back[event]), default=0) for i in range(3)]
        if event in fixed:
            a, b, c = fixed[event]
            if a:
                n = a
                if p + s:
                    lower.append((n, p, s))
            else:
                p, s = b, c
                if n:
                    upper.append((n, p, s))
        prior[event] = (n, p, s)
    assert len(prior) == 2 * (len(science) + len(trial["pilot"]))
    return lower, upper


def cuts(trial, chart):
    # A triple (n,p,s) bounds N's date at credit n by the date of
    # Z's p pilot and s science receipts. Never read a scheduler mark.
    sends, returns = [], []
    pilots = science = 0
    for issue, v in events(trial, chart, Z):
        if not issue:
            if v == H:
                pilots += 1
            else:
                assert v == N
                science += 1
                returns.append((pilots, science))
        elif v == N:
            sends.append((pilots, science))
    lower, upper = [], []
    prompt = {}
    n = 0
    before = None
    for issue, v in events(trial, chart, N):
        if not issue:
            n += 1
            if v == Z:
                lower.append((n, *sends[len(lower)]))
        elif v == Z:
            upper.append((n, *returns[len(upper)]))
            if before == (False, Z):
                prompt[len(upper)] = (lower[-1], upper[-1])
        before = (issue, v)
    assert len(lower) == len(sends) and len(upper) == len(returns)
    if "chart" not in trial:
        assert len(lower) == 56 and len(upper) == 24
    via_z, via_n = paths(trial, chart)
    # Direct terms also include Z's pre-inquiry credit on motor-off runs.
    return lower + via_z, upper + via_n, prompt


def elapsed(prompt, i, j, interval):
    (a, p, q), (b, r, s) = prompt[i]
    (c, f, g), (d, h, k) = prompt[j]
    assert a == b and c == d and c - a == interval
    return (f + g - r - s, h + k - p - q)


def check_rates(lower, upper, clocked, single=False):
    # Convex interpolation from (0,1/3) to the limiting pilot weight
    # and N rate. Offsets are independent in each history.
    def gap(pilot, n_rate, science):
        def offset(t):
            n, p, s = t
            return p * pilot + s * science - n * n_rate

        return min(map(offset, upper)) - max(map(offset, lower))

    assert gap(0, 1, 3) > 0
    assert gap(51, 5705, 16626) > 0
    if single:
        assert gap(23, 1065, 2951) == 0
    if clocked:
        assert gap(2, 95, 264) >= 0
    assert gap(17, 978, 2771) >= 0


def main():
    first = OLD["load"](HERE.parent / "books.json.gz")
    held = OLD["load"](HERE.parent / "held.json.gz")
    switched = OLD["load"](HERE / "books.json.gz")
    assert set(first) == set(held) == set(switched) == {"5", "6"}
    OLD["analyze"]()
    original = unclocked = 0
    common = None
    for width, panel in first.items():
        archived = panel["trials"] | held[width]
        assert panel["setup"]["prep"][1] == ["turn", [N, Z, 1, 3, 2, 1]]
        for key, t in archived.items():
            if "/36/" not in key:
                continue
            original += 1
            lower, upper, prompt = cuts(t, t["chart"])
            check_rates(lower, upper, bool(t["pilot"]))
            observed = elapsed(prompt, 2, 5, 9)
            spread = 2 if key.startswith("NWPZ") else 1
            center = 24
            if not t["pilot"]:
                unclocked += 1
                center, spread = 3, 1
                assert (1, 0, 0) in lower and (18, 0, 6) in upper
            elif key.endswith("/2"):
                center, spread = 45, 2 * spread - 1
            elif "/paced/" in key:
                center = 30
            assert observed == (center - spread, center + spread)
        assert set(switched[width]) == {
            f"{tag}/{i}" for tag in OLD["ORDERS"] for i in (1, 2)
        }
        for label, t in switched[width].items():
            tag, pace = label.split("/")
            prior = archived[f"{tag}/batch/18/1"]
            assert t["before"] == prior["before"]
            assert [row[:4] for row in t["science"]] == [
                row[:4] for _, row in prior["science"]
            ] * 8
            chart = prior["chart"]
            decode(t, chart)
            nbook = events(t, chart, N)
            assert nbook == events(prior, chart, N) * 8 and len(nbook) == 144
            if common is None:
                common = nbook
            assert nbook == common
            lower, upper, prompt = cuts(t, chart)
            assert max(x[1] for x in upper) <= 252
            assert sum(x == (False, H) for x in events(t, chart, Z)) == 252
            check_rates(lower, upper, True, single=label == "ZPWN/2")
            durations = [elapsed(prompt, j, j + 9, 27) for j in (2, 14)]
            if pace == "2":
                durations.reverse()
            assert durations == (
                [(71, 73), (134, 136)] if tag == "ZPWN" else [(70, 74), (132, 138)]
            )
            if label == "ZPWN/1":
                assert [
                    (prompt[i][0][0], sum(prompt[i][0][1:]), sum(prompt[i][1][1:]))
                    for i in (2, 11, 14, 23)
                ] == [(6, 11, 12), (33, 83, 84), (42, 117, 118), (69, 252, 253)]
                assert (1, 1, 0) in lower and (39, 90, 13) in upper
            if label == "ZPWN/2":
                assert (37, 169, 12) in lower and (3, 6, 1) in upper
                assert (72, 250, 24) in upper
            print(width, label, "fast and slow Z brackets for 27 N credits", durations)
    assert original == 44 and unclocked == 8
    print(
        "44 earlier exposures and eight continuous pace switches. Common pilot supremum 1/132, or 1/163 including motor-off controls."
    )


if __name__ == "__main__":
    assert __debug__
    main()
