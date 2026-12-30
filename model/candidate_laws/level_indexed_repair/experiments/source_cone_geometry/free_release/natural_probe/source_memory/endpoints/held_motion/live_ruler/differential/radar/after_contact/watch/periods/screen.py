"""Choose a local pulse monitor from earlier paid doors; verify selected rows natively."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "read.py"))
load = W["load"]
SOURCE = W["SOURCE"]


def source_data():
    x = load(SOURCE / "late.json.gz")["2"]
    ch = {int(h): z for h, z in x["chart"].items()}
    bare = load(HERE.parents[1] / "books.json.gz")["cases"]["direct"]["flights"]["258"]
    r = W["MAIN"]["R"]
    run, _ = r["flight"](bare, 258, ch, x["sink"])
    prior, _ = r["flight"](x["probes"]["268"][0], 268, ch, x["sink"])
    tab = r["survey"](x["survey"][0], ch, x["sink"])
    counts = Counter(h for h, _, _ in prior)
    return ch, run, {h: (tab[h] + counts[h]) % 3 for h in ch}


def predict(ch, run, initial, cut, k, dose, span, receiver=None, include_shared=False):
    ready = initial.copy()
    current = run[cut][0]
    r = current if receiver is None else receiver
    stock = Counter({current: 1})
    stock[k] += dose
    # Positive indices count transfers of the original carrier from the paid cut.
    science_times = [0] if current == r else []
    marks = []
    passed = 0
    local = 0
    marker = [0] if current == r else []
    clock = 0
    for j, (u, port, v) in enumerate(run[cut : cut + span], 1):
        pending = defaultdict(list)
        if ready[u] != port:
            break
        for h in list(stock):
            if h % 2 != u % 2:
                continue
            n = min(3, stock[h])
            for _ in range(n):
                p = ready[h]
                a = ch[h][0][p]
                ready[h] = (p + 1) % 3
                if a in ch:
                    pending[a].append(h)
            stock[h] -= n
            if not stock[h]:
                del stock[h]
        assert v not in ch or u in pending[v]
        for a, peers in pending.items():
            stock[a] += len(peers)
        for payer in sorted(pending[r], key=ch[r][1].index):
            local += 1
            if payer == k and (include_shared or not (v == r and u == k)):
                clock += 1
                marks.append((j, local))
            if payer == u and v == r:
                science_times.append(j)
                marker.append(clock)
        passed = j
    return science_times, marker, marks, passed


def check_selected():
    ch, run, doors = source_data()
    cases = {
        2: (258, 281, 9, 6),
        4: (258, 281, 9, 4),
        8: (258, 281, 9, 6),
        103: (123, 106, 12, 12),
        867: (381, 356, 12, 12),
        877: (213, 214, 12, 12),
        257: (135, 128, 18, 14),
        364: (116, 119, 18, 14),
        1257: (608, 553, 18, 13),
    }
    for cut, (u, _, _) in enumerate(run):
        if cut in cases:
            r, k, grant, span = cases[cut]
            times, indices, _, length = predict(
                ch, run, doors, cut, k, grant, span, r, True
            )
            assert length == span
            print(
                "cut",
                cut,
                "free arrivals and preliminary pilot counts",
                list(zip(times, indices)),
            )
        doors[u] = (doors[u] + 1) % 3


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check_selected()
