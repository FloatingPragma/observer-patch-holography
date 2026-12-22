"""An unsigned home total, without beam counters, clocks or a supplied path."""

from .machine import POS, NEG, need


def hide(rec, lab):
    # Active homes supply just adjacency within the support and total traffic.
    totals = lab[:, :, [POS, NEG]].sum(axis=(0, 2))
    return {
        i: (int(v), tuple(int(j) for j in rec["neighbors"][i] if totals[j]))
        for i, v in enumerate(totals)
        if v
    }


def profile(packet):
    leaves = []
    for i, (v, row) in packet.items():
        need(v > 0 and 1 <= len(set(row)) == len(row) <= 2, "not a line")
        if len(row) == 1:
            leaves.append(i)
        need(all(j in packet and i in packet[j][1] for j in row), "adjacency")
    need(len(leaves) == 2, "endpoints")
    here = leaves[0]
    seen = set()
    f = []
    prev = 0
    while True:
        count, near = packet[here]
        seen.add(here)
        other = [x for x in near if x not in seen]
        prev = count - prev
        if not other:
            break
        need(prev > 0, "not a closed crossing profile")
        f.append(prev)
        here = other[0]
    need(set(packet) == seen and not prev, "lost return")
    return tuple(f)


def core(w, n, d):
    e = w - (n - 1) * d
    delta = [0] * (w + 1)
    for i in range(n):
        delta[i * d] += 1
        delta[i * d + e] -= 1
    v = 0
    for z in delta[:-1]:
        v += z
        yield v


def invert(f):
    m = max((abs(x - y) for x, y in zip(f, f[::-1])), default=0)
    if m < 2:
        return None
    w = len(f)
    answers = set()
    for b in range(1, (w - 1) // 2 + 1):
        for d in range(1, w - 2 * b + 1):
            n, rem = divmod(w - 2 * b, d)
            if rem:
                continue
            g = tuple(core(w, n, d))
            for h in (f, f[::-1]):
                r = sum(x != y for x, y in zip(g, h))
                if not 0 < r <= w - b:
                    continue
                if all(
                    value == h[j] - m * int(b <= j < b + r) for j, value in enumerate(g)
                ):
                    answers.add((r, m, b + d, b, n))
    if not answers:
        return None
    sizes = {r for r, _, _, _, _ in answers}
    need(len(sizes) == 1, "nonunique length")
    return 2 * sizes.pop(), sorted(answers)


def rotate(packet):
    # Strip orientation and change every name and slot.
    labels = {i: len(packet) * 7 - 3 * k for k, i in enumerate(packet)}
    return {
        labels[i]: (v, tuple(labels[j] for j in ns[::-1]))
        for i, (v, ns) in list(packet.items())[::-1]
    }


def independent(a, b, n, r, m):
    x = 0
    departures = {}
    for y in [r, -r] * m + [a, -b] * n + [-a, b] * n:
        for i in range(abs(y)):
            departures[x] = departures.get(x, 0) + 1
            x += 1 if y > 0 else -1
    need(x == 0, "open")
    return {
        i: (v, tuple(z for z in (i + 1, i - 1) if z in departures))
        for i, v in departures.items()
    }


def survey(wlimit):
    # Full weak class, allowing growth or loss even of the interior.
    trials = rectangles = ties = 0
    for w in range(3, wlimit + 1):
        for b in range(1, (w - 1) // 2 + 1):
            for d in range(1, w - 2 * b + 1):
                n, rem = divmod(w - 2 * b, d)
                if rem:
                    continue
                a = b + d
                for r in range(1, w - b + 1):
                    if r == n * d:
                        continue
                    packet = independent(a, b, n, r, 2)
                    f = profile(packet)
                    out = invert(f)
                    need(
                        out and out[0] == 2 * r and (r, 2, a, b, n) in out[1],
                        "exhaustive",
                    )
                    trials += 1
                    if a * b == r * r:
                        rectangles += 1
                        ties += int(len(out[1]) > 1)
    return trials, rectangles, ties
