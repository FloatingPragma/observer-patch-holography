"""Local readout, chart from contacts and a forecast using only the two launch columns."""

from fractions import Fraction

from ...janus import network
from ..turn import chart
from ..law import signed
from .law import unpack


def surface(near):
    """Match corners by the two sides of each seam. Validate against the simple cycles."""
    index = {}
    rings = []
    for h, row in enumerate(near):
        for j in row:
            if (h, j) in index:
                continue
            loop = []
            a, b = h, j
            while (a, b) not in index:
                index[a, b] = len(rings)
                loop.append((a, b))
                a, b = b, near[b][(near[b].index(a)+1) % 3]
            if (a, b) != (h, j) or len({i for i, _ in loop}) != len(loop):
                raise ValueError("Non-simple corner")
            rings.append(loop)
    counts = [sum(len(f) == n for f in rings) for n in (5, 6)]
    if sum(counts) != len(rings) or chart.surface(near) != counts+[2]:
        raise ValueError("Unexpected surface")
    faces = [[index[j, i] for i, j in f] for f in rings]
    return rings, faces, index


def launch(log):
    return [network.side(a.q, b.q)
            for a, b in zip(log[0].reply.word, log[1].reply.word, strict=True)]


def initial(near, rings, starts):
    """Mean leaving each ring and mean arriving. No later record needed."""
    signs = {(i, j): starts[i][k] for i, row in enumerate(near) for k, j in enumerate(row)}
    return [[Fraction(sum(signs[b, a] if reverse else signs[a, b] for a, b in f), len(f))
             for f in rings] for reverse in (True, False)]


def forecast(faces, first, n, mode):
    result = list(first)
    if mode not in ("wave", "return", "mean"):
        raise ValueError("Unknown prediction")
    while len(result) <= n:
        before, now = result[-2:]
        if mode == "return":
            result.append(before)
            continue
        column = []
        for f, row in enumerate(faces):
            shift = sum(now[g]-now[f] for g in row)
            if mode == "wave":
                area = Fraction(len(row), 6)
                column.append(2*now[f]-before[f]+shift/(3*area))
            else:
                column.append(now[f]+shift/len(row))
        result.append(column)
    return result


def slots(near, h, sizes):
    row = near[h]
    back = [near[j].index(h) for j in row]
    return [(n, back[k-1], (back[k]+1) % 3) for k, n in enumerate(sizes)]


def measure(log, t, ports, *, passes=0):
    """Read one book through receipt t. Each slot gives a valence and two return slots."""
    if passes not in (0, 1, 2) or t % 2 or t < 4+2*passes:
        raise ValueError("No complete incoming mean at this receipt")
    scale = (1, 3, 6)[passes]*15**((t-4)//2)
    inside = unpack(log[t-2].reply.pulses)
    rows = [[unpack(packet.pulses) for _, packet in log[r].received] for r in (t-1, t)]
    for k, (size, prev, after) in enumerate(ports):
        values = list(inside[k])
        for row in rows:
            values.extend((row[k-1][prev][0], row[k][after][1]))
        if size == 5 and values[-1] != values[-2]:
            raise ValueError("Inconsistent double return")
        yield Fraction(sum(values[:size]), size*scale)


def calibrate(log):
    """Unshifted hand from earlier products and paired axes. No balance reports."""
    count = 0
    history = []

    def product(word):
        return word[0].x*word[1].x*word[2].x

    for own, e in zip(log[:-2], log[1:-1], strict=True):
        a = own.reply.word
        flags = [product(a)*product(p.word) for _, p in e.received]
        history.append(flags)
        for k, (_, p) in enumerate(e.received):
            reverse = len(history) >= 4 and history[-4][k] == -history[-3][k] == history[-2][k]
            if (flags[k] < 0) != reverse:
                count += p.word[1].q not in (a[1].q, network.opp[a[1].q])
        yield count


def comparison(entry, first, count, shift, totals=None):
    """Compare the predicted first input to the delivered answer."""
    axis, p = signed(first[1]), signed(first[2])
    if p not in (axis, network.opp[axis]):
        ring = network.frames.R[axis]
        sign = network.side(axis, p)
        i = ring.index(network.pole(p, sign))
        p = network.pole(ring[(i+count+shift) % 5], sign)
    reply = signed(entry.word[0])
    if totals is not None:
        aligned = reply in (p, network.opp[p])
        totals["axial" if aligned else "oblique"] += network.side(p, reply)
    return network.opp[p] != reply
