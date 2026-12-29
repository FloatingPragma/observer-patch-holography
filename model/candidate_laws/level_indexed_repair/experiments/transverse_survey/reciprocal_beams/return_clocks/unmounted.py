"""Infer a hidden path's credit increments from exterior issues at ordinary clearances."""

from collections import Counter, defaultdict
from itertools import product

if __package__:
    from .predict import phase_of
else:
    from predict import phase_of

# Adjugate of the three-relay balance matrix with diagonal 3 and off-diagonal -1.
ADJ = ((8, 3, 1), (3, 9, 3), (1, 3, 8))
Q = 21
CALIBRATE = 48


def rotations(line, near):
    # At clearance, the last issued doors (last in each rotation) have no cycle.
    all_orders = []
    for h in line:
        ports = near[h]
        all_orders.append([ports[i:] + ports[:i] for i in range(3)])
    states = {}
    for orders in product(*all_orders):
        if any(orders[i][-1] == line[i + 1] and orders[i + 1][-1] == line[i]
               for i in (0, 1)):
            continue
        z = phase_of(orders, line, 0)
        assert z not in states
        states[z] = orders
    assert set(states) == set(range(Q))
    return states


def weight(incoming):
    return sum(a * b for a, b in zip(ADJ[0], incoming, strict=True))


def advance(line, states, phase, incoming):
    """No internal events, counts or once-per-visit service assumption."""
    back, end = divmod(phase + weight(incoming), Q)
    part = []
    for old, new in zip(states[phase], states[end]):
        part.append(old[:old.index(new[0])])
    rhs = [n - len(row) + sum(h in rem for rem in part)
           for h, row, n in zip(line, part, incoming, strict=True)]
    turns = [divmod(sum(a * b for a, b in zip(row, rhs)), Q) for row in ADJ]
    assert all(t >= 0 and rem == 0 for t, rem in turns)
    ticks = tuple(3 * t + len(row) for (t, _), row in zip(turns, part))
    assert turns[0][0] + int(0 in part[0]) == back
    return end, ticks + (back,)


def observations(row, witness):
    """Compare the two ends of all path contacts. Send only outer counts to advance."""
    line, outer = row["line"], row["outer"]
    homes = line + outer
    near = {h: row["ports"][str(h)]["near"] for h in homes}
    slots = {h: row["ports"][str(h)]["priority"] for h in homes}
    assert outer[0] == 0 and witness in outer and witness in near[line[1]]
    assert sorted(v for h in line for v in near[h] if v not in line) == sorted(outer)
    assert 0 in near[line[0]] and all(v in near[h] for h, v in zip(line, line[1:]))
    words = {h: bytes.fromhex(row["words"][str(h)]) for h in homes}
    assert len(set(homes)) == 8
    for h in homes:
        doors = [w & 7 for w in words[h] if (w & 7) < 3]
        assert all(y == (x + 1) % 3 for x, y in zip(doors, doors[1:]))
    start = [0] * len(homes)
    for end in row["cuts"]:
        sent, received = defaultdict(list), defaultdict(list)
        ticks, issues = Counter(), Counter()
        for h, lo, hi in zip(homes, start, end, strict=True):
            assert lo <= hi <= len(words[h])
            for w in words[h][lo:hi]:
                op = w & 7
                assert op < 6
                if op < 3:
                    issues[h] += 1
                    v = near[h][op]
                    if h in line or v in line:
                        sent[h, v].append(w >> 3)
                else:
                    v = slots[h][op - 3]
                    if h in line or v in line:
                        received[v, h].append(w >> 3)
                    ticks[h] += 1
        assert sent == received
        assert all(ticks[h] == issues[h] for h in line)
        inputs = tuple(sum(len(sent[o, h]) for o in outer) for h in line)
        truth = tuple(ticks[h] for h in line) + (len(received[line[0], 0]),)
        yield inputs, truth, len(received[line[1], witness])
        start = end
    assert start == [len(words[h]) for h in homes]


def unique(options):
    return [len(set(v)) == 1 for v in zip(*options, strict=True)]


def infer(line, states, inputs, initial):
    # Keep one full continuation per admissible calibration phase. No future
    # receipts enter the reconstruction, even to prune earlier ambiguities.
    histories = []
    for z in initial:
        answers = []
        for batch in inputs:
            z, answer = advance(line, states, z, batch)
            answers.append(answer)
        histories.append(answers)
    return histories


def calibrate(line, states, middle, sample, mode):
    """Use only the incoming counts and the two designated external reports."""
    phases = set(states)
    if mode == "none":
        return phases
    for batch, back, observed in sample:
        next_set = set()
        for phase in phases:
            end, result = advance(line, states, phase, batch)
            if result[-1] != back:
                continue
            turns, rem = divmod(result[1], 3)
            expected = turns + int(middle in states[phase][1][:rem])
            if mode == "first" or expected == observed:
                next_set.add(end)
        phases = next_set
        assert phases
    return phases


def score(row):
    near = {int(h): site["near"] for h, site in row["ports"].items()}
    line = row["line"]
    states = rotations(line, near)
    middle, = [h for h in row["outer"] if h in near[line[1]]]
    data = list(observations(row, middle))
    assert len(data) == CALIBRATE + 24
    sample = [(b, t[-1], m) for b, t, m in data[:CALIBRATE]]
    inputs, answers, _ = zip(*data[CALIBRATE:])
    out = {}
    for mode in ("none", "first", "both"):
        phases = calibrate(line, states, middle, sample, mode)
        history = infer(line, states, inputs, phases)
        assert list(answers) in history
        flags = [unique(row) for row in zip(*history, strict=True)]
        out[mode] = dict(phases=len(phases), clocks=sum(sum(f[:3]) for f in flags),
                         returns=sum(f[3] for f in flags))
    return out


def audit(rows):
    assert set(rows) == {f"{level}/{seed}" for level in range(5) for seed in range(1511, 1515)}
    results = {name: score(row) for name, row in rows.items()}
    summary = {}
    for label, seeds in (("design", (1511, 1512)), ("transfer", (1513, 1514))):
        group = [results[f"{level}/{seed}"] for level in range(5) for seed in seeds]
        summary[label] = {
            mode: dict(clocks=sum(r[mode]["clocks"] for r in group),
                       returns=sum(r[mode]["returns"] for r in group),
                       phases=[r[mode]["phases"] for r in group])
            for mode in ("none", "first", "both")
        }
    return summary
