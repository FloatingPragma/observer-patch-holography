"""Replay a free history into local question lists. Discard its execution order."""

from math import exp, log, log1p, sqrt
from collections import deque
import numpy as np

from . import run, read


def history(row):
    """Expand the compact replay into one ordered tape per participant."""
    arm, _, boundary, order, pages = row
    if arm != "free":
        raise ValueError("Expected uninterrupted proposals")
    mesh, _, cycles = run.layout()
    faces = [tuple(sorted(set(mesh.pair[c != 0].ravel().tolist()))) for c in cycles.T]
    heads = [0] * 20
    keys = [[] for _ in range(20)]
    for pos, h in enumerate(bytes.fromhex(order)):
        i = heads[h]
        heads[h] += 1
        kind, edge = pages[h][i][:2]
        homes = faces[edge] if kind == 1 else mesh.pair[edge]
        if homes[0] != h:
            raise ValueError("Wrong question owner")
        for a in homes:
            keys[a].append([h, i, int(pos >= boundary)])
    if heads != list(map(len, pages)):
        raise ValueError("Missing question")
    # Store only local references to the common records, no scheduler counts.
    copies = run.publish([run.json.dumps(p).encode() for p in keys])
    return [run.json.loads(copies[h]) for h in range(20)], pages, faces


def merge(tapes, pages, faces, reverse):
    pairs = run.layout()[0].pair.tolist()
    queues = [deque(q) for q in tapes]
    while True:
        candidates = [q[0] for q in queues if q]
        if not candidates:
            return
        for key in sorted(candidates, reverse=reverse):
            owner, index, cleanup = key
            row = pages[owner][index]
            homes = faces[row[1]] if row[0] == 1 else pairs[row[1]]
            if all(queues[h] and queues[h][0] == key for h in homes):
                for h in homes:
                    queues[h].popleft()
                yield row, homes, cleanup
                break
        else:
            raise ValueError("Contradictory local order")


def score(row, reverse=False):
    """Use only the delivered opening and preceding participant reports."""
    trial = row[1]
    tapes, pages, faces = history(row)
    _, D, C = run.layout()
    q = np.zeros(20, int)
    q[0] = 1 - 2 * (trial % 2)
    q[4] = -q[0]
    spare = np.zeros(20, int)
    spare[[0, 6]] = run.SPARE[(trial // 2) % 4]
    origin = spare + 2 * q * q
    upper = [True] * 20
    signed = np.zeros(30, int)
    flow = np.zeros(30, int)
    touched = set()
    totals = np.zeros((2, 3))
    closed = False
    for report, homes, cleanup in merge(tapes, pages, faces, reverse):
        kind, e, bit, mask, code, *labels = report
        outcome = run.OUT[code]
        if not (
            0 <= mask < 2 ** len(homes)
            and (mask + 1 == 2 ** len(homes)) == (outcome != "waiting")
        ):
            raise ValueError("Inconsistent answer mask")
        if kind == 1:
            if outcome == "stable":
                face = C[:, e]
                # Nearest multiple of five. Opposite orientations give the same result.
                flow -= face * round(int(face @ flow) / 5)
            elif outcome != "waiting":
                raise ValueError("Unexpected ordinary release")
            continue
        if cleanup:
            raise ValueError("Only faces can clear")
        i, j = homes
        # The next clock is selected before using any of its answers.
        for place, h in enumerate(homes):
            due = int(flow[e]) * (1 - 2 * place)
            if upper[h] and due > 0:
                p = exp(((3 + sqrt(5)) / 2 - 3 - spare[h] / 2) / 16)
                shift = -due / (25 * 32)
                yes = (mask >> place) & 1
                gain = shift if yes else log1p(-p * exp(shift)) - log1p(-p)
                totals[int(e not in touched)] += [1, yes, gain]
        if outcome == "transferred":
            change = 2 * bit - 1
            spare[i] += change
            spare[j] -= change
        elif outcome in ("strict", "odd"):
            a, b = int(q[i]), int(q[j])
            x = (a + b) // 2 + (a + b) % 2 * bit
            y = a + b - x
            if a == x:
                continue
            change = int(spare[j] - spare[i]) + 2 * (b * b - a * a)
            updated = signed[e] + x - a
            cost = updated**2 - signed[e] ** 2
            signed[e] = updated
            spare[i] += change - 2 * (x * x - a * a) - cost
            spare[j] += -change - 2 * (y * y - b * b) - cost
            q[i], q[j] = x, y
            upper[i], upper[j] = upper[j], upper[i]
            readers = [h for h in homes if not q[h]]
            for h, tag in zip(readers, labels[len(readers) :], strict=True):
                upper[h] = tag == 4
            if outcome == "strict":
                if closed:
                    raise ValueError("Second cancellation")
                closed = True
        else:
            continue
        touched.add(e)
        flow[e] += 25 * change
        if spare[i] < 0 or spare[j] < 0:
            raise ValueError("Overdraft")
    delta = spare + 2 * q * q + abs(D) @ (signed**2) - origin
    if not closed or q.any() or not np.array_equal(D @ flow, 25 * delta):
        raise ValueError("Unbalanced work")
    if max(abs(C.T @ flow)) > 2:
        raise ValueError("Unfinished comparison")
    return totals, flow, delta


if __name__ == "__main__":
    results = [score(row) for row in read.records() if row[0] == "free"]
    print(np.sum([x[0] for x in results], axis=0))
