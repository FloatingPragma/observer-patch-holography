"""What first responses forget. All detector inputs are from Agreement."""

from collections import Counter
from hashlib import sha256
import json
from multiprocessing import Pool
from pathlib import Path
import sys

from . import chart, ranging, receipt
from .. import reader as paths
from ... import law, order, reader
from ...motion.chart import links


def cycles(edges):
    used = set()
    for x in range(len(edges)):
        if x in used:
            continue
        row = []
        j = x
        while j not in used:
            used.add(j)
            row.append(j)
            h, k = divmod(j, 3)
            j = edges[3*h+(k-1) % 3]
        if j != x:
            raise ValueError("Contact transfer is not a permutation")
        yield row


def fixed(near, first, stop):
    """No tags. Always turn the same way, including at a lone arrival."""
    wiring = reader.wiring(near)
    traffic, active, turns, heard = [first], [], [], []
    older = last = [1]*len(near)
    for r in range(stop):
        current = traffic[r]
        active.extend((r, h) for h, row in enumerate(current) if sum(row) % 2)
        new = [-older[h] if sum(current[h]) % 2 or len({last[x] for x in peers}) > 1
               else older[h] for h, peers in enumerate(near)]
        turns.append(new)
        heard.append([new[h] < 0 or any(last[j] < 0 for j in peers)
                      for h, peers in enumerate(near)])
        older, last = last, new
        traffic.append(reader.cross([row[1:]+row[:1] for row in current], wiring))
    heard.append([any(last[j] < 0 for j in peers) for peers in near])
    predicted = [next((r for r, x in enumerate(column) if x), -1)
                 for column in zip(*heard, strict=True)]
    if predicted != receipt.nearest(near, active, stop):
        raise ValueError("Detector disagrees with minimum rule")
    return traffic, turns, predicted


def on_cycles(rings, distance, first, stop):
    """Read occupations at a given delay by index on each cycle."""
    answer = [stop+1]*len(first)
    for r in range(stop):
        odd = set()
        for row in rings:
            for i, x in enumerate(row):
                h, k = divmod(x, 3)
                if first[h][k]:
                    odd.symmetric_difference_update([row[(i+r) % len(row)]//3])
        for h in odd:
            for j, d in distance[h].items():
                answer[j] = min(answer[j], r+d)
    return [t if t <= stop else -1 for t in answer]


def batch(kernel, pool, near, level, plan, isolated=False):
    digest = sha256()
    wiring = reader.wiring(near)
    rings = list(cycles(links(near)))
    distance = [paths.distances(near, h) for h in range(len(near))]
    stop = (5, 11)[level]
    errors, changes = [0, 0, 0], Counter()
    previous = None
    for i, (line, data) in enumerate(order.verified(kernel, "agreement", plan, pool, level=level)):
        if data["near"] != near or len(data["books"][0]) != stop+2:
            raise ValueError("Different chart")
        digest.update(line)
        books = data["books"]
        first = [[int(x != 0) for x in chart.inputs(b, row, 1)]
                 for b, row in zip(books, wiring, strict=True)]
        trips, turns, predicted = fixed(near, first, stop)
        if on_cycles(rings, distance, first, stop) != predicted:
            raise ValueError("Different cycle prediction")
        actual = [[b[r][0][0] for b in books] for r in range(1, stop+1)]
        for h, book in enumerate(books):
            errors[0] += sum(receipt.errors(trips[r][h], [int(x != 0) for x in
                              chart.inputs(book, wiring[h], r+1)]) for r in range(1, stop+1))
            errors[2] += predicted[h] != receipt.observe(book)
        errors[1] += sum(receipt.errors(a, b) for a, b in zip(turns, actual, strict=True))
        if isolated and i < len(plan)-1:
            if i % 2 == 0:
                previous = actual
            else:
                changes[next((r for r, (a, b) in enumerate(zip(previous, actual, strict=True), 1)
                              if a != b), 0)] += 1
    return dict(count=len(plan), books=digest.hexdigest(), errors=errors,
                first_difference=sorted(changes.items()))


def experiment(kernel):
    folder = Path(__file__).parent
    controls = json.loads((folder/"ranging.json").read_text())
    old = json.loads((folder/"opening.json").read_text())
    rows = []
    with Pool(8) as pool:
        for i in (0, 1):
            near = law.network.levels()[i][0].across.tolist()
            edges = links(near)
            plan = [(s, m) for s, m, _, _ in ranging.prepare(i, edges)]+[(45900000+i, [])]
            single = batch(kernel, pool, near, i, plan, True)
            if single["books"] != controls[i]["agreement"]["books"]:
                raise ValueError("Different isolated preparations")
            if i:
                prior = batch(kernel, pool, near, i, [(48700000+j, None) for j in range(256)])
                if prior["books"] != old["books"]:
                    raise ValueError("Different ordinary preparations")
            start = 48800000+1000*i
            new = batch(kernel, pool, near, i, [(start+j, None) for j in range(128)])
            sizes = sorted(Counter(map(len, cycles(edges))).items())
            rows.append(dict(level=i, cycles=sizes, isolated=single,
                             original=prior if i else None, fresh=new))
    return rows


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
