"""An order test on direct messages, with no phase correction."""

from collections import Counter
from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from ..echo import chart, trial as angular
from ... import law, order, reader
from ...motion.chart import links
from ...repair.dates import strip

QUIET = "--++--++--+"
EXPECTED = (QUIET, QUIET, "--++-+--+++", "--++-++--++")


def qualifies(word):
    return 0 not in word and word[0] != word[3] and word[:2] != word[2:]


def race(stream):
    """Stop when the first event is visible. The inputs have no timestamps."""
    initial = []
    start = []
    previous, rises = None, 0
    for turn, sign in stream:
        if not sign:
            return "gap"
        if len(initial) < 4:
            start.append(turn)
            initial.append(sign)
            if len(initial) == 4:
                if start != [-1, -1, 1, 1]:
                    return "unsynchronized"
                if not qualifies(initial):
                    return "unqualified"
                window = initial[:]
        else:
            window = window[1:]+[sign]
            rises += previous < turn
            if window == initial or rises == 2:
                return "tie" if window == initial and rises == 2 else (
                    "tags" if window == initial else "turns")
        previous = turn
    return "missing"


def direct(book, h):
    """Turn and tag detector on one book. Slots are fixed by the contact chart."""
    if h == 0:
        for own, heard, _ in book[1:-1]:
            yield own[0], chart.slots(heard[2])[0]
    elif h == 8:
        for _, heard, _ in book[2:]:
            yield heard[0][0], chart.slots(heard[1])[2]
    else:
        raise ValueError("Unregistered listener")


def schedule(edges):
    for arm, empty in enumerate(((), (3, 5), (0, 1))):
        occupied = [i for i in range(len(edges)) if edges[i] not in empty]
        for j in range(512):
            yield 49400000+1000*arm+j, occupied


def check(stream, group, h):
    turns, signs = zip(*stream, strict=True)
    if turns != tuple(1 if x == "+" else -1 for x in EXPECTED[group]):
        raise ValueError("Missed turn sequence")
    gap = next((i for i, x in enumerate(signs, 1) if not x), 0)
    if group == 3:
        if gap != (7 if h == 0 else 5):
            raise ValueError("Missed interruption")
    elif gap or signs[6:] != signs[:-6]:
        raise ValueError("Missed tag recurrence")


def run(kernel, pool):
    near = law.network.levels()[1][0].across.tolist()
    edges, wiring = links(near), reader.wiring(near)
    if (edges[2], edges[25], near[8][0]) != (24, 35, 0):
        raise ValueError("Wrong chart")
    hashes = [sha256() for _ in range(3)]
    observations = [[Counter() for _ in EXPECTED] for _ in range(2)]
    selected = [[] for _ in EXPECTED]
    args = list(schedule(edges))
    both = Counter()
    for i, (line, data) in enumerate(order.verified(kernel, "agreement", args, pool)):
        arm = i//512
        hashes[arm].update(line)
        books = data["books"]
        if data["near"] != near or len(books[0]) != 13:
            raise ValueError("Unexpected settlement")
        streams = [list(direct(books[h], h)) for h in (0, 8)]
        answers = [race(row) for row in streams]
        # Reveal the preparation and reference signals only after the local readings.
        first = chart.inputs(books[0], wiring[0], 1)
        group = arm+int(arm == 2 and first[2] == 1)
        both[group, *answers] += 1
        for j, (h, row, answer) in enumerate(zip((0, 8), streams, answers, strict=True)):
            check(row, group, h)
            signs = tuple(x for _, x in row)
            if signs[0] and qualifies(signs[:4]):
                if answer != ("tags", "tags", "turns", "gap")[group]:
                    raise ValueError("Unexpected event order")
            observations[j][group][signs[:6], answer] += 1
        if len(selected[group]) < 64:
            selected[group].append([reader.turn.evidence(*strip(near, 0, entry))
                                    for entry in books[0][1:-1]])

    scores = []
    for group, samples in enumerate(selected):
        bits = angular.infer(samples)
        inferred = "".join("-" if bits & (1 << j) else "+" for j in range(11))
        scores.append(inferred)
    matched = []
    for h, row in zip((0, 8), observations, strict=True):
        for width in (4, 6):
            def words(g):
                result = Counter()
                for (signs, answer), n in row[g].items():
                    if answer in ("tags", "turns"):
                        result[signs[:width]] += n
                return result
            common = words(0) & words(1) & words(2)
            matched.append([h, width, len(common), sum(common.values())])
    return dict(books=[digest.hexdigest() for digest in hashes],
                joint=[[*k, v] for k, v in sorted(both.items())],
                matched=matched, angular=scores)


if __name__ == "__main__":
    with Pool(8) as pool:
        print(json.dumps(run(sys.argv[1], pool), indent=2))
