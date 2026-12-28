"""Build the forecast dictionary from old paying sides and the installed graph only."""

from collections import defaultdict
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parents[2]
sys.path.insert(0, str(PUBLIC))
from opening import prepare

N = 38
LENGTH = 155
PLANS = ((0, 0, 1, 8), (0, 1, 1, 8))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def one_unit(hand, graph, source):
    """Only one surplus. Its current site is its unique eligible payer."""
    site = source
    while True:
        side = hand[site]
        dest = graph[site][side]
        hand[site] = (side + 1) % 3
        if dest >= N:
            assert 32 <= site <= 37
            return site - 32
        site = dest


def bulk(graph, openings, *, complete=False):
    """Derive the first 155 bits of 0's book and the final paying sides."""
    hand = np.array(openings, dtype=np.int16)
    stock = np.zeros_like(hand)  # surplus over the occupied working sites
    stock[:, 0] = 178
    word = np.zeros((len(openings), LENGTH), dtype=np.uint8)
    full_books = [bytearray() for _ in openings] if complete else []
    offset = np.zeros(len(openings), dtype=np.int16)
    lane = 0  # a first empty half at lane 1 would write no entries
    while stock.any():
        active = slice(lane, N, 2)
        old = hand[:, active].copy()
        paid = np.minimum(stock[:, active], 3)
        hand[:, active] = (old + paid) % 3
        stock[:, active] -= paid
        at_zero = np.zeros(len(hand), dtype=np.int16) if lane else paid[:, 0]
        for index, site in enumerate(range(lane, N, 2)):
            rotor = old[:, index]
            count = paid[:, index]
            for side, dest in enumerate(graph[site]):
                if dest >= N:
                    continue
                assert (site % 2) != (dest % 2)
                enters = ((side - rotor) % 3) < count
                stock[:, dest] += enters
                if dest == 0:
                    at_zero += enters
        for step in range(3):
            rows = np.flatnonzero((at_zero > step) & (offset < LENGTH))
            word[rows, offset[rows]] = lane  # 0 pays in lane 0, receives in lane 1
            offset[rows] += 1
        if complete:
            for book, count in zip(full_books, at_zero):
                book.extend(bytes([lane]) * int(count))
        lane = 1 - lane
    assert np.all(offset == LENGTH)
    return (full_books if complete else word), hand


def geometry():
    installation = prepare(0, placement=1)
    assert np.flatnonzero(installation.active).tolist() == list(range(N))
    return installation.near[:N].tolist()


def derive():
    graph = geometry()
    labels, openings = [], []
    for seed in (1879, 1901):
        source = PUBLIC / "experiments/three_source" / f"census-{seed}.json.gz"
        for row in load(source)["entries"]:
            i, j, key = row[:3]
            sides = list(bytes.fromhex(key))
            for intervention in (0, 1):
                initial = sides.copy()
                if intervention:
                    one_unit(initial, graph, 8)
                openings.append(initial)
                labels.append([seed, i, j, intervention])
    words, ends = bulk(graph, openings)
    result = []
    for start, end, word, label in zip(openings, ends, words, labels, strict=True):
        expected = []
        for plan in PLANS:
            counts = [0] * 6
            hand = end.tolist()
            for unit in plan:
                counts[one_unit(hand, graph, unit)] += 1
            expected.append(counts)
        result.append([label, bytes(start).hex(), word.tobytes().hex(), expected])
    return result


def build_reader(model):
    """Refine only words for which model forecasts disagree, before loading observations."""
    groups = defaultdict(list)
    for label, start, word, answers in model:
        result = tuple(map(tuple, answers))
        groups[bytes.fromhex(word)].append((tuple(label), list(bytes.fromhex(start)), result))
    decoder = {}
    ties = {}
    graph = geometry()
    for word, cases in groups.items():
        answers = {o for _, _, o in cases}
        if len(answers) == 1:
            decoder[word] = answers.pop()
            continue
        books, _ = bulk(graph, [start for _, start, _ in cases], complete=True)
        pending = set(range(len(cases)))
        for length in range(LENGTH + 1, max(map(len, books)) + 1):
            candidates = defaultdict(set)
            for i in pending:
                if len(books[i]) < length:
                    raise ValueError("The shorter book still has an unresolved forecast.")
                candidates[bytes(books[i][:length])].add(cases[i][2])
            resolved = []
            for i in pending:
                prefix = bytes(books[i][:length])
                if len(candidates[prefix]) == 1:
                    decoder[prefix] = cases[i][2]
                    ties[cases[i][0]] = (length, bytes(books[i]))
                    resolved.append(i)
            pending.difference_update(resolved)
            if not pending:
                break
        if pending:
            raise ValueError("Complete derived books give conflicting forecasts.")
    return decoder, ties
