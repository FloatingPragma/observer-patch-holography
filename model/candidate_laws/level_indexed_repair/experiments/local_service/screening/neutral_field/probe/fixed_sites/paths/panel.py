"""A frozen menu of directional probe words, built from the known cold opening."""
from collections import Counter, defaultdict
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from cycle import CYCLE, PROBE, SOURCE, pay_one  # noqa: E402

DEPTHS = (1, 2, 3, 8)


def flight(doors, hands):
    """Encode each actual outgoing side, including the side to the collector."""
    route = bytearray()
    u = PROBE
    while u < len(doors):
        side = hands[u]
        route.append(3 * u + side)
        hands[u] = (side + 1) % 3
        u = doors[u][side]
    return bytes(route)


def menu(doors, initial):
    reached = {PROBE}
    while True:
        more = {v for u in reached for v in doors[u] if v < len(doors)}
        if more <= reached:
            break
        reached.update(more)
    assert len(reached) == len(doors)

    hands = initial.copy()
    traces = []
    distinct = set()
    for _ in range(CYCLE):
        distinct.add(bytes(hands))
        probe_hands = hands.copy()
        traces.append(tuple(flight(doors, probe_hands) for _ in range(DEPTHS[-1])))
        pay_one(doors, hands, SOURCE)
    assert len(distinct) == CYCLE and hands == initial
    return traces


def source_sign(dose):
    return (-dose + 1) % 3 - 1


def by_prefix(traces, length):
    groups = defaultdict(list)
    for dose, trace in enumerate(traces):
        groups[trace[:length]].append(dose)
    return groups


def classify(traces):
    scores = {}
    first_single = None
    ambiguous = None
    for length in DEPTHS:
        classes = by_prefix(traces, length)
        counts = Counter()
        exact_dose = 0
        rivals = []
        for doses in classes.values():
            signs = {source_sign(n) for n in doses}
            counts[len(signs)] += len(doses)
            exact_dose += len(doses) == 1
            if len(signs) == 1:
                if length == 1 and (first_single is None or doses[0] < first_single):
                    first_single = doses[0]
            else:
                second = next(n for n in doses if source_sign(n) != source_sign(doses[0]))
                rivals.append((doses[0], second))
        if rivals:
            ambiguous = (length, min(rivals))
        assert sum(counts.values()) == CYCLE
        scores[str(length)] = {
            "dosesByPossibleSignCount": [counts[k] for k in (1, 2, 3)],
            "exactDoses": exact_dose,
            "distinctProbeSequences": len(classes),
        }
    return scores, first_single, ambiguous
