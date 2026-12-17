"""Complete the primary's public records after a field estimate, using only load reports."""

import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import log2

from ..stationarity.ceiling import enumerate_words, law, preparation
from .response import HERE, load

CHOSEN = (785, 790, 1106, 1118)


def histories():
    """Private tape multiplicity enters the probability, never the decoder."""
    reg, labels, edges, entries, _ = preparation()
    terminal = {}
    obs = []
    for (i, j), r in zip(edges, entries, strict=True):
        obs.extend(r["incoming"])
        terminal[i], terminal[j] = r["outgoing"]
    obs.extend(terminal[i] for i in range(len(reg["sites"])))
    raw = enumerate_words(labels, edges)
    grouped = defaultdict(Counter)
    for (w, f, tape), p in raw.items():
        r = tuple(a for e in tape for a in e[2:4]) + tuple(law.LOADS[x] for x in w)
        grouped[f][r] += p * 8192
    for group in grouped.values():
        for r, v in group.items():
            assert v.denominator == 1
            group[r] = int(v)
    return grouped, tuple(obs), len(raw)


@lru_cache
def minimal(rows, start=32):
    """Binary questions after conditioning on the field. Minimize worst depth."""
    if len(rows) == 1:
        return 0, rows[0]
    options = []
    for i in range(start, 47):
        values = sorted({r[i] for r in rows})
        if len(values) < 2:
            continue
        assert values == [1, 2]
        parts = [minimal(tuple(r for r in rows if r[i] == v), start) for v in values]
        options.append((1 + max(b[0] for b in parts), (i, *(b[1] for b in parts))))
    return min(options, key=lambda q: q[0])


def fixed(grouped):
    """Find every minimum subset of the 32 intake and 15 final load readings."""
    diffs = {
        frozenset(i for i in range(47) if a[i] != b[i])
        for group in grouped.values()
        for a, b in combinations(group, 2)
    }
    important = sorted(set.union(set(), *diffs))
    assert important
    for k in range(1, 6):
        winners = [
            x
            for x in combinations(important, k)
            if all(d.intersection(x) for d in diffs)
        ]
        if winners:
            return winners
    raise ValueError("more than five needed")


def entropy(weights):
    return sum(-n / 8192 * log2(n / 8192) for n in weights)


def study():
    reg, fields, matched = load()
    grouped, obs, branches = histories()
    archive = fields[matched]
    assert obs in grouped[archive]
    weights = [(f, sum(grouped[f].values())) for f in sorted(grouped)]
    census = json.loads((HERE.parent / "stationarity" / "ceiling.json").read_text())
    assert [[list(f), n] for f, n in weights] == census["words"]
    sites = reg["sites"]
    winners = fixed(grouped)
    homes = [[sites[i - 32] for i in s] for s in winners if min(s) >= 32]
    assert list(CHOSEN) in homes
    expected_depth = 0
    depths, combined = Counter(), Counter()
    classes = []

    def short(r):
        return "".join(str(r[32 + sites.index(i)]) for i in CHOSEN)

    for f, n in weights:
        group = grouped[f]
        depth, rules = minimal(tuple(sorted(group)))
        depths[depth] += 1
        length, tree = minimal(tuple(sorted(group)), 0)
        assert length == (len(group) - 1).bit_length()
        combined[length] += 1
        assert len({short(r) for r in group}) == len(group)
        answers = {}
        for target, p in group.items():
            node = rules
            questions = []
            while len(node) == 3:
                i = node[0]
                questions.append(sites[i - 32])
                node = node[target[i]]
            assert target == node
            expected_depth += p * len(questions)
            idx = []
            node = tree
            while len(node) == 3:
                idx.append(node[0])
                node = node[target[node[0]]]
            assert node == target
            answers[short(target)] = ["".join(map(str, target)), p, questions, idx]
        classes.append(answers)
    h_field = entropy(n for _, n in weights)
    h_full = entropy(n for g in grouped.values() for n in g.values())
    summary = {
        "manifest": reg["sha256"],
        "sites": sites,
        "raw": branches,
        "public": sum(map(len, grouped.values())),
        "field_multiplicity": {
            str(k): n for k, n in sorted(Counter(map(len, grouped.values())).items())
        },
        "minimum_fixed": len(winners[0]),
        "number_minima": len(winners),
        "terminal_minima": homes,
        "adaptive_depths": {str(k): v for k, v in sorted(depths.items())},
        "adaptive_all": {str(k): v for k, v in sorted(combined.items())},
        "observed_identifying_terminal_singles": [
            s
            for i, s in enumerate(sites, 32)
            if obs[i] == 1 and sum(r[i] == 1 for r in grouped[archive]) == 1
        ],
        "questions_numerator_per_8192": expected_depth,
        "has_doubles_in_every_case": all(
            2 in r[32:] for g in grouped.values() for r in g
        ),
        "using_incoming_only": sum(len({r[:32] for r in g}) for g in grouped.values()),
        "different_weights_within_field": sum(
            len(set(g.values())) > 1 for g in grouped.values()
        ),
        "field_bits": round(h_field, 12),
        "public_bits": round(h_full, 12),
        "residual_bits": round(h_full - h_field, 12),
        "fixed_homes": list(CHOSEN),
        "archive_index": matched,
        "archive_load_key": short(obs),
        "archive_choices": classes[matched],
    }
    return summary, classes


if __name__ == "__main__":
    out, report = study()
    (HERE / "history.json").write_text(json.dumps(out, indent=2) + "\n")
    (HERE / "public.json").write_text(json.dumps(report, separators=(",", ":")) + "\n")
    print(out)
