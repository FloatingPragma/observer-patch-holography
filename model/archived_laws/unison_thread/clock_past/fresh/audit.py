"""Independent slot census and one-blinded-comparison predictions."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json

import numpy as np

from .. import certify
from .packet import load
from .run import HERE

LIMIT, FULL = 75, 63
check = certify.check


def slots(mates, boundary, step):
    """Trace each actual slot back (-1) or ahead (+1) along both local chains."""
    seen = [None] * len(mates)

    def visit(i):
        if seen[i] is None:
            j = mates[i]
            seen[i] = seen[j] = -1
            p = visit(i + step) if 0 <= i % 3 + step < 3 else boundary[i // 3]
            q = visit(j + step) if 0 <= j % 3 + step < 3 else boundary[j // 3]
            seen[i] = seen[j] = p | q
        check(seen[i] >= 0, "appointment cycle")
        return seen[i]

    ends = [visit(3 * h + (2 if step < 0 else 0)) for h in range(len(boundary))]
    return ends, seen


def traces(reverse, selected):
    """Each contact appears once, addressed from its lower-numbered endpoint."""
    m, n, _ = reverse.shape
    marks = [{} for _ in range(m)]
    for i, (t, h) in enumerate(selected):
        marks[t - 1][h] = 1 << i
    state = [0] * n
    early = []
    for t, rev in enumerate(reverse):
        row = rev.ravel().tolist()
        state, meet = slots(row, state, -1)
        early.append((state.copy(), meet))
        for h, bit in marks[t].items():
            state[h] |= bit
        # Every subsequent slot inherits all vertices once this happens.
        if t + 1 >= LIMIT and min(state) == (1 << len(selected)) - 1:
            break
    state = [0] * n
    for t in reversed(range(len(early))):
        rev = reverse[t].ravel().tolist()
        p, pm = early[t]
        q = state.copy()
        for h, bit in marks[t].items():
            state[h] |= bit
        state, qm = slots(rev, state, 1)
        for h in range(n):
            yield (t + 1, h), p[h], q[h]
        for i, j in enumerate(rev):
            if i < j:
                yield (t + 1, i // 3, i % 3, j // 3, j % 3), pm[i], qm[i]


def predictor(after, missing):
    """The only inputs are the induced panel order and one absent mask.

    The returned function receives *only* two blinded bitsets and an anchor
    index. Adding a point is consistent iff its past is downward closed, its
    future upward closed and all past/future pairs are already ordered.
    """
    before = [
        sum(1 << j for j, a in enumerate(after) if a >> i & 1)
        for i in range(len(after))
    ]

    @lru_cache(None)
    def possible(p, q):
        if p & q:
            return False
        while p:
            bit = p & -p
            i = bit.bit_length() - 1
            if q & ~after[i]:
                return False
            p ^= bit
        return True

    @lru_cache(None)
    def closed(p, q):
        return all(
            not ((p >> i & 1 and before[i] & ~p) or (q >> i & 1 and after[i] & ~q))
            for i in range(len(after))
        ) and possible(p, q)

    @lru_cache(None)
    def decide(i, p, q):
        bit = 1 << i
        check(0 <= i < 6 and not ((p | q) & bit), "unmasked input")
        no = closed(p, q)
        yes = closed(p | bit, q) or closed(p, q | bit)
        check(no or yes, "inconsistent visible comparisons")
        if not (no and yes):
            return False, None
        if (p | q) & FULL != missing & ~bit:
            return True, None
        # Exactly one of the two answers would complete the forbidden mask.
        return True, not bool(missing & bit)

    return decide


def freeze(rows, after, missing):
    """No target, time, address, outcome or scope is passed to decide."""
    decide = predictor(after, missing)
    summary = {k: Counter() for k in ("unread", "contacts")}
    digest = sha256()
    picks = []
    for event, left, right in rows:
        scope = "unread" if len(event) == 2 else "contacts"
        summary[scope]["events"] += 1
        for i in range(6):
            keep = ~(1 << i)
            p, q = left & keep, right & keep
            ambiguous, prediction = decide(i, p, q)
            summary[scope]["withheld"] += 1
            summary[scope]["both_possible"] += int(ambiguous)
            if prediction is not None:
                name = (*event, i)
                digest.update(
                    (
                        json.dumps([name, p, q, prediction], separators=(",", ":"))
                        + "\n"
                    ).encode()
                )
                picks.append((scope, name, prediction))
    return summary, picks, digest.hexdigest()


def score(rows, after, missing):
    summary, picks, fingerprint = freeze(rows, after, missing)
    answers = {e: left | right for e, left, right in rows}
    groups = {k: dict(comparable=[], incomparable=[]) for k in summary}
    counts = {k: dict(comparable=[0, 0], incomparable=[0, 0]) for k in summary}
    misses = []
    truth = sha256()
    for scope, name, guess in picks:
        answer = bool(answers[name[:-1]] & 1 << name[-1])
        category = "comparable" if guess else "incomparable"
        groups[scope][category].append(name)
        counts[scope][category][0] += int(answer == guess)
        counts[scope][category][1] += 1
        truth.update(bytes([answer]))
        if answer != guess:
            misses.append(dict(name=name, predicted=guess, actual=answer))
    y = [
        sum(c[0] if k == "comparable" else c[1] - c[0] for k, c in s.items())
        for s in counts.values()
    ]
    return dict(
        scope=summary,
        passed_and_total=counts,
        passed=len(picks) - len(misses),
        total=len(picks),
        always_comparable=sum(y),
        always_incomparable=len(picks) - sum(y),
        prediction_sha256=fingerprint,
        answer_sha256=truth.hexdigest(),
        fields="write, home, [slot, peer, reverse slot], anchor index (slots and index zero-based)",
        singles=groups,
        misses=misses,
    )


def report():
    _, data = load()
    path = HERE / "panel.json"
    doc = json.loads(path.read_bytes())
    sign = data["sign"]
    rev = certify.mates(data["labels"], data["words"], sign)
    sources = list(map(tuple, doc["anchors"]))
    queries = {int(k): tuple(v) for k, v in doc["queries"].items()}
    selected = sources + [queries[k] for k in sorted(queries)]
    check(len(sources) == 6 and len(set(selected)) == len(selected), "panel")
    check(
        all(1 <= t <= LIMIT and sign[t - 1, h] for t, h in selected), "unread selection"
    )
    graph = certify.successors(rev, selected)
    check(
        [certify.future(graph, e, selected) for e in selected] == doc["future"],
        "panel order",
    )
    after = tuple(graph[e][1] for e in selected)
    absent = sorted(set(range(64)) - queries.keys())
    check(absent == doc["missing"] and len(queries) == doc["score"], "panel masks")
    first, rows = {}, []
    hist = {k: [0] * 64 for k in ("sharp75", "sharp", "closes", "contacts")}
    failures = []
    target = absent[0] if len(absent) == 1 else None
    stop = 0
    for event, left, right in traces(rev, selected):
        t, h = event[:2]
        stop = max(t, stop)
        if event in sources:
            continue
        check(not left & right, "cyclic vertex")
        bits = (left | right) & FULL
        contact = len(event) > 2
        hist["contacts" if contact else "closes"][bits] += 1
        if not contact and sign[t - 1, h]:
            hist["sharp"][bits] += 1
            if t <= LIMIT:
                hist["sharp75"][bits] += 1
                first[bits] = min(event, first.get(bits, event))
        elif t <= LIMIT:
            rows.append((event, left, right))
        if bits == target:
            failures.append(event)
    check(first == queries, "first eligible queries")
    m, n = sign.shape
    # The tail, if any, is uniformly downstream of every panel event.
    hist["closes"][FULL] += (m - stop) * n
    hist["contacts"][FULL] += (m - stop) * n * 3 // 2
    hist["sharp"][FULL] += int(np.count_nonzero(sign[stop:]))
    tail_failures = (m - stop) * n * 5 // 2 if target == FULL else 0
    check(
        sum(hist["closes"]) == m * n - 6 and sum(hist["contacts"]) == m * n * 3 // 2,
        "coverage",
    )
    return dict(
        panel_sha256=certify.digest(path),
        anchors=sources,
        missing=absent,
        counts={k: sum(v) for k, v in hist.items()},
        histograms=hist,
        explicit_through=stop,
        counterexamples=failures,
        tail_failures=tail_failures,
        singles_test=score(rows, after, target) if target is not None else None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
