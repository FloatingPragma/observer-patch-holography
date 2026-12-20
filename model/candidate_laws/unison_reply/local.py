"""Infer a sign from one neighbor's own two schedules. Validate only at seal."""

from dataclasses import asdict, dataclass
from itertools import product
import json

import numpy as np

from ..chime import memory, sphere

OPTIONS = ((0, 0), (2, 0), (1, 0), (1, -1), (1, 1))
KEYS = [str(i) for i in range(1990001, 1990007)]
STAGES = ("strict", "loads", "other_signs")


@dataclass(frozen=True)
class Detector:
    home: int
    load: int
    first: tuple
    closing: tuple
    second: tuple


def ranked(detector, assignment):
    """Assignment follows detector.first. Stable sorting preserves initial ties."""

    def score(i):
        load, hand = assignment[i]
        d = detector.load - load
        return d * detector.closing[i] - abs(d) * (1 + hand) / 2

    return tuple(detector.first[i] for i in sorted(range(3), key=score, reverse=True))


def survivors(detector):
    if detector.load not in (0, 2):
        raise ValueError("need nonsingle detector")
    if (
        len(set(detector.first)) != 3
        or sorted(detector.first) != sorted(detector.second)
        or len(detector.closing) != 3
        or not np.isfinite(detector.closing).all()
    ):
        raise ValueError("bad local slots")
    return [
        row
        for row in product(OPTIONS, repeat=3)
        if ranked(detector, row) == detector.second
    ]


def call(rows, index):
    signs = {row[index][1] for row in rows}
    if not signs:
        raise ValueError("incompatible order")
    return next(iter(signs)) if len(signs) == 1 and 0 not in signs else None


def freeze(detector):
    """Strict decoder. Its argument contains only one home's measurements."""
    rows = survivors(detector)
    return rows, [call(rows, j) for j in range(3)]


def conditional(rows, loads, other):
    # "other" has no target entry. The caller supplies only the two other signs.
    return [
        row
        for row in rows
        if tuple(x[0] for x in row) == loads
        and all(row[i][1] == sign for i, sign in other.items())
    ]


def view(b, load, peers, closing, edge):
    first = tuple(map(int, peers[0]))
    return Detector(
        b,
        load,
        first,
        tuple(float(closing[edge[j]]) * (1 if b < j else -1) for j in first),
        tuple(map(int, peers[1])),
    )


def summary(rows):
    return dict(
        receivers=len(rows),
        thread_impossible=sum(r["thread_impossible"] for r in rows),
        tests=3 * len(rows),
        nonzero=sum(r["active"] for r in rows),
        **{
            stage: {
                key: sum(r[stage][key] for r in rows)
                for key in ("correct", "false", "missed")
            }
            for stage in STAGES
        },
    )


def assess(key, detector, rows, predictions, actual):
    if actual not in rows:
        raise ValueError("true assignment excluded")
    loads = tuple(x[0] for x in actual)
    loaded = conditional(rows, loads, {})
    answer = dict(
        thread_impossible=not any(all(h == 0 for _, h in row) for row in rows),
        active=sum(h != 0 for _, h in actual),
    )
    witnesses = []
    for stage in STAGES:
        correct = wrong = miss = 0
        for i, a in enumerate(detector.first):
            if stage == "strict":
                allowed = rows
                guess = predictions[i]
            else:
                extra = (
                    {}
                    if stage == "loads"
                    else {j: h for j, (_, h) in enumerate(actual) if j != i}
                )
                allowed = conditional(loaded, loads, extra)
                guess = call(allowed, i)
            # The target is disclosed only to the audit.
            truth = actual[i][1]
            if guess is None:
                miss += int(truth != 0)
                continue
            if guess != truth:
                wrong += 1
                continue
            correct += 1
            orders = {}
            for sign in (-1, 0, 1):
                choice = list(actual)
                choice[i] = (1, sign)
                orders[str(sign)] = ranked(detector, choice)
            witnesses.append(
                dict(
                    stage=stage,
                    key=key,
                    sender=a,
                    detector=asdict(detector),
                    surviving=len(allowed),
                    prediction=guess,
                    observed=truth,
                    thread_impossible=answer["thread_impossible"],
                    sealed_assignment=actual,
                    fixed_input_orders=orders,
                )
            )
        answer[stage] = dict(correct=correct, false=wrong, missed=miss)
    if any(x["false"] for x in (answer[k] for k in STAGES)):
        raise ValueError("false sign inference")
    return answer, witnesses


def one_bit(detector, sender, spectator, field, value):
    """Post hoc reduction. Condition on a single yes at one other peer."""
    if sender == spectator or field not in ("load", "hand"):
        raise ValueError("not a separate report")
    index = detector.first.index(sender)
    j = detector.first.index(spectator)
    column = int(field == "hand")
    candidates = [row for row in product(OPTIONS, repeat=3) if row[j][column] == value]
    allowed = [row for row in candidates if ranked(detector, row) == detector.second]
    # Thread can still record nonzero hands. Ignore them only in the ranking.
    thread = any(
        ranked(detector, [(q, 0) for q, _ in row]) == detector.second
        for row in candidates
    )
    return dict(
        sender=sender,
        spectator=spectator,
        field=field,
        value=value,
        prediction=call(allowed, index),
        surviving=len(allowed),
        thread_possible=thread,
        detector=asdict(detector),
    )


def followup(key, detector, rows, words, actual):
    # B's own first contacts can reveal a change at a peer. If the peer
    # ended single, a change anywhere on this write required a sharp sign.
    changes = [int(w) // 9 % 3 != int(w) % 3 for w in words]
    extra = [
        r
        for r in rows
        if all(not z or x != (1, 0) for z, x in zip(changes, r, strict=True))
    ]
    if actual not in extra:
        raise ValueError("contact-change check")
    count = sum(call(extra, i) is not None for i in range(3))
    questions = {
        ("1990003", 6): (15, 16, "load", 2),
        ("1990006", 11): (16, 12, "hand", -1),
    }
    query = questions.get((key, detector.home))
    if query is None:
        return count, None
    sender, spectator, field, value = query
    col = int(field == "hand")
    if actual[detector.first.index(spectator)][col] != value:
        raise ValueError("required outside bit absent")
    record = one_bit(detector, *query)
    i = detector.first.index(sender)
    if record["prediction"] != actual[i][1]:
        raise ValueError("wrong sign")
    return count, dict(**record, observed=actual[i][1], first_word=int(words[i]))


def case(key, info, tape, hand):
    n = info["passes"]
    if "seed" in info or len(info["faces"]) != 20:
        raise ValueError("expected a sealed level-zero delivery")
    if n < 2:
        return dict(writes=n, eligible=False), []
    codes = sphere._codes(info).reshape(20, n, 3)
    slots = memory.chart(info)[2]
    pending = []
    for b in range(20):
        load = int(codes[b, 0, -1]) // 3 % 3
        if load == 1:
            continue
        edge = dict(zip(info["neighbors"][b], slots[b], strict=True))
        detector = view(b, load, tape["lab"][:2, b], tape["close"][0], edge)
        pending.append((detector, *freeze(detector)))
    # No sender report is used to select a receiver or freeze its strict call.
    checks = []
    witnesses = []
    zero = None
    extra_calls = 0
    bit = None
    for detector, rows, predictions in pending:
        if hand[0, detector.home] != 0:
            raise ValueError("unexpected hand at detector")
        actual = tuple(
            (int(codes[j, 0, -1]) // 3 % 3, int(hand[0, j])) for j in detector.first
        )
        result, examples = assess(key, detector, rows, predictions, actual)
        more, example = followup(key, detector, rows, codes[detector.home, 0], actual)
        extra_calls += more
        if example is not None:
            bit = example
        checks.append(result)
        witnesses.extend(examples)
        if detector.home == 0:
            zero = summary([result])
    return dict(
        writes=n,
        eligible=True,
        all=summary(checks),
        home_0=zero,
        posthoc=dict(with_visible_changes=extra_calls, one_bit=bit),
    ), witnesses


def report():
    from .packet import load

    data = {}
    examples = []
    for key, info, tape, hand in load():
        data[key], witnesses = case(key, info, tape, hand)
        examples.extend(witnesses)
    if sorted(data) != KEYS:
        raise ValueError("wrong panel")
    witness = min(
        examples,
        key=lambda w: (
            STAGES.index(w["stage"]),
            w["key"],
            w["detector"]["home"],
            w["sender"],
        ),
        default=None,
    )
    return dict(cases=data, first=witness)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
