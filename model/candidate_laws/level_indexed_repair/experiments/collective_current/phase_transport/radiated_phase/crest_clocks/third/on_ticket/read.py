"""Forecast both ends of every report from previously published unmarked books."""

from functools import cache
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
THIRD = HERE.parent
SOURCE = THIRD.parents[1]
F, R, CLOCK, PILOT = 62737, 62742, 63112, 62741


@cache
def load(file):
    with gzip.open(file) as stream:
        return json.load(stream)


def original(family, gap, delay, radius, reverse, arm):
    if family == "two":
        return load(SOURCE / ("train.json.gz" if gap == 2 else "long_train.json.gz"))[
            f"202/{radius}/{reverse}/{delay}"
        ][arm]
    if radius == 44:
        return load(THIRD / "books.json.gz")[f"{gap}/{reverse}/{delay}/{arm}"]
    return load(THIRD / "wider.json.gz")[f"{radius}/{reverse}/{arm}"]


def decode(chart, u, raw):
    outgoing, incoming = chart[str(u)]
    result = []
    for w in raw:
        op, tag = w % 8, w // 8
        assert op < 6
        direction = -incoming[op - 3] if op >= 3 else outgoing[op]
        result.append((direction, tag))
    return result


def trigger(word, date, value):
    count, intake = 0, []
    for i, direction in enumerate(word):
        if direction < 0:
            count += int(direction == -CLOCK)
            intake.append(-direction)
            if count == date and value == 1 and len(set(intake)) == 3:
                return i
        else:
            if count == date and value == -1 and intake == [CLOCK]:
                return i
            intake.clear()
    return None


def first(word, condition, start=0):
    return next(i for i in range(start, len(word)) if condition(word[i]))


def reflector_receipt(terminal, dispatch, reflector):
    assert terminal[dispatch] == R
    ordinal = terminal[: dispatch + 1].count(R)
    return [n for n, d in enumerate(reflector) if d == -F][ordinal - 1]


def forecast(f, r, date, value, policy, muted):
    t = trigger(f, date, value)
    if t is None or muted:
        return [], None
    # A trough is confirmed by an issue. That whole issuing visit has already
    # taken place before the operator can write the request. No hidden timestamp.
    start = t + 1 if value == 1 else first(f, lambda d: d < 0, t + 1)
    dispatch = first(f, lambda d: d == R, start)
    inbound = reflector_receipt(f, dispatch, r)
    gate = inbound
    if policy != "prompt":
        pilot = 62739 if policy == "other" else PILOT
        if policy == "cycle":
            start = first(r, lambda d: d > 0, inbound + 1) + 1
        else:
            start = inbound + 1
        gate = first(r, lambda d: d == -pilot, start)
        if policy in ("period", "muted"):
            gate = first(r, lambda d: d == -pilot, gate + 1)
    give = first(r, lambda d: d == F, gate + 1)
    ordinal = r[: give + 1].count(F)
    back = [i for i, d in enumerate(f) if d == -R][ordinal - 1]
    return [t + 1, gate + 1], (
        dispatch,
        inbound,
        give,
        back,
        f[: back + 1].count(-CLOCK),
        ordinal,
    )


def verify():
    accounts = load(HERE / "books.json.gz")
    assert len(accounts) == 120
    examples = {}
    for key, row in accounts.items():
        fam, gap, delay, rad, rev, pair, arm, policy = key.split("/")
        gap, delay, rad, rev = map(int, (gap, delay, rad, rev))
        chart, actual = row["chart"], row["books"]
        old = original(fam, gap, delay, rad, rev, arm)
        assert row["early"] == old["early"]
        # Check every original byte up to the stop at each detector and its three
        # payers. The four experimental ink bits had been zero on these openings.
        for u in (64157, 62751, F):
            for v in [u, *chart[str(u)][1]]:
                new = bytes.fromhex(actual[str(v)])
                assert bytes.fromhex(old["books"][str(v)]).startswith(
                    bytes(b % 8 for b in new)
                )
        events = {
            int(u): decode(chart, u, bytes.fromhex(raw)) for u, raw in actual.items()
        }
        for u in (F, R):
            for v in chart[str(u)][1]:
                for sign in (1, -1):
                    assert [ink for d, ink in events[u] if d == sign * v] == [
                        ink for d, ink in events[v] if d == -sign * u
                    ]
        f, r = (
            [d for d, _ in decode(chart, u, bytes.fromhex(old["books"][str(u)]))]
            for u in (F, R)
        )
        appointments = (
            (5 + delay, 7 + delay, 7 + gap + delay)
            if fam == "three"
            else (5 + delay, 5 + gap + delay)
        )
        dates = (
            (appointments[0], appointments[0] + 1)
            if pair == "trough"
            else (appointments[1:] if pair == "last" else appointments[:2])
        )
        values = (1, -1) if pair == "trough" else (1, 1)
        assert tuple(row["appointments"]) == dates and tuple(row["values"]) == values
        replies = []
        writers = []
        for i, (date, v) in enumerate(zip(dates, values, strict=True)):
            req, ack = (1 << i), (4 << i)
            gates, prediction = forecast(
                f, r, date, v, policy, policy == "muted" and i == 1
            )
            directed = ((F, R, req), (R, -F, req), (R, F, ack), (F, -R, ack))
            measured = [
                next(
                    (
                        n
                        for n, (d, ink) in enumerate(events[u])
                        if d == target and ink & mask
                    ),
                    None,
                )
                for u, target, mask in directed
            ]
            if prediction is None:
                assert measured == [None] * 4
                replies.append(None)
            else:
                assert measured == list(prediction[:4])
                writers += [(F, req, gates[0]), (R, ack, gates[1])]
                replies.append(prediction[4:])
        assert sorted(writers) == sorted(map(tuple, row["authored"]))
        fingerprint = (fam, gap, delay, rad, pair, arm, policy)
        assert examples.setdefault(fingerprint, replies) == replies
    for reverse in (0, 1):
        live = accounts[f"three/4/0/44/{reverse}/last/three/prompt"]
        blank = accounts[f"three/4/0/44/{reverse}/last/blank/prompt"]
        pilot_books = [
            bytes(w % 8 for w in bytes.fromhex(z["books"][str(PILOT)]))
            for z in (live, blank)
        ]
        assert len(pilot_books[0]) == 132 and pilot_books[0] == pilot_books[1]
    for key, prompt in examples.items():
        if key[-1] == "prompt":
            assert all(
                examples[(*key[:-1], rule)] == prompt
                for rule in ("pilot", "cycle", "other")
            )
    assert sum(v is not None for res in examples.values() for v in res) * 2 == 178
    for label in (
        ("two", 4, 0, 44, "first", "both"),
        ("three", 4, 0, 44, "last", "three"),
        ("three", 4, 1, 44, "last", "three"),
        ("three", 4, 1, 52, "last", "three"),
    ):
        print(
            *label,
            "prompt / one pilot receipt / full pilot period:",
            *(examples[(*label, p)] for p in ("prompt", "pilot", "period")),
        )
    print(
        "120 native histories. Earlier unmarked books predict all direct requests, gates and returns."
    )
    return examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
