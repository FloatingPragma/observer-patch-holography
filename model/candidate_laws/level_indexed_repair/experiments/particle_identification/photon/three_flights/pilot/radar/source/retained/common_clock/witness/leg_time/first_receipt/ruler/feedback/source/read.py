"""Compare the retained bids, return door and matched two-way timing controls."""

from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parents[1] / "clock_read.py"))
source = 189
dummy = 183
caller = 1950
pilot = 1945
F, R = CLOCK["F"], CLOCK["R"]
signed = CLOCK["G"]["signed"]


def load(name):
    return json.loads(gzip.decompress(name.read_bytes()))


def bid(pages):
    answers = []
    for n, words in enumerate(pages):
        log, parents = signed(words, False)
        issues = [
            (u, j, v)
            for u, w in log.items()
            for j, (s, v, _) in enumerate(w)
            if s == "out"
        ]
        assert len(issues) <= 1 and len(parents) == len(issues)
        if issues:
            u, j, v = issues[0]
            assert u == source and (u, j) in parents.values()
            answers.append(n)
    assert answers in ([1, 2], [2])
    return min(answers)


def check_case(trial, crossed, condition, header, period, signed_books):
    pages = trial["pages"]
    log, parents = signed_books
    local = log[caller]
    audit = trial["check"]["at370"]

    # The cut's full receiver and issuer books share exactly the 370th payment.
    def marks(u, raw, identity, side):
        neighbours = CLOCK["G"]["R"]["P"]
        slot = (
            neighbours["inputs"](u, False) if side == "in" else neighbours["peers"](u)
        ).index(identity)
        return bytes.fromhex(raw).count(slot + (3 if side == "in" else 0))

    assert (
        marks(caller, audit[str(caller)], pilot, "in")
        == marks(pilot, audit[str(pilot)], caller, "out")
        == 370
    )
    clock_events = [i for i, (s, v, _) in enumerate(local) if s == "in" and v == pilot]
    tx = [j for j, (s, v, _) in enumerate(log[pilot]) if s == "out" and v == caller]
    assert all(
        parents[caller, i] == (pilot, j) for i, j in zip(clock_events, tx, strict=True)
    )
    emitted = next(i for i, e in enumerate(local) if e[:2] == ("out", 1947))
    received = [j for j, e in enumerate(local) if e[:2] == ("in", 1949)]
    assert len(received) <= 1
    assert pages[str(caller)].startswith(audit[str(caller)]) and pages[
        str(pilot)
    ].startswith(audit[str(pilot)])
    turn = log[164]
    assert (
        len([1 for s, v, _ in turn if s == "out" and v == (189 if crossed else 1603)])
        == 1
    )
    assert bid(trial["bids"]["opening"]) == (1 if condition == "occupied" else 2)
    if crossed:
        assert bid(trial["bids"]["mark"]) == 1
        seen = log[source]
        assert seen[0][:2] == ("in", 164)
        assert len(seen) == (2 if condition == "occupied" else 1)
        if len(seen) > 1:
            assert seen[1][0] == "out"
        assert bool(received) == (condition == "occupied")
        if condition == "occupied":
            assert seen[1][:2] == ("out", 178)
    else:
        assert bid(trial["bids"]["mark"]) == (1 if condition == "occupied" else 2)
        assert not log.get(source) and not log.get(dummy)
        assert received
        ack = next(j for j, e in enumerate(local) if e[:2] == ("out", pilot))
        assert clock_events[369] < ack < clock_events[370]
        assert (emitted + 1, received[0] + 1, ack + 1) == (1, 25, 374)
        assert any(q == (caller, ack) for q in parents.values())
        assert all(pages[u].startswith(prefix) for u, prefix in header.items())
        # Locate the 190th marked service of the train by its bilateral issue.
        train = log[F]
        turns = [j for j, e in enumerate(train) if e[:2] == ("out", R)]
        start = turns[189] + 1
        repeated = period[str(F)] * 370
        assert pages[str(F)][2 * start :].startswith(repeated)
    if received:
        shot = sum(emitted < i < received[0] for i in clock_events)
        assert shot == (24 if crossed else 23)
        print("return", condition, "crossed" if crossed else "ordinary", shot)
    return received


def main():
    tests = load(HERE / "source.json.gz")
    header = load(HERE.parent / "early.json.gz")["answer"]
    period = load(HERE.parent / "period.json.gz")
    assert tests.keys() == {
        f"{c}/{name}" for c in (0, 1) for name in ("vacant", "occupied", "sham")
    }
    for crossed in (0, 1):
        control = tests[f"{crossed}/vacant"]["pages"]
        assert tests[f"{crossed}/sham"]["pages"] == control
        assert (tests[f"{crossed}/occupied"]["pages"] == control) == (not crossed)
        for conditions in (
            [("vacant", "sham"), ("occupied",)]
            if crossed
            else [("vacant", "occupied", "sham")]
        ):
            records = signed(tests[f"{crossed}/{conditions[0]}"]["pages"], False)
            for condition in conditions:
                check_case(
                    tests[f"{crossed}/{condition}"],
                    crossed,
                    condition,
                    header,
                    period,
                    records,
                )
            del records
    assert len(tests["0/occupied"]["pages"]) == 802
    print("Primary signed books", len(tests["0/occupied"]["pages"]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
