"""Fit two stationary flat light-signal reconstructions to one grant and its prompt fork."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
BRIDGE = (
    LAW / "openwave/annihilation/radiation_work/late_report/source_work/clock_bridge"
)
PROMPT = run_path(str(BRIDGE / "prompt.py"))
SCALE = 110_000
CALLER, TARGET, LANDMARK = 26, 13, 47
QUESTION = (26, 2, 657)
ANSWER = (13, 0, 660)


def contact_stream():
    """Check the source archives, including the precise compact words of the four prompt payments."""
    assert PROMPT["check"]()["question/2"] == 1
    source = PROMPT["BRIDGE"]
    sites, flights, _, _, _ = source["source"]()
    assert set(sites[TARGET]["near"]) == {4, 24, CALLER}
    reader = source["READER"]["Reader"](sites)
    stream = []
    for grant, flight in enumerate(flights[:36], 1):
        path, legs = reader.read(flight, LANDMARK)
        words = {int(h): bytes.fromhex(tape) for h, tape in flight.items()}
        offsets = Counter()
        if grant == 36:
            grant_start = len(stream)
        for i, (ticket, issue, receipt) in enumerate(legs):
            u, v = path[i : i + 2]
            assert issue[0] == u == ticket[0]
            sent = words[u][offsets[u]]
            offsets[u] += 1
            received = None
            if receipt:
                assert receipt[0] == v
                received = words[v][offsets[v]]
                offsets[v] += 1
            stream.append((ticket, v, sent, received))
        assert all(offsets[h] == len(tape) for h, tape in words.items())
    q = next(i for i, (ticket, *_) in enumerate(stream) if ticket == QUESTION)
    a = next(i for i, (ticket, *_) in enumerate(stream) if ticket == ANSWER)
    ranks = [q] + [i for i in range(q + 1, a + 1) if stream[i][0][0] == TARGET]
    assert [i - grant_start for i in ranks] == [2107, 2108, 2128, 2176]
    paid = defaultdict(bytearray)
    for i in ranks:
        (u, _, _), v, sent, received = stream[i]
        paid[u].append(sent)
        paid[v].append(received)
    with gzip.open(PROMPT["ARTIFACT"], "rt") as f:
        archive = json.load(f)
    collected = {str(h): s.hex() for h, s in paid.items()}
    assert collected == archive["arms"]["question/2"]["run"]
    assert collected[str(CALLER)] == archive["ordinary"][str(CALLER)]

    # The bounded experiment takes the settled source as its initial condition.
    # Check both supplied initial local prefixes and every subsequent exposed word.
    for h in (CALLER, TARGET):
        prefix = bytes.fromhex(archive["prefix"][str(h)])
        start = sites[h]["credit"] + sites[h]["debit"]
        assert sites[h]["credit"] == sum(w & 7 >= 3 for w in prefix[:start])
        before = bytearray()
        for (u, _, _), v, sent, received in stream[:q]:
            if u == h:
                before.append(sent)
            if v == h:
                before.append(received)
        assert before == prefix[start:]
    return stream, list(range(q)) + ranks, q, a, grant_start


def position(h, shift):
    # 4, 24 and 26 lie on the intersection of the radius-two sphere
    # about the first position of 13 and the radius-three sphere about the second.
    if h == CALLER:
        return 0, 0, 0
    if h == TARGET:
        return (2 * SCALE, 0, 0) if shift == 0 else (0, 3 * SCALE, 0)
    if h == LANDMARK:
        return 4 * SCALE, 0, 0
    if h in (4, 24):
        z = 18 if h == 4 else -18
        return 18 * SCALE // 11, 12 * SCALE // 11, z * SCALE // 11
    return 8 * SCALE + h, 0, 0


def squared_distance(u, v, shift):
    return sum((a - b) ** 2 for a, b in zip(position(u, shift), position(v, shift)))


def linear_date(arrival, squared):
    """Exact canonical form of arrival minus the positive square root."""
    duration = isqrt(squared)
    return (arrival - duration, 0) if duration**2 == squared else (arrival, squared)


def fit(stream, ranks, q, a, shift):
    """One chart choice; integer ranks are never identified with a physical clock."""
    last_arrival = None
    clocks = defaultdict(list)
    question = None
    for i in ranks:
        (u, _, _), v, _, received = stream[i]
        arrival = (32 * i + shift * (v == TARGET)) * SCALE
        length_squared = squared_distance(u, v, shift)
        assert length_squared > 0
        # With c=1 the exact null emission is arrival minus the distance.
        # All emissions strictly follow the preceding arrival in this ordering.
        if last_arrival is not None:
            assert (
                arrival > last_arrival
                and (arrival - last_arrival) ** 2 > length_squared
            )
        last_arrival = arrival
        clocks[u].append(("issue", linear_date(arrival, length_squared)))
        if received is not None:
            clocks[v].append(("receive", (arrival, 0)))
        if i == q:
            launch, radical = linear_date(arrival, length_squared)
            assert radical == 0
            question = launch, arrival
        if i == a:
            reply, radical = linear_date(arrival, length_squared)
            assert radical == 0
            trip = Fraction(arrival - question[0], SCALE)
            dwell = Fraction(reply - question[1], SCALE)
            caller_at_reply = tuple(clocks[CALLER])
    return clocks, caller_at_reply, trip, dwell


def verify():
    stream, prompt, q, a, start = contact_stream()
    common_caller = None
    for label, ranks in (("ordinary", range(len(stream))), ("prompt", prompt)):
        clocks_a, at_reply, trip, dwell_a = fit(stream, ranks, q, a, 0)
        clocks_b, at_reply_b, trip_b, dwell_b = fit(stream, ranks, q, a, 1)
        assert at_reply == at_reply_b
        if common_caller is None:
            common_caller = at_reply
        assert at_reply == common_caller
        assert clocks_a.keys() == clocks_b.keys()
        for h, stamps in clocks_a.items():
            if h != TARGET:
                assert stamps == clocks_b[h]
                continue
            # At 13, all receipt dates shift forwards by one, all issue
            # dates backwards by one. Each same-kind interval is preserved.
            for (kind, (time, radical)), other in zip(stamps, clocks_b[h], strict=True):
                assert radical == 0
                adjustment = SCALE if kind == "receive" else -SCALE
                assert other == (kind, (time + adjustment, 0))
        assert trip == trip_b == 2210 and (dwell_a, dwell_b) == (2206, 2204)
        assert ((trip - dwell_a) / 2, (trip - dwell_b) / 2) == (2, 3)
        print(
            f"{label}: {len(ranks)} payments, D={trip}, receiver intervals {dwell_a}, {dwell_b}"
        )
    assert len(stream) - start == 2810 and len(prompt) - start == 2111
    print(
        "Every working observer other than 13 has the same issue and arrival dates in the two fits."
    )
    assert [squared_distance(LANDMARK, TARGET, j) for j in (0, 1)] == [
        4 * SCALE**2,
        25 * SCALE**2,
    ]
    print("26–13 / 26–47 distance ratios: 1/2, 3/4; 47–13 ranges: 2, 5.")


def three_shell_control():
    """Exact example distinguishing two attractive profiles with the same outer readings."""
    radii = [Fraction(i) for i in (2, 5, 8)]
    delay, time_per_length = Fraction(5), Fraction(1)
    predicted_k = Fraction(16)
    round_trips = [delay + time_per_length * r for r in radii]
    inward = [predicted_k / r**2 for r in radii]
    assert round_trips == [7, 10, 13]
    assert inward == [4, Fraction(16, 25), Fraction(1, 4)]
    # These inverse square roots are measured endpoint inputs to the prediction.
    first, last = Fraction(1, 2), Fraction(2)
    assert first**2 * inward[0] == last**2 * inward[2] == 1
    span = round_trips[2] - round_trips[0]
    w = (round_trips[1] - round_trips[0]) / span
    middle = 1 / ((1 - w) * first + w * last) ** 2
    assert w == Fraction(1, 2) and middle == inward[1]
    # An exponential profile with equal multiplicative change at each
    # equal radial step has the same endpoints and predicts one at the middle.
    alternative_middle = Fraction(1)
    assert alternative_middle**2 == inward[0] * inward[2]
    assert alternative_middle != middle
    slope = (last - first) / span
    assert slope > 0 and slope**2 * time_per_length**2 * predicted_k == 1
    # An offset in the true areal radii can pass both comparisons if H
    # is unknown and the force is instead k/(r+offset)^2.
    shifted_radii = [r - 1 for r in radii]
    shifted_delay = delay + time_per_length
    assert [shifted_delay + time_per_length * r for r in shifted_radii] == round_trips
    assert [predicted_k / (r + 1) ** 2 for r in shifted_radii] == inward
    assert [predicted_k / r**2 for r in shifted_radii] != inward
    print(
        f"Three-shell unit control: inverse square {middle}, exponential {alternative_middle}."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
    three_shell_control()
