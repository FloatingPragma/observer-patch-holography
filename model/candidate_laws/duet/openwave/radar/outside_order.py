"""Home 8 reads one joint disposition within its own first five questions."""

import gzip
from hashlib import sha256
import json

from flint import arb, ctx

from ... import candidate as law
from ..calorimeter import flight
from . import conjugate_check, matched_order, order_clock, timed_pair

HOME = 8
PAIR = (3, 8)
DEADLINE = 5


def local(rows):
    """Erase all but the local contact class, own ready bit and shared deferral."""
    for k, i, choice, mask, result, *_ in rows:
        homes = timed_pair.GRAPH.actors(law.Opportunity(flight.KINDS[k], i, choice))
        if HOME in homes:
            yield homes == PAIR, bool(mask & (1 << homes.index(HOME))), flight.OUT[
                result
            ] == "waiting"


def score(stream, horizon):
    for j in range(1, horizon + 1):
        pair, ready, deferred = next(stream)
        if pair:
            return int(ready and deferred)
    return 0


def archive():
    body = gzip.decompress(order_clock.ARCHIVE.read_bytes())
    assert sha256(body).hexdigest() == order_clock.DIGEST
    samples = json.loads(body)
    n = order_clock.COPIES
    assert len(samples) == 2 * n
    for rows in samples:
        # Audit only. Neither an index of cancellation nor a sender's
        # announcement enters the receiver's record.
        stop = next(i for i, row in enumerate(rows) if flight.OUT[row[4]] == "strict")
        assert not list(local(rows[: stop + 1]))
        assert len(list(local(rows))) >= DEADLINE
    return [
        [sum(score(local(rows), h) for rows in group) for group in (samples[:n], samples[n:])]
        for h in (1, DEADLINE)
    ]


def check_slots():
    graph = timed_pair.GRAPH
    assert law.BETA == 1 / 16 and law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert HOME not in graph.face_homes[0]
    counts = [0] * 7
    for op, w in timed_pair.SLOTS.items():
        a = graph.actors(op)
        touches = HOME in a
        reserve = op.kind == "reserve"
        face = op.kind == "face" and op.index == 0
        for i, hit in enumerate(
            (
                touches,
                a == PAIR,
                face and a[op.choice] == 3,
                reserve and not touches and a[1 - op.choice] == 3,
                reserve and not touches and a[op.choice] == 3,
                reserve and a != PAIR and a[1 - op.choice] == HOME,
                op.kind == "load" and a == (2, 3),
            )
        ):
            counts[i] += w * hit
    assert counts == [165, 30, 5, 4, 4, 4, 26]
    neighbours = {
        tuple(e): int(port)
        for e, port in zip(graph.mesh.pair, graph.mesh.port, strict=True)
        if 3 in e
    }
    assert neighbours == {(2, 3): 5, (3, 4): 1, PAIR: 0}


def source():
    # Positive opening and undo setting as in order_clock.generate.
    pulse = conjugate_check.pulses()
    for key in ("long", "half"):
        gate = pulse[0, -1] * pulse[1, -1]
        for c in reversed(matched_order.MATCH[key]):
            gate = gate * pulse[int(c == "B"), 1]
        weight = (1 - abs(gate[1, 1]) ** 2) / 2
        if key == "long":
            assert abs(weight) < arb("1e-35")
        else:
            assert arb(".306") < weight < arb(".307")
    return float(weight)


def errors(n, threshold, low, high):
    def below(p):
        term = (1 - p) ** n
        total = term
        for k in range(1, threshold):
            term = term * (n - k + 1) * p / (k * (1 - p))
            total += term
        return total

    tails = [1 - below(arb(low)), below(arb(high))]
    assert all(0 < e < arb(".01") for e in tails)
    return [float(e) for e in tails]


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_slots()
    hits = archive()
    with ctx.workprec(160):
        mass = source()
        p = (((3 + arb(5).sqrt()) / 2 - 3) / 16).exp()
        r = (-arb(1) / 32).exp()
        d, t, g = p * r, (-arb(5) / 32).exp(), (-arb(7) / 32).exp()
        long, half = arb(0), arb(0)
        tests = {
            1: (6400, 84, ".00996", ".01676"),
            DEADLINE: (3000, 137, ".03711", ".05514"),
        }
        result = {}
        for j in range(1, DEADLINE + 1):
            at = (arb(135) / 165) ** (j - 1) * 30 / 165
            unmixed = (arb(165) / 191) ** j
            peer = d - arb(".306") * ((d - t) + unmixed * (t - g))
            long += at * p * (1 - d + d * j * (5 * (1 - r**2) + 4 * (1 - r)) / 165)
            half += at * p * (
                1 - peer - d * (1 / r - 1) * 4 * j / 165 - (1 - r) * 4 * (j - 1) / 135
            )
            if j in tests:
                n, k, a, b = tests[j]
                assert long < arb(a) < arb(b) < half
                result[str(j)] = dict(
                    grouped_upper=float(a),
                    interchanged_lower=float(b),
                    copies=n,
                    threshold=k,
                    errors=errors(n, k, a, b),
                    archive_hits=hits[int(j > 1)],
                )
    return dict(home=HOME, triplet=mass, trials_per_arm=order_clock.COPIES, tests=result)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
