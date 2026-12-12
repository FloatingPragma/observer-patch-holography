"""Invert signed differences measured at occupied receivers, in raw ticks."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[2] / "runs/manifest.json"
BANKS = HERE.parents[1] / "row_12/vacant_receiver/gates.json"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def pulse(copies):
    before, after, back, facing, changed, restored = copies
    require(-128 not in copies and (before, after, back) == (-facing, -changed, -restored),
            "disputed copies")
    require(before == back, "failed inverse")
    return after - before


def solve(changes):
    distinct = sorted(set(changes))
    require(len(distinct) <= 2, "more than two weak responses")
    if len(distinct) < 2:
        return None
    a, b = distinct
    # Since D = U + L, U-D = -L and L-D = -U, even for an unknown common gain.
    return -a-b, {-a, -b}


def birth_readings(data):
    first = {}
    for empty, s, double, t, p, q in data["births"]:
        require(empty not in first and empty != double and 0 <= min(s, t) <= max(s, t) < 3,
                "duplicate or invalid birth")
        require(p == -q and p != -128, "birth copies")
        first[empty] = (double, p)
    return first


def analyze(data, reference=None):
    deliveries = []
    prepared = []
    for receiver, s, sender, t, origin, *copies in data["doubles"]:
        require(receiver != sender and 0 <= min(s, t) <= max(s, t) < 3, "invalid booking")
        delta = pulse(copies)
        if origin is None:
            prepared.append(delta)
        else:
            deliveries.append((receiver, sender, origin, delta))
    inferred = solve(d[-1] for d in deliveries)
    require(inferred is not None or reference is not None, "insufficient formed transfers")
    d, weak = inferred or reference
    require(d != 0 and 0 in weak, "not one whole and one neutral")
    colour = Fraction(-d, 3)  # conditional prediction given zero trace
    allowed = {q - d for q in weak | {colour}}
    require(set(prepared) <= allowed, "prepared double prediction missed")
    if inferred is not None:
        require(colour - d in prepared, "no distinct colour reading")
    first = birth_readings(data)
    require({p for _, p in first.values()} <= weak, "strict pulse outside predicted support")
    events = []
    for receiver, sender, origin, delta in deliveries:
        double, actual = first[origin]
        require(sender in (origin, double) and receiver not in (origin, double), "wrong source")
        incoming = delta + d
        partner = -delta
        predicted = incoming if sender == origin else partner
        require(predicted == actual, "same-event prediction missed")
        events.append((receiver, sender, incoming, partner, actual))
    print("formed receiver, sender, incoming, partner, former vacancy", events)
    print("strict", Counter(p for _, p in first.values()), "prepared", Counter(prepared))
    return d, weak, colour


def compare(other, predicted, occupied=False):
    changes = Counter(pulse(gate[4:]) for gate in other)
    expected = {x-y for x, y in product(predicted, predicted)} if occupied else predicted
    require(set(changes) == expected, "held support changed")
    return changes


def verify():
    require(sha256(RELEASE.read_bytes()).hexdigest() ==
            "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a", "release")
    raw = (HERE / "records.json").read_bytes()
    records = json.loads(raw)
    big = records["level202-r7904"]
    require(sha256(raw).hexdigest() == "779b00e626b0b68c8898317fa3f6f4c1a0b727a80157abc95d0a9ef4932bc9e2", "records changed")
    d, weak, colour = analyze(big)
    print("parent", d, "weak", sorted(weak), "colour prediction", colour)
    print("Level 1 using the same response")
    analyze(records["level1"], (d, weak))
    other = json.loads(BANKS.read_bytes())
    require(other["manifest_sha256"] == big["manifest_sha256"], "wrong held cut")
    charges = weak | {colour}
    print("vacancy", compare(other["banks"]["vacant_receiver"], charges))
    print("occupied", compare(other["banks"]["held_singles"], charges, True))


if __name__ == "__main__":
    verify()
