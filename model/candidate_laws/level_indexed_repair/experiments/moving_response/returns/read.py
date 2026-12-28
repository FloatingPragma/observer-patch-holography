"""Read signed changes and the unique surplus from the local books of each flight."""

import argparse
from collections import Counter, deque
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
PROBE = EXP / "local_service/screening/neutral_field/probe"
METER = runpy.run_path(str(PROBE / "fixed_sites/blind_meter/signed_parity.py"))
CONTACTS = runpy.run_path(str(PROBE / "verify.py"))["contacts"]
ARCHIVE = EXP / "downstream"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def calibration(doors):
    binary = METER["parity_basis"](doors)["siteSignatures"]
    masks = [
        m
        for m in range(1024)
        if all((m & binary[u]).bit_count() % 2 for u in (22, 28, 26, 30))
    ]
    assert len(masks) == 64
    _, trits, _ = METER["inventory"](doors)
    assert len(trits) == len(binary) + 1 and trits[-1] == 0
    weight = [
        (3 * ((20 & b).bit_count() % 2) + 4 * t) % 6
        for b, t in zip(binary, trits[:-1], strict=True)
    ] + [0]
    assert weight[26] == 5 and weight[37] == 0 and len(weight) == len(doors) + 1
    edge = {}
    offsets = []
    for u, row in enumerate(doors):
        a, b, c = (weight[v] for v in row)
        offsets.append([0, (weight[u] - a) % 6, (2 * weight[u] - a - b) % 6])
        assert (3 * weight[u] - a - b - c) % 6 == 0
        for v in row:
            if v < len(doors):
                edge[u, v] = sum(
                    ((binary[u] ^ binary[v]) & m).bit_count() % 2 for m in masks
                )
    assert edge[26, 37] == 64
    return weight, offsets, edge


def flight(words, donor, doors, intake, initial):
    """Match every issue and receipt in causal order using their slots and payloads."""
    tapes = [deque(bytes.fromhex(s)) for s in words]
    hand = initial.copy()
    current = donor
    steps = []
    while current < len(doors):
        issue = tapes[current].popleft()
        side = issue % 8
        assert side == hand[current]
        payee = doors[current][side]
        if payee < len(doors):
            receipt = tapes[payee].popleft()
            assert receipt % 8 == 3 + intake[payee].index(current)
            assert issue // 8 == receipt // 8
        hand[current] = (side + 1) % 3
        steps.append((current, payee, side))
        current = payee
    assert not any(tapes)
    return steps, hand


def measurements(paths, doors, initial):
    weight, offsets, predictions = calibration(doors)
    selected = Counter()
    available = Counter()
    forced = Counter()
    first = {}
    sites = set()
    for donor, (steps, final) in sorted(paths.items()):
        end = (
            sum(
                row[b] - row[a]
                for row, a, b in zip(offsets, initial, final, strict=True)
            )
            % 6
        )
        assert end == weight[donor]
        for i, ((u, v, at_u), (other, w, at_v)) in enumerate(zip(steps, steps[1:]), 1):
            assert other == v
            if w != u or donor in (u, v):
                continue
            # Occupation returns to the same two values. These changes come
            # solely from the two actual side advances between the two cuts.
            left = (offsets[u][(at_u + 1) % 3] - offsets[u][at_u]) % 6
            right = (offsets[v][(at_v + 1) % 3] - offsets[v][at_v]) % 6
            assert (left, right) == (
                (weight[u] - weight[v]) % 6,
                (weight[v] - weight[u]) % 6,
            )
            selected[right] += 1
            available[predictions[u, v]] += 1
            if predictions[u, v] == 64:
                forced[tuple(sorted((u, v)))] += 1
            if {u, v} == {26, 37}:
                sites.add(donor)
                if "bond" not in first:
                    first["bond"] = dict(
                        donor=donor,
                        outwardPayment=i,
                        stations=[u, v, u],
                        outwardSide=at_u,
                        returnSide=at_v,
                        offsetChanges=[left, right],
                    )
            if right == 0 and "zeroControl" not in first:
                first["zeroControl"] = dict(
                    donor=donor, outwardPayment=i, stations=[u, v, u]
                )
    return dict(
        donors=len(paths),
        paidTransfers=sum(len(p) for p, _ in paths.values()),
        eligibleReturns=sum(selected.values()),
        rightOffsetChanges=dict(sorted(selected.items())),
        calibrationsWithOddTransfer=dict(sorted(available.items())),
        forcedByBond={f"{u}-{v}": n for (u, v), n in sorted(forced.items())},
        donorsWith26_37=sorted(sites),
        witnesses=first,
    )


def archived():
    opening = load(ARCHIVE / "opening.json.gz")
    archive = load(ARCHIVE / "flights.json.gz")
    assert archive["opening"] == opening["fingerprint"] and archive["seed"] == 1597
    cold = opening["coldBooks"]
    n = len(cold)
    doors = [[v if v < n else n for v in cold[str(u)]["neighbours"]] for u in range(n)]
    initial = [cold[str(u)]["state"]["hand"] for u in range(n)]
    ordinary = runpy.run_path(str(ARCHIVE / "check.py"))["ordinary"]
    paths = {}
    for key, records in archive["rays"].items():
        donor = int(key)
        ordinary(cold, donor, records)
        hands = initial.copy()
        steps = []
        for e in records:
            u = e["sender"]
            v = doors[u][e["door"]]
            assert hands[u] == e["door"]
            hands[u] = (e["door"] + 1) % 3
            steps.append((u, v, e["door"]))
        paths[donor] = (steps, hands)
    output = measurements(paths, doors, initial)
    witness = output["witnesses"]["bond"]
    start = witness["outwardPayment"] - 1
    es = archive["rays"][str(witness["donor"])][start : start + 2]
    witness["tickets"] = [
        dict(
            issuer=e["sender"],
            payee=e["peer"],
            side=e["door"],
            ordinal=e["sent"],
            issue=[e["issue"]["entry"], e["issue"]["credit"]],
            receipt=[e["receipt"]["entry"], e["receipt"]["credit"]],
        )
        for e in es
    ]
    assert es[0]["issue"]["stock"] == es[1]["issue"]["stock"] == 1
    assert es[0]["receipt"]["stock"] == es[1]["receipt"]["stock"] == 2
    return output


def read():
    held = {}
    for key, bank in load(HERE / "books.json.gz").items():
        doors, intake = bank["doors"], bank["intake"]
        initial = bank["openingHands"].copy()
        settled = CONTACTS(bank["cold"], doors, intake, initial)
        assert all(4 + sum(c[3:]) - sum(c[:3]) == 1 for c in settled)
        paths = {
            u: flight(raw, u, doors, intake, initial)
            for u, raw in enumerate(bank["flights"])
        }
        assert len(paths) == len(doors) == 38
        held[key] = measurements(paths, doors, initial)
    assert set(held) == {
        f"{s}/{p}" for s in range(6260, 6264) for p in ("standard", "reversed")
    }
    return dict(archive=archived(), held=held)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = read()
    data = json.dumps(result, indent=2) + "\n"
    if args.record:
        (HERE / "readings.json").write_text(data)
    assert (HERE / "readings.json").read_text() == data
    print(
        "Verified 37 archived flights and 304 held releases, with bilateral tickets and closing calibrations."
    )
