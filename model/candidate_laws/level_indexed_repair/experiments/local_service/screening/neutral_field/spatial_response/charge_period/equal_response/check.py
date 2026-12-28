"""Which calibrated meter distinguishes two paid source histories?"""
import argparse
from itertools import combinations
from fractions import Fraction
import json
from math import gcd, lcm
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
period = runpy.run_path(str(HERE.parent / "check.py"))
phase = runpy.run_path(str(HERE.parent / "phase.py"))
contacts = period["paid"]["contacts"]
unpack = period["unpack"]
STANDARDS = [22, 28, 26, 30]


def audit_weights(doors):
    survey = unpack(HERE.parents[3] / "books-1879.json.gz")["neighbours"]
    assert list(map(sorted, survey)) == list(map(sorted, doors))
    columns = period["green_columns"](survey)
    weights = columns[2]
    basis = period["binary"]["parity_basis"](doors)
    signatures = basis["siteSignatures"]
    selected = (1 << 2) ^ (1 << 4)

    def parity(mask, u):
        return (mask & signatures[u]).bit_count() % 2

    anchored = [mask for mask in range(2 ** len(basis["basisSupports"]))
                if all(parity(mask, u) for u in STANDARDS)]
    assert selected in anchored and len(anchored) == 64
    collisions = [[u, v] for u, v in combinations(range(len(doors)), 2)
                  if weights[u] == weights[v] and parity(selected, u) != parity(selected, v)]
    assert len(collisions) == 10 and [24, 28] in collisions
    scale = lcm(*(x.denominator for x in weights))
    integers = [int(scale * w) for w in weights]
    assert scale == 6480 and gcd(*integers) == 1
    odd_weights = [u for u, k in enumerate(integers) if k % 2]
    factoring = [m for m in range(2 ** len(basis["basisSupports"]))
                 if all(parity(m, u) == k % 2 for u, k in enumerate(integers))]
    assert factoring == [15] and not set(factoring) & set(anchored)
    assert [integers[u] % 2 for u in STANDARDS] == [1, 1, 0, 0]
    assert not any(all(parity(m, u) != parity(m, v) for m in anchored) for u, v in collisions)
    left, right = (5, 27), (16, 29)
    assert sum(integers[u] for u in left) == sum(integers[u] for u in right) == 3412
    assert all((parity(m, left[0]) ^ parity(m, left[1]) ^ parity(m, right[0]) ^ parity(m, right[1])) == 1
               for m in anchored)
    assert 506 * weights[28] == 497 * weights[26]
    witness_masks = {}
    for u, column in enumerate(columns):
        denominator = lcm(*(x.denominator for x in column))
        coeff = [int(denominator * x) for x in column]
        divisor = gcd(*coeff)
        bit = [(n // divisor) % 2 for n in coeff]
        matches = [m for m in range(2 ** len(basis["basisSupports"]))
                   if all(parity(m, v) == b for v, b in enumerate(bit))]
        assert len(matches) <= 1
        witness_masks[u] = matches[0] if matches else None
    compatible_payers = [u for u, m in witness_masks.items() if m in anchored]
    assert compatible_payers == [0, 10, 11, 32, 33]
    assert selected not in witness_masks.values()
    return weights, [parity(selected, u) for u in range(len(doors))], dict(
        equalScalarOppositeSelectedParity=collisions, primitiveMultiplier=scale,
        primitiveCoefficients=integers, factorBitOddSites=odd_weights,
        nonzeroFactorBasisMask=factoring[0], references=STANDARDS, referenceValues=[1, 1, 0, 0],
        anchoredCalibrations=len(anchored),
        equalTwoGrantAllAnchoredOpposite=dict(first=left, second=right, commonScaledResponse=3412),
        compatibleWitnessPayers=compatible_payers, primitiveBitMaskByWitness=witness_masks)


def blind(book):
    doors = book["doors"]
    _, offsets = phase["offsets"](doors)
    hands, pairs, flights = period["group_probes"](book)
    counter = book["receiptsAt7From2"]
    readings = {case: sum(col[d] for col, d in zip(offsets, ready, strict=True)) + counter[case]
                for case, ready in hands.items()}
    for (x, y), pair in pairs.items():
        pair["realResponse"] = str(readings[y] - readings[x])
    return hands, pairs, flights


def read():
    book = unpack(HERE / "windows.json.gz")
    doors, intake = book["doors"], book["intake"]
    weights, parities, calibration = audit_weights(doors)
    hands, pairs, flights = blind(book)
    key = unpack(HERE / "key.json.gz")
    opening = list(key["startingHands"])
    cold = contacts(key["cold"], doors, intake, opening)
    assert all(sum(r[:3]) > 0 and 4 + sum(r[3:]) - sum(r[:3]) == 1 for r in cold)
    period["paid"]["prove_forest"](doors, opening)
    original_probes = unpack(HERE.parent / "probes.json.gz")["trials"]
    original_key = unpack(HERE.parent / "source-key.json.gz")["trials"]
    by_dose = {tr["dose"]: k for k, tr in original_key.items()}
    trials = {}
    for case, tr in key["trials"].items():
        source = tr["site"]
        after = opening.copy()
        rows = contacts(tr["source"], doors, intake, after)
        assert after == hands[case]
        period["paid"]["prove_forest"](doors, after)
        assert all(sum(r[:3]) - sum(r[3:]) == (u == source) for u, r in enumerate(rows))
        count = sum(rows[u][s] for u, row in enumerate(doors) for s, v in enumerate(row) if v == len(doors))
        assert count == int(source is not None)
        receipt = rows[7][3 + intake[7].index(2)]
        assert receipt == book["receiptsAt7From2"][case]
        for tape in book["trials"][case]:
            period["paid"]["flight"](tape, doors, intake)
        if source in (None, 28):
            old = by_dose[int(source == 28)]
            assert book["trials"][case] == original_probes[old] and tr["source"] == original_key[old]["source"]
        trials[case] = dict(site=source, selectedParity=parities[source] if source is not None else 0,
                            response=str(weights[source]) if source is not None else "0",
                            flightLengths=flights[case], countFrom2At7=receipt,
                            endCreditAt7=sum(cold[7][3:]) + sum(rows[7][3:]), collected=count)
    assert {row["site"] for row in trials.values()} == {None, 22, 24, 28}
    for (x, y), row in pairs.items():
        a, b = trials[x], trials[y]
        assert row["relativeParity"] == a["selectedParity"] ^ b["selectedParity"]
        assert row["realResponse"] == str(Fraction(b["response"]) - Fraction(a["response"]))
    return dict(trials=trials, blindPairs=pairs, calibration=calibration)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--blind-only", action="store_true")
    cli.add_argument("--record", action="store_true")
    options = cli.parse_args()
    if options.blind_only:
        _, pairs, _ = blind(unpack(HERE / "windows.json.gz"))
        print(json.dumps(pairs, indent=2))
    else:
        result = read()
        raw = json.dumps(result, indent=2) + "\n"
        path = HERE / "readings.json"
        if options.record:
            path.write_text(raw)
        assert path.read_text() == raw
        print("Verified all six held differences, ten single-donor collisions and the unique nonzero factor bit.")
