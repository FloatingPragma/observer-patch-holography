"""Read an equal source dose modulo 108 after unreported but common further funding."""

import argparse
from fractions import Fraction
import json

from divisors import inverse_balance
from measure import HERE, artifact, paid_probe, prepare_witness, release, settle


def read_dose(near, row, left, right):
    sites = sorted(near)
    # The arm with fewer payments at a site need not be the same everywhere.
    # Euclidean remainder, relative to the second arm's NEXT door, works for
    # signed counts too: removing a whole cyclic turn changes every door by one.
    partial = dict.fromkeys(sites, 0)
    for u, final_left, final_right in zip(sites, left, right, strict=True):
        count = (final_left - final_right) % 3
        partial[u] += count
        for step in range(count):
            v = near[u][(final_right + step) % 3]
            if v in near:
                partial[v] -= 1
    phase = sum(c * partial[u] for c, u in zip(row, sites, strict=True)) % 1
    scaled = phase * 108
    if scaled.denominator != 1:
        return None
    return int(scaled) * pow(23, -1, 108) % 108


def observe(near, bank):
    sites = sorted(near)
    return [int(paid_probe(bank, site, sites, near)[0][0]) for site in sites]


def acquisition():
    readings = json.loads((HERE / "readings.json").read_text())
    near = {int(u): ns for u, ns in readings["near"].items()}
    sites = sorted(near)
    row = inverse_balance(near)[sites.index(8)]
    assert row[sites.index(2)] - row[sites.index(36)] == Fraction(23, 108)
    common = {0: 10, 3: 1, 8: 1, 17: 1, 37: 1}
    bank, _ = prepare_witness(1901)
    cases = []
    for dose in (0, 1, 53, 54, 107, 108, 109):
        finished = [settle(release(bank, u, dose), common) for u in (2, 36)]
        for disturbed in ([False, True] if dose == 53 else [False]):
            arms = [release(b, u, 1) for b, u in zip(finished, (2, 36), strict=True)] if disturbed else finished
            left, right = (observe(near, b) for b in arms)
            observed = read_dose(near, row, left, right)
            assert observed == (dose + disturbed) % 108
            cases.append({
                "dose": dose, "differentFurtherGrant": disturbed,
                "leftDoors": left, "rightDoors": right, "readResidue": observed,
            })
    return {"seed": 1901, "firstSource": 2, "secondSource": 36,
            "commonFurtherGrant": common, "trials": cases}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    measured = acquisition()
    artifact(HERE / "residues.json", measured, args.record)
    for c in measured["trials"]:
        print(c["dose"], c["differentFurtherGrant"], c["readResidue"])
