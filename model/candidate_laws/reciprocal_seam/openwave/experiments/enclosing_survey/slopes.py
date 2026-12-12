"""First-order modular readings and Fisher prices on the same accepted trials."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import fsum, log

from .prices import price, trials
from .read import HERE, SOURCE, require

CHARGE = (0, 1, 1, 1, 0, -3, -3)
LOAD = (0, 1, 1, 1, 1, 1, 2)
ACCESS = SOURCE.with_name("visibility.json")


def keys(k, b, c):
    loads = LOAD[b], LOAD[c]
    charges = CHARGE[b], CHARGE[c]
    return dict(
        mask=k,
        catalog_1=(k, loads[0 if k == 2 else 1]),
        catalog_5=(k, loads),
        charge=(k, charges),
        catalog_5_and_charge=(k, loads, charges),
        outside=(k, b, c),
    )


def logs(n):
    for p in (2, 3, 5, 7):
        while n % p == 0:
            yield p
            n //= p
    require(n == 1, "Unrecognized multiplicity")


def evaluate(score, access=None):
    obs = trials()
    average = F(sum(score), len(obs))
    raw = [s - average for s in score]
    dx = sum(z for z, (k, _, _) in zip(raw, obs, strict=True) if k == 0)
    require(dx != 0 and sum(raw) == 0, "No normalized tilt")
    rows = {}
    for field in keys(*obs[0]):
        count, delta = Counter(), Counter()
        for z, word in zip(raw, obs, strict=True):
            key = keys(*word)[field]
            count[key] += 1
            delta[key] += z / dx
        coeff = defaultdict(F)
        information = F(0)
        for key, n in count.items():
            for p in logs(n):
                coeff[p] -= delta[key]
            information += len(obs) * delta[key] ** 2 / n
            if field == "catalog_5_and_charge":
                require(n == 3 ** key[2].count(1), "Unresolved colours")
            if field == "catalog_5":
                require(n == 5 ** key[1].count(1), "Unresolved singles")
        if access is not None:
            ref = access[field]
            require(
                len(count) == ref["distinct"]
                and 1 / information == F(ref["variance"]["calibrated"]),
                "Different receiver partition",
            )
        slope = fsum(float(a) * log(p) for p, a in coeff.items())
        rows[field] = dict(
            groups=len(count),
            log_coefficients={str(p): str(a) for p, a in sorted(coeff.items()) if a},
            nats_per_hexagon=round(slope, 12),
            stationary_error=round(slope - log(7), 12),
            variance=str(1 / information),
        )
    return rows


def neutral_control():
    """Use a common, correlated stock prior. Normalize on accepted trials."""
    change = {(0, 0): 2, (4, 0): -6, (4, 4): 3}
    banks = []
    for sign in (-1, 0, 1):
        n = 0
        work = F(0)
        singles = 0
        charge = Counter()
        small = 0
        for k, b, c in trials():
            copies = 7 + sign * change.get((b, c), 0)
            require(copies > 0, "Empty support")
            n += copies
            small += copies * int(k == 0)
            singles += copies * (int(LOAD[b] == 1) + int(LOAD[c] == 1))
            work += copies * price(k, b, c)
            charge[CHARGE[b], CHARGE[c]] += copies
        banks.append(
            dict(
                sign=sign,
                accepted=n,
                offers=3 * (7 * 49 + sign * sum(change.values())),
                marked_area=str(2 - F(small, n)),
                x=str(F(small, n)),
                mean_work=str(work / n),
                singles=singles,
                joint_charges={
                    str(pair): value for pair, value in sorted(charge.items())
                },
            )
        )
    for field in ("accepted", "singles", "mean_work", "joint_charges"):
        require(all(m[field] == banks[0][field] for m in banks), "Broken control")
    slopes = evaluate([change.get((b, c), 0) for _, b, c in trials()])
    for k in ("catalog_5", "catalog_5_and_charge", "outside"):
        require(not slopes[k]["log_coefficients"], "Hidden slope")
    return dict(banks=banks, readers=slopes)


def run():
    archive = json.loads(ACCESS.read_bytes())
    original = json.loads(SOURCE.read_bytes())
    experiments = [p["stock_transfer"] for p in original["panels"]]
    B, C = experiments[0]["B"], experiments[0]["C"]
    require(
        all(row["B"] == B and row["C"] == C for row in experiments),
        "Transfer differs between apertures",
    )
    obs = trials()
    tilt = [B[b] + C[c] for _, b, c in obs]
    # Each charge distribution, including the joint one, is held within a mask.
    for k in range(3):
        groups = defaultdict(list)
        for (m, b, c), z in zip(obs, tilt, strict=True):
            if m == k:
                groups[CHARGE[b], CHARGE[c]].append(z)
        require(
            len({F(sum(z), len(z)) for z in groups.values()}) == 1,
            "Conditional electric distribution changed",
        )
    calibrated = evaluate(tilt, archive["prices"])
    require(calibrated["mask"]["log_coefficients"] == {"7": "1"}, "Mask entropy")
    rich = calibrated["catalog_5_and_charge"]
    require(rich["log_coefficients"] == {"3": "3/7"}, "Joint entropy")
    require(not calibrated["outside"]["log_coefficients"], "Word slope")
    return dict(
        release=archive["release"],
        manifests=archive["manifests"],
        visibility_sha256=sha256(ACCESS.read_bytes()).hexdigest(),
        transfer_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        calibrated=calibrated,
        compensated=neutral_control(),
        vacancy_bias=evaluate([int(b == 0) for _, b, _ in obs]),
        neutral_exchange=evaluate([int(b == 0) - int(b == 4) for _, b, _ in obs]),
        least_common_error=round((log(7) - 3 / 7 * log(3)) / 2, 12),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    dump = json.dumps(run(), indent=2) + "\n"
    if parser.parse_args().verify:
        require(dump == (HERE / "slopes.json").read_text(), "Modular slope changed")
        print("Confirmed first variations for three preparations and six receivers.")
    else:
        print(dump, end="")
