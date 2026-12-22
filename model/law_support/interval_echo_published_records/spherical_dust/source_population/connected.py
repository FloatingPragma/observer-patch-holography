"""Weigh the covariance above the product of independently read local post rates."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, log
from pathlib import Path

from model.candidate_laws.interval_echo import clock
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from .. import exterior_reader, reference_comparison as sphere

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "correlation.json"


def conditional_census(panels):
    # Given its traveller tape and home total, each placement of the home
    # ones has the same probability. Independence is across simulated runs.
    distribution = [1]
    observed = 0
    expected = Q(0)
    variance = Q(0)
    normalizer = 1
    services = 0
    for panel in panels:
        for row in panel["native"]["raw"]:
            t, h = row["traveller"], row["home"]
            size, n, k = len(t), t.count("1"), h.count("1")
            observed += sum(a == b == "1" for a, b in zip(t, h, strict=True))
            services += size
            expected += Q(n * k, size)
            variance += Q(n * k * (size - k) * (size - n), size**2 * (size - 1))
            terms = [
                (c, comb(n, c) * comb(size - n, k - c))
                for c in range(max(0, n + k - size), min(n, k) + 1)
            ]
            normalizer *= comb(size, k)
            following = [0] * (len(distribution) + terms[-1][0])
            for c, ways in terms:
                for j, old in enumerate(distribution):
                    following[j + c] += ways * old
            distribution = following
    if (
        sum(distribution) != normalizer
        or sum(i * w for i, w in enumerate(distribution)) != expected * normalizer
    ):
        raise ArithmeticError(
            "The exact conditional census has the wrong normalization or first moment"
        )
    second = sum(i * i * w for i, w in enumerate(distribution))
    if Q(second, normalizer) - expected**2 != variance:
        raise ArithmeticError(
            "The permutation variance disagrees with the finite population law"
        )
    tail = sum(
        w
        for i, w in enumerate(distribution)
        if abs(i - expected) >= abs(observed - expected)
    )

    def quantile(p):
        run = 0
        for j, w in enumerate(distribution):
            run += w
            if run >= normalizer * p:
                return j
        raise ValueError("Unattainable quantile")

    return {
        "services": services,
        "observed": observed,
        "mean": str(expected),
        "variance": str(variance),
        "central_99": [quantile(Q(1, 200)), quantile(Q(199, 200))],
        "two_sided_tail": float(Q(tail, normalizer)),
        "observed_connected_rate": str((observed - expected) / services),
    }


def reference_bodies():
    run = clock.material_replay(federation(1), SCHEDULE, seed=31, age_bits=3)
    words = [(e["tick"], e["home_tick"]) for e in run["local_events"]]
    counts = Counter(words)
    size = len(words)
    if [counts[p] for p in ((0, 0), (0, 1), (1, 0), (1, 1))] != [12, 10, 3, 8]:
        raise ValueError("The four recorded source classes differ")
    t = Q(sum(a for a, b in words), size)
    h = Q(sum(b for a, b in words), size)
    target = {(i, j): (t if i else 1 - t) * (h if j else 1 - h) for i, j in counts}
    weights = {
        "native": [Q(1, size)] * size,
        "product": [target[word] / counts[word] for word in words],
    }
    reference_odds = Q(counts[0, 1] * counts[1, 0], counts[0, 0] * counts[1, 1])
    modular = {}
    readings = {}
    coincidence = {}
    for arm, lottery in weights.items():
        if sum(lottery) != 1 or min(lottery) <= 0:
            raise ValueError("Every service must receive its declared positive weight")
        if [
            sum(w * p[i] for w, p in zip(lottery, words, strict=True)) for i in (0, 1)
        ] != [t, h]:
            raise ArithmeticError("A native marginal changed")
        c = sum(w * a * b for w, (a, b) in zip(lottery, words, strict=True))
        coincidence[arm] = c
        scores = [(-log(counts[p] / size), -log(float(target[p]))) for p in words]
        modular[arm] = [
            sum(float(w) * s[i] for w, s in zip(lottery, scores, strict=True))
            for i in (0, 1)
        ]
        readings[arm] = {
            "coupled": sphere.geometry_tickets(t + c, t + c),
            "optically_blind": sphere.geometry_tickets(t, t + c),
        }
    gain_stock, collar = exterior_reader.source_counts()["ordinary"]
    if collar:
        raise ValueError("An ordinary calibration has a coincidence source")
    raw_gain = sphere.geometry_tickets(gain_stock, gain_stock)
    gains = [m / gain_stock for m in sphere.mass_lengths(raw_gain)]
    delta_k = [
        b - a for a, b in zip(modular["product"], modular["native"], strict=True)
    ]
    predicted_c = delta_k[0] / log(float(reference_odds))
    if (
        abs(predicted_c - float(coincidence["native"] - coincidence["product"])) > 1e-13
        or abs(delta_k[1]) > 1e-13
    ):
        raise ArithmeticError("The fixed-marginal reference identity failed")
    delta = {}
    for arm in ("coupled", "optically_blind"):
        new, ref = [
            sphere.mass_lengths(readings[s][arm]) for s in ("native", "product")
        ]
        difference = [b - a for a, b in zip(ref, new, strict=True)]
        predicted = [
            0 if arm == "optically_blind" and i == 0 else float(g) * predicted_c
            for i, g in enumerate(gains)
        ]
        if (
            max(abs(float(x) - y) for x, y in zip(difference, predicted, strict=True))
            >= 1e-8
        ):
            raise ArithmeticError(
                "The modular contrast misses a clock or release contrast"
            )
        delta[arm] = list(map(float, difference))
    return {
        "words": ["".join(map(str, p)) for p in words],
        "product_address_weights": list(map(str, weights["product"])),
        "singles": [str(t), str(h)],
        "coincidence": {k: str(v) for k, v in coincidence.items()},
        "reference_odds": str(reference_odds),
        "modular_contrasts_reference_and_product": delta_k,
        "ordinary_calibration": raw_gain,
        "readings": readings,
        "mass_length_difference": delta,
        "excess_fraction_of_native_coincidence": str(
            (coincidence["native"] - t * h) / coincidence["native"]
        ),
    }


def run():
    source = HERE / "records.json"
    return {
        "schema": "oph.connected-publications.v1",
        "source_receipt_sha256": sha256(source.read_bytes()).hexdigest(),
        "protocol_sha256": sha256((HERE / "CORRELATION.md").read_bytes()).hexdigest(),
        "conditional": conditional_census(json.loads(source.read_bytes())["panels"]),
        "matched": reference_bodies(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        saved = json.loads(RECEIPT.read_text())
        for k in ("schema", "source_receipt_sha256", "protocol_sha256", "conditional"):
            if result[k] != saved[k]:
                raise ValueError(
                    f"The conditional population or its input changed in {k}"
                )
        # Both integrations have an eight-tick cross-platform allowance. The
        # independently reduced packet also checks calibrated differences from
        # the recorded clocks themselves.
        for k in result["matched"].keys() - {
            "ordinary_calibration",
            "readings",
            "mass_length_difference",
            "modular_contrasts_reference_and_product",
        }:
            if result["matched"][k] != saved["matched"][k]:
                raise ValueError(f"The matched address census changed in {k}")
        a, b = result["matched"], saved["matched"]
        for v, w in zip(
            a["modular_contrasts_reference_and_product"],
            b["modular_contrasts_reference_and_product"],
            strict=True,
        ):
            if abs(v - w) > 1e-13:
                raise ValueError("The recorded modular contrasts changed")

        def close_ticks(actual, archived):
            if set(actual) != set(archived) or any(
                type(y) is not int or abs(x - y) > 8
                for k in actual
                for x, y in zip(actual[k], archived[k], strict=True)
            ):
                raise ValueError("An exterior material ticket changed")

        close_ticks(a["ordinary_calibration"], b["ordinary_calibration"])
        for arm in ("coupled", "optically_blind"):
            for material in ("native", "product"):
                close_ticks(a["readings"][material][arm], b["readings"][material][arm])
            ref, held = [
                sphere.mass_lengths(b["readings"][m][arm])
                for m in ("product", "native")
            ]
            deltas = [float(y - x) for x, y in zip(ref, held, strict=True)]
            if (
                deltas != b["mass_length_difference"][arm]
                or max(
                    abs(x - y)
                    for x, y in zip(
                        deltas, a["mass_length_difference"][arm], strict=True
                    )
                )
                >= 1e-8
            ):
                raise ValueError("A saved contrast differs from its ticket reduction")
    print(
        json.dumps(
            {
                "chance_comparison": result["conditional"],
                "matched_contrasts": result["matched"]["mass_length_difference"],
            },
            indent=2,
        )
    )
