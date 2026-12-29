"""Compare the archived Janus Balance erasure totals with exact residual tests."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import log, sqrt
from pathlib import Path
import re

from . import decode
from .exact import Q

BASE = "17255a01a7001260e9dfeeec47b0d6a156e7e788"
ATLAS = "99870398e3d516f899c600e9bf25ba53c7f513142ba8facbe1cedd94b23f915b"
PORTS = (0, 1, 4, 5, 8, 9)
REQUESTS = tuple((p, 1) for p in PORTS) + ((0, -1),)
OUTLETS = ((0, 1), (2, 1), (0, -1))
SOURCES = {
    "erasure": (14194000, "de2a2fb0bbecef9c3c52da6ef8d1075c813629ac91bb6f7e55f0b98e41833e42"),
    "strong": (14195000, "a2872c2b82b587d040ce50cb0a366d3ba96a1d1cb6dafaff526bdb2fbd452aca"),
}
N = 1280
COMPARISONS = ((0, 0), (1, 1), (0, 1))
M = 864
ALPHA = Fraction(1, 20)
LOG_ARGUMENTS = {"direct": int(2 * M / ALPHA), "historical": 720, "equal_budget": 1440}
FIRST_TERMS = 16


def validate_blocks(campaign, receipt):
    """Check the ordered aggregate metadata before returning the two batches."""
    if not isinstance(receipt, dict) or receipt.get("atlas") != ATLAS:
        raise ValueError(f"{campaign}: wrong native atlas")
    blocks = receipt.get("blocks")
    if not isinstance(blocks, list) or len(blocks) != 14:
        raise ValueError(f"{campaign}: expected 14 detector blocks")
    first_seed, _ = SOURCES[campaign]
    digests = set()
    for i, block in enumerate(blocks):
        batch, setting = divmod(i, len(REQUESTS))
        expected_seed = first_seed + 64 * i
        if not isinstance(block, dict):
            raise ValueError(f"{campaign} block {i}: expected a record")
        for key, expected in (("batch", batch), ("books", 64), ("seed", expected_seed)):
            if type(block.get(key)) is not int or block[key] != expected:
                raise ValueError(f"{campaign} block {i}: invalid {key}")
        request = block.get("request")
        if (
            not isinstance(request, list)
            or not all(type(value) is int for value in request)
            or tuple(request) != REQUESTS[setting]
        ):
            raise ValueError(f"{campaign} block {i}: out-of-order request")
        digest = block.get("sha256")
        if (
            not isinstance(digest, str)
            or re.fullmatch(r"[0-9a-f]{64}", digest) is None
            or digest in digests
        ):
            raise ValueError(f"{campaign} block {i}: invalid or repeated digest")
        digests.add(digest)
        counts = block.get("counts")
        if (
            not isinstance(counts, list)
            or len(counts) != (2 if setting < len(PORTS) else 3)
            or any(type(count) is not int or count < 0 for count in counts)
            or sum(counts) != N
        ):
            raise ValueError(f"{campaign} block {i}: invalid opening totals")
    return tuple(
        tuple(tuple(block["counts"]) for block in blocks[i : i + 7])
        for i in (0, 7)
    )


def load_totals(directory):
    totals = {}
    seeds = set()
    for campaign, (_, expected_hash) in SOURCES.items():
        raw = (directory / f"{campaign}.json").read_bytes()
        if sha256(raw).hexdigest() != expected_hash:
            raise ValueError(f"{campaign}: source SHA-256 mismatch")
        receipt = json.loads(raw)
        totals[campaign] = validate_blocks(campaign, receipt)
        for block in receipt["blocks"]:
            pages = range(block["seed"], block["seed"] + block["books"])
            if not seeds.isdisjoint(pages):
                raise ValueError(f"{campaign}: seed ranges overlap")
            seeds.update(pages)
    return totals


@cache
def log_bounds(argument, terms):
    """Enclose log(argument) by reducing to log(2) and log(x), 1 <= x < 2."""
    def series(x):
        u = (x - 1) / (x + 1)
        power = u
        lower = Fraction(0)
        for j in range(terms):
            lower += 2 * power / (2 * j + 1)
            power *= u * u
        return lower, lower + 2 * power / ((2 * terms + 1) * (1 - u * u))

    shift = argument.bit_length() - 1
    a, b = series(Fraction(2))
    c, d = series(Fraction(argument, 2**shift))
    return shift * a + c, shift * b + d


def rejects(statistic, argument):
    for terms in (FIRST_TERMS, 32, 64, 128, 256):
        lower, upper = log_bounds(argument, terms)
        if statistic > upper:
            return True
        if statistic <= lower:
            return False
    raise ArithmeticError(f"Indeterminate comparison with log({argument})")


@dataclass(frozen=True)
class Prediction:
    kind: str
    index: int
    weights: tuple
    offset: Q
    value: Q


def predict(given):
    """Predict from a mapping of available contrast positions to values."""
    if len(given) not in (3, 5) or any(type(i) is not int or i not in range(len(PORTS)) for i in given):
        raise ValueError("Use three or five distinct detector positions")
    keep = tuple(sorted(given))
    sharp = decode.weights(keep)
    joint = decode.joint_weights(sharp)
    for kind, rows, offsets in (
        ("sharp", sharp, (0,) * 6),
        ("joint", joint, (5, 5, 6)),
    ):
        for index, (weights, numerator) in enumerate(zip(rows, offsets, strict=True)):
            if kind == "sharp" and index in given:
                continue
            offset = Q(numerator) / 16
            value = offset + sum(w * given[i] for i, w in zip(keep, weights, strict=True))
            yield Prediction(kind, index, weights, offset, value)


def scales(weights, h):
    """Return the squared direct and propagated range factors."""
    width = 2 * sum(map(abs, weights)) + h
    return 4 * sum(w * w for w in weights) + h * h, width * width


@dataclass(frozen=True)
class Reading:
    campaign: str
    batches: tuple
    keep: tuple
    prediction: Prediction
    observed: Q
    h: int
    squared_range: Q
    propagated: Q

    @property
    def key(self):
        return self.campaign, self.batches, self.keep, self.prediction.kind, self.prediction.index

    @property
    def residual(self):
        return self.prediction.value - self.observed

    @property
    def statistic(self):
        return 2 * N * self.residual * self.residual / self.squared_range

    @property
    def propagated_statistic(self):
        return 2 * N * self.residual * self.residual / self.propagated

    def decision(self, method):
        statistic = self.statistic if method == "direct" else self.propagated_statistic
        return rejects(statistic, LOG_ARGUMENTS[method])


def compare(campaign, batches, available, held):
    for size in (3, 5):
        for keep in combinations(range(len(PORTS)), size):
            given = {i: available[i] for i in keep}
            for estimate in predict(given):
                sharp = estimate.kind == "sharp"
                h = 2 if sharp else 1
                observed = held[0 if sharp else 1][estimate.index]
                squared_range, propagated = scales(estimate.weights, h)
                yield Reading(campaign, batches, keep, estimate, observed, h, squared_range, propagated)


def validate_family(rows):
    if len(rows) != M or len({row.key for row in rows}) != M:
        raise ValueError("Incomplete or duplicated residual family")


def reconstruct(totals):
    rows = []
    historical = {}
    for campaign, counts in totals.items():
        batches = tuple(map(decode.values, counts))
        for source, target in COMPARISONS:
            rows.extend(compare(campaign, (source, target), batches[source][0], batches[target]))
        historical[campaign] = decode.evaluate(counts)
    validate_family(rows)
    return rows, historical


def ports(keep):
    return [PORTS[i] for i in keep]


def identifier(row):
    prediction = row.prediction
    output = PORTS[prediction.index] if prediction.kind == "sharp" else prediction.index
    return {
        "campaign": row.campaign,
        "batches": list(row.batches),
        "keep_ports": ports(row.keep),
        "kind": prediction.kind,
        "output": output,
    }


def radius(scale, method):
    return sqrt(decode.number(scale) * log(LOG_ARGUMENTS[method]) / (2 * N))


def extent(values):
    values = list(values)
    return [round(min(values), 8), round(max(values), 8)]


def group_outputs(rows, decisions):
    by_group = {}
    for row in rows:
        kind = row.prediction.kind
        if decisions[row.key]:
            by_group.setdefault(row.keep, {"sharp": [], "joint": []})[kind].append(
                identifier(row)["output"]
            )
    return [{"keep_ports": ports(keep), **outputs} for keep, outputs in sorted(by_group.items())]


def summary(rows, decisions):
    groups = len({row.keep for row in rows})
    rejected_groups = len({row.keep for row in rows if decisions[row.key]})
    rejected = {kind: sum(decisions[row.key] for row in rows if row.prediction.kind == kind)
                for kind in ("sharp", "joint")}
    retained = {kind: sum(not decisions[row.key] for row in rows if row.prediction.kind == kind)
                for kind in ("sharp", "joint")}
    return {
        "groups_rejected": rejected_groups,
        "groups_retained": groups - rejected_groups,
        "rejected": rejected,
        "retained": retained,
    }


def certify_historical(summary, replay):
    if summary["groups_rejected"] != replay["rejected_groups"] or any(
        summary["rejected"][kind] != replay[kind]["fail"] for kind in ("sharp", "joint")
    ):
        raise ArithmeticError("Historical replay disagrees with certified decisions")


def direct_fraction(row):
    return round(sqrt(decode.number(row.statistic) / log(LOG_ARGUMENTS["direct"])), 8)


def summarize_comparison(rows, historical):
    decisions = {method: {row.key: row.decision(method) for row in rows}
                 for method in LOG_ARGUMENTS}
    methods = {method: summary(rows, decisions[method]) for method in decisions}
    certify_historical(methods["historical"], historical)
    direct = decisions["direct"]
    methods["direct"]["outputs"] = group_outputs(rows, direct)
    for method in ("historical", "equal_budget"):
        comparator = decisions[method]
        methods[method]["lost_from_direct"] = group_outputs(
            rows, {key: direct[key] and not comparator[key] for key in direct}
        )
        methods[method]["gained_over_direct"] = group_outputs(
            rows, {key: comparator[key] and not direct[key] for key in direct}
        )
    return {
        **methods,
        "max_direct_fraction": direct_fraction(max(rows, key=lambda row: row.statistic)),
        "max_abs_residual": {
            kind: round(decode.number(max(abs(row.residual) for row in rows
                                          if row.prediction.kind == kind)), 8)
            for kind in ("sharp", "joint")
        },
    }


def radius_ratios(rows):
    return {
        str(size): {
            method: {
                kind: extent(
                    radius(row.squared_range, "direct") / radius(row.propagated, method)
                    for row in rows if row.prediction.kind == kind and len(row.keep) == size
                )
                for kind in ("sharp", "joint")
            }
            for method in ("historical", "equal_budget")
        }
        for size in (3, 5)
    }


def closest(rows):
    """Choose the closest statistic to the direct cutoff using exact comparisons."""
    argument = LOG_ARGUMENTS["direct"]
    rejected, retained = [], []
    for row in rows:
        (rejected if row.decision("direct") else retained).append(row)
    if not rejected:
        return max(retained, key=lambda row: row.statistic)
    if not retained:
        return min(rejected, key=lambda row: row.statistic)
    below = max(retained, key=lambda row: row.statistic)
    above = min(rejected, key=lambda row: row.statistic)
    midpoint = (below.statistic + above.statistic) / 2
    return below if rejects(midpoint, argument) else above


def export_row(row):
    estimate = row.prediction
    error = decode.number(row.residual)
    direct_radius = radius(row.squared_range, "direct")
    return {
        **identifier(row),
        "weights": [w.coefficients() for w in estimate.weights],
        "offset": estimate.offset.coefficients(),
        "prediction": estimate.value.coefficients(),
        "target": row.observed.coefficients(),
        "R": row.residual.coefficients(),
        "h": row.h,
        "V": row.squared_range.coefficients(),
        "T": row.statistic.coefficients(),
        "propagated_range_squared": row.propagated.coefficients(),
        "propagated_T": row.propagated_statistic.coefficients(),
        "mean_interval_display": [round(error - direct_radius, 12), round(error + direct_radius, 12)],
        "rejected": {method: row.decision(method) for method in LOG_ARGUMENTS},
    }


def receipt(rows, historical):
    campaigns = {}
    for campaign, replay in historical.items():
        comparisons = {}
        for source, target in COMPARISONS:
            old = replay["correct"][source] if source == target else replay["changed"]
            comparisons[f"{source}->{target}"] = {
                str(size): summarize_comparison(
                    [r for r in rows if r.campaign == campaign
                     and r.batches == (source, target) and len(r.keep) == size],
                    old[str(size)],
                )
                for size in (3, 5)
            }
        campaigns[campaign] = {
            "comparisons": comparisons,
            "historical_damage_candidates": [ports(x) for x in replay["damaged"]],
            "historical_untouched_candidates": [ports(x) for x in replay["untouched"]],
        }
    near = closest(rows)
    matched = [row for row in rows if row.batches[0] == row.batches[1]]
    largest = max(matched, key=lambda row: row.statistic)
    return {
        "base": BASE,
        "sources": {f"{c}.json": digest for c, (_, digest) in SOURCES.items()},
        "atlas": ATLAS,
        "scope": "Retrospective reproduction on the Janus Balance Level 0 openings",
        "hypothesis": "Fixed assigned preparations and independent ideal tickets at distinct openings",
        "receivers": [0, 13],
        "n_per_detector_block": N,
        "M": M,
        "alpha": str(ALPHA),
        "log_arguments": LOG_ARGUMENTS,
        "initial_log_series_terms": FIRST_TERMS,
        "direct_radius_ratio": radius_ratios(rows),
        "ordered_ports": list(PORTS),
        "joint_outlets_by_index": [list(tag) for tag in OUTLETS],
        "matched": {
            "rows": len(matched),
            "rejected": {method: sum(row.decision(method) for row in matched) for method in LOG_ARGUMENTS},
            "max_direct_fraction": direct_fraction(largest),
            "largest": identifier(largest),
        },
        "nearest_direct_cutoff": {
            **identifier(near),
            "R": near.residual.coefficients(),
            "V": near.squared_range.coefficients(),
            "T": near.statistic.coefficients(),
            "distance": round(abs(decode.number(near.statistic) - log(LOG_ARGUMENTS["direct"])), 8),
            "rejected": near.decision("direct"),
        },
        "campaigns": campaigns,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true", help="Export all 864 signed residuals")
    args = parser.parse_args()
    rows, historical = reconstruct(load_totals(Path(__file__).parent))
    result = [export_row(row) for row in rows] if args.rows else receipt(rows, historical)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
