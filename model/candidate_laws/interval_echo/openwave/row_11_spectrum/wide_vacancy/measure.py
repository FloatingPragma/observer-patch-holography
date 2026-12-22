"""Certify finite-time blank-host vacancy records on a level-202 slice."""

import argparse
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256, shake_256
import json
from math import factorial, inf, nextafter
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo import candidate

HERE = Path(__file__).resolve().parent
LEVEL = 202
FACES = (1, 7, 13, 18)
POWERS = 40
TIMES = tuple(Fraction(1, denominator) for denominator in (16, 8, 4, 2))
SHOTS = 2**22
SEEDS = (2026123713, 2026123727)
CENTER = 43


def links_wide(model):
    @cache
    def neighbors(station):
        owner, port = divmod(station, 12)
        adjacent = [12 * owner + q for q in model.internal[port]]
        gateways = model.ports(owner)
        if len(set(gateways)) != 3:
            raise ValueError("Repeated gateway port")
        if port in gateways:
            slot = gateways.index(port)
            other, reciprocal = model.neighbor(model.level, owner, slot)
            if model.neighbor(model.level, other, reciprocal) != (owner, slot):
                raise ValueError("Reciprocal gateway disagreement")
            adjacent.append(12 * other + model.ports(other)[reciprocal])
        return tuple(sorted(adjacent))

    return neighbors


def neighborhood(neighbors, owner, radius):
    frontier = set(range(12 * owner, 12 * owner + 12))
    seen = set(frontier)
    for _ in range(radius):
        frontier = {q for port in frontier for q in neighbors(port)} - seen
        seen.update(frontier)
    rows = {}
    for port in seen:
        native = neighbors(port)
        d = len(native)
        assert d in (5, 6)
        # Twice the host-relative one-vacancy generator, centered at 43.
        diag = 2 * candidate.KAPPA * (2 * d - 6) + d - 2 * CENTER
        rows[port] = int(diag), tuple(q for q in native if q in seen)
    assert all(port in rows[q][1] for port, (_, links) in rows.items() for q in links)
    return rows


def moments(rows, source, targets):
    record = [[] for _ in targets]
    vector = {source: 1}
    for step in range(POWERS + 1):
        for events, target in zip(record, targets, strict=True):
            events.append(vector.get(target, 0))
        if step == POWERS:
            break
        out = {}
        for port, value in vector.items():
            if value == 0:
                continue
            diag, links = rows[port]
            out[port] = out.get(port, 0) + diag * value
            for q in links:
                out[q] = out.get(q, 0) - value
        vector = out
    return record


def probability(path, exposure):
    real, imag = Fraction(0), Fraction(0)
    for power, moment in enumerate(path):
        term = moment * (exposure / 2) ** power / factorial(power)
        if power % 2 == 0:
            real += term if power % 4 == 0 else -term
        else:
            imag += term if power % 4 == 3 else -term
    error = (11 * exposure) ** (POWERS + 1) / factorial(POWERS + 1)
    probability = real**2 + imag**2
    width = 2 * error + error**2
    lower, upper = probability - width, probability + width
    bounds = [
        max(0, nextafter(float(lower), -inf)),
        min(1, nextafter(float(upper), inf)),
    ]
    return float(probability), bounds


def enrollments():
    width = 4**LEVEL
    tag = b"oph/interval-echo/wide-vacancy/v1\0"
    return [
        face * width
        + int.from_bytes(shake_256(tag + bytes([face])).digest(51), "big") % width
        for face in FACES
    ]


def records(neighbors, owner, labs, geometry_check=None):
    core = neighborhood(neighbors, owner, POWERS // 2)
    padded = neighborhood(neighbors, owner, POWERS // 2 + 1)
    if geometry_check is not None:
        assert all(neighbors(q) == geometry_check(q) for q in padded)
    launches = []
    for port in range(12):
        source = 12 * owner + port
        full = neighbors(source)
        targets = [source, *(q for q in full if q // 12 != owner)]
        path = moments(core, source, targets)
        assert path == moments(padded, source, targets)
        d = len(full)
        assert path[0][0] == 1 and path[0][1] == core[source][0]
        assert path[0][2] - path[0][1] ** 2 == d
        receipts = []
        for time in TIMES:
            readings = [probability(m, time) for m in path]
            weights = [p for p, _ in readings]
            rest = 1 - sum(weights)
            if rest < 0:
                raise ArithmeticError("Negative outside record probability")
            tape = [lab.multinomial(SHOTS, [*weights, rest]).tolist() for lab in labs]
            receipts.append(
                {"time": str(time), "bounds": [v for _, v in readings], "counts": tape}
            )
        launches.append(
            {
                "port": port,
                "degree": d,
                "terminal_addresses": [[str(q // 12), q % 12] for q in targets],
                "centered_path_moments": [[str(n) for n in m] for m in path],
                "records": receipts,
            }
        )
    return {
        "owner": str(owner),
        "active_ports": len(core),
        "padded_ports": len(padded),
        "launches": launches,
    }


def run(archive):
    # The audit reads strict-history geometry. The launch is prepared blank and filled.
    from observer_zero_radar import ArchiveRadar, MANIFEST_SHA
    from strict_history.wide_replay import WideReplay

    archived = ArchiveRadar(archive)

    @cache
    def links_13(station):
        return tuple(sorted(target for target, _ in archived.links(station)))

    assert candidate.KAPPA == 8
    wide = links_wide(WideReplay(LEVEL, digits=110))
    precise = links_wide(WideReplay(LEVEL, digits=155))
    labs = [np.random.default_rng(s) for s in SEEDS]
    results = {str(level): [] for level in (13, LEVEL)}
    for owner in enrollments():
        results["13"].append(records(links_13, owner >> (2 * (LEVEL - 13)), labs))
        results[str(LEVEL)].append(records(wide, owner, labs, precise))
    comparisons = [
        (a, b)
        for x, y in zip(results["13"], results[str(LEVEL)], strict=True)
        for a, b in zip(x["launches"], y["launches"], strict=True)
    ]
    latest = [
        r
        for cell in results[str(LEVEL)]
        for launch in cell["launches"]
        for r in launch["records"]
        if r["time"] == "1/2"
    ]
    probability_ranges = [[r["bounds"][0][j] for r in latest] for j in (0, 1)]
    summary = {
        "launches_per_level": len(comparisons),
        "gateway_launches_per_level": sum(a["degree"] == 6 for a, _ in comparisons),
        "matched_return_moment_sequences_across_levels": sum(
            a["centered_path_moments"][0] == b["centered_path_moments"][0]
            for a, b in comparisons
        ),
        "largest_degree_40_slice_ports": max(
            r["active_ports"] for cells in results.values() for r in cells
        ),
        "level202_half_tick_return_range": [
            min(probability_ranges[0]),
            max(probability_ranges[1]),
        ],
        "whole_one_vacancy_energy_band": [32, 54],
        "max_ratio_with_filled_host_reference": "27/16",
    }
    return {
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "level13_manifest_sha256": MANIFEST_SHA,
        "powers": POWERS,
        "seeds": SEEDS,
        "shots_per_bank": SHOTS,
        "summary": summary,
        "levels": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    path = HERE / "records.json.gz"
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise ValueError("Vacancy slice records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
