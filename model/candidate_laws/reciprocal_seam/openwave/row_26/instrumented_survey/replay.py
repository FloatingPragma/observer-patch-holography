"""Independent clock, echo and directional acquisitions on the whole six-owner source."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np
import sympy as sym

from ....electric import ElectricField
from ...row_03.local_clock_fringe.observer_readout import (
    sample_clock,
    decode_clock,
    BUDGET,
    SHOTS,
)
from ...row_29.finite_pulse import edge
from ..rim_capacity.acquire import ARCHIVE, require
from .aperture import acquisition

HERE = Path(__file__).resolve().parent
SPACING = 3
LAST = 18
BOOKED_EXPOSURE = 0.4


def chronology(data):
    last = 26 if data["lateral_design"] else LAST
    cfg = data | dict(last=last, spacing=SPACING)
    raw = subprocess.check_output(
        ["node", str(HERE / "launch.mjs")], input=json.dumps(cfg).encode()
    )
    native = json.loads(raw)
    source_hash = sha256(raw).hexdigest()
    edges = [tuple(e) for e in data["edges"]]
    faces = data["faces"]
    sensors = [edges.index(tuple(e)) for _, _, e in data["installations"]]
    traces = native.pop("runs")
    arms = []
    dist = []
    pools = {k: [] for k in data["guard_taps"]}

    def corrected(trace):
        return [
            [Q(a) - Q(b) for a, b in zip(v, w, strict=True)]
            for v, w in zip(trace["marked"], trace["blank"], strict=True)
        ]

    def first(series):
        return next(i for i, value in enumerate(series) if value)

    for j, bank in enumerate(traces):
        clean = {k: corrected(v) for k, v in bank.items()}
        ordinary = clean["normal"]
        sig = native["signatures"][j]
        field = ElectricField(edges, dict(zip(edges, sig, strict=True)), faces=faces)
        for tick, readings in enumerate(ordinary):
            require(
                [field.read(*e) for e in edges] == readings,
                "Independent face dynamics differs",
            )
            field.step()
            require(
                clean["opposite"][tick] == [-v for v in readings],
                "Reversed marker failed",
            )
            require(
                clean["train"][tick]
                == [
                    v - (ordinary[tick - SPACING][i] if tick >= SPACING else 0)
                    for i, v in enumerate(readings)
                ],
                "Second mark failed custody",
            )
            for g, outward in data["guard_taps"].items():
                vec = [
                    readings[edges.index(edge(a, b))] * (1 if a < b else -1)
                    for a, b in outward
                ]
                require(sum(vec) == 0, "Returned pilot changed enclosed charge")
                pools[g].append(vec)
        entered = {}
        for a in data["owners"] + list(data["outside"]):
            head = [k for k, e in enumerate(edges) if a in e]
            entered[a] = first([any(r[k] for k in head) for r in ordinary])
        remote = []
        ranges = []
        for k, tap in enumerate(sensors):
            arrives = first([s[tap] for s in ordinary])
            if j == k:
                ranges.append(0)
                continue
            returns = first(
                [
                    v[sensors[j]] != u[sensors[j]]
                    for v, u in zip(ordinary, clean[str(k)], strict=True)
                ]
            )
            held = first(
                [
                    v[sensors[j]] != u[sensors[j]]
                    for v, u in zip(clean["hold"], clean["hold" + str(k)], strict=True)
                ]
            )
            require(
                returns > arrives > 0 and held == returns + 1,
                "Reply timing control failed",
            )
            # Retrieve the second mark on the matched one-launch copy using the signed difference.
            second = first(
                [
                    v[tap] != u[tap]
                    for v, u in zip(clean["train"], ordinary, strict=True)
                ]
            )
            require(second - arrives == SPACING, "Changed mark spacing")
            remote.append(
                dict(
                    station_index=k,
                    first_mark=arrives,
                    second_mark=second,
                    reply=returns,
                    held_reply=held,
                    first_signed_reading=str(ordinary[arrives][tap]),
                    reply_change=str(
                        ordinary[returns][sensors[j]]
                        - clean[str(k)][returns][sensors[j]]
                    ),
                )
            )
            ranges.append(returns)
        dist.append(ranges)
        arms.append(
            dict(
                emitter_index=j,
                first_source_owner_and_outside_reads=entered,
                remote=remote,
            )
        )
    ranks = {}
    for g, v in pools.items():
        witness = []
        for row in v:
            if sym.Matrix(witness + [row]).rank() > len(witness):
                witness.append(row)
            if len(witness) == 2:
                break
        extra = next(r for r in native["chargeControl"] if r["guard"] == g)
        independent = sym.Matrix(witness + [extra["outward"]]).rank()
        require(len(witness) == 2 and independent == 3, "Probe response ranks differ")
        ranks[g] = dict(
            closed_winding_witness=[[str(y) for y in x] for x in witness],
            closed_rank=2,
            charged_exchange_outward=extra["outward"],
            rank_with_deposit=independent,
        )
    require(dist == np.transpose(dist).tolist(), "Reciprocal reply asymmetry")
    matrix = sym.Matrix(dist)
    J = sym.eye(len(dist)) - sym.ones(len(dist)) / len(dist)
    gram = -J * matrix.applyfunc(lambda x: x**2) * J / 2
    eig = gram.eigenvals()
    # Rebuild times only from independent local simulated hand counts.
    rng = np.random.default_rng(2026120526)
    banks = []
    for a, _, _ in data["installations"]:
        shots = sample_clock(rng, BOOKED_EXPOSURE * np.arange(last + 1))
        phases, widths = decode_clock(shots)
        bands = [(float(max(v - widths)), float(min(v + widths))) for v in phases]
        require(
            all(lo <= BOOKED_EXPOSURE * i <= hi for i, (lo, hi) in enumerate(bands)),
            "Clock standard differs",
        )
        banks.append(dict(station=a, hits=shots.tolist(), elapsed_bounds=bands))
    clock_reads = []
    for emit in arms:
        j = emit["emitter_index"]
        for r in emit["remote"]:
            k = r["station_index"]
            emitter = banks[j]["elapsed_bounds"]
            receiver = banks[k]["elapsed_bounds"]
            a, b = receiver[r["first_mark"]], receiver[r["second_mark"]]
            spacing = (b[0] - a[1], b[1] - a[0])
            normal = emitter[r["reply"]]
            held = emitter[r["held_reply"]]
            require(
                spacing[0] <= SPACING * BOOKED_EXPOSURE <= spacing[1] and normal[1] < held[0],
                "Unresolved clock hold or spacing",
            )
            clock_reads.append(
                dict(
                    sender=j,
                    receiver=k,
                    spacing_bounds=spacing,
                    ordinary_reply_bounds=normal,
                    held_reply_bounds=held,
                )
            )
    held_survey = {}
    if data["lateral_design"]:
        # Use half the observed reply appointment count as the operational
        # length. Four reference stations selected before measuring the fifth.
        d = matrix / 2
        G = sym.Matrix(
            [
                [(d[0, i] ** 2 + d[0, j] ** 2 - d[i, j] ** 2) / 2 for i in (1, 2, 3)]
                for j in (1, 2, 3)
            ]
        )
        q = sym.Matrix(
            [(d[0, i] ** 2 + d[0, 4] ** 2 - d[i, 4] ** 2) / 2 for i in (1, 2, 3)]
        )
        require(
            G.is_positive_definite, "The measured reference quartet lost its 3D fit"
        )
        residual = d[0, 4] ** 2 - (q.T * G.inv() * q)[0]
        # For any flat ruler and any weights summing to zero the weighted
        # sum of squared ranges equals minus twice a squared vector norm.
        # Use a witness selected from the appointment record, then bound its
        # value using every independently decoded hand (including its zero).
        tail = [*(-G.inv() * q), sym.Integer(1)]
        witness = [-sum(tail), *tail]
        lower, upper = 0.0, 0.0
        for i in range(5):
            for j in range(i + 1, 5):
                bands = []
                for sender, peer in ((i, j), (j, i)):
                    ticks = banks[sender]["elapsed_bounds"]
                    lo, hi = ticks[dist[sender][peer]]
                    zero_lo, zero_hi = ticks[0]
                    round_trip_exposure = 2 * BOOKED_EXPOSURE
                    bands.append(((lo - zero_hi) / round_trip_exposure, (hi - zero_lo) / round_trip_exposure))
                lo = max(pair[0] for pair in bands)
                hi = min(pair[1] for pair in bands)
                require(0 < lo <= hi, "Reciprocal hand ranges disagree")
                coeff = 2 * float(witness[i] * witness[j])
                interval = sorted((coeff * lo**2, coeff * hi**2))
                lower += interval[0]
                upper += interval[1]
        require(
            lower > 0 and lower <= -2 * residual <= upper,
            "Held clock exclusion unresolved",
        )
        held_survey = dict(
            reference_gram=G.tolist(),
            reference_det=str(G.det()),
            squared_height_required=str(residual),
            reference_tetrahedron_volume_squared=str(G.det() / 36),
            zero_sum_witness=[str(v) for v in witness],
            squared_range_witness_bounds=[lower, upper],
            simultaneous_clock_tail_budget=len(banks) * BUDGET,
        )
        held_survey["reference_gram"] = [
            [str(x) for x in row] for row in held_survey["reference_gram"]
        ]
    return dict(
        native=native,
        held_survey=held_survey,
        raw_tagged_traces_sha256=source_hash,
        clock_banks=banks,
        clock_reads=clock_reads,
        clock_per_bank_tail_budget=BUDGET,
        clock_shots_per_quadrature=SHOTS,
        local_exposure_per_field_appointment=BOOKED_EXPOSURE,
        launches=arms,
        reply_appointments=dist,
        centered_squared_reply_gram_rank=gram.rank(),
        centered_squared_reply_gram_eigenvalues={str(v): n for v, n in eig.items()},
        guard_direction_controls=ranks,
    )


def result(archive, wide=False):
    banks = [acquisition(archive, r, wide=wide) for r in (3000, 7904)]

    def same(r):
        return {k: v for k, v in r.items() if k != "manifest_sha256"}

    require(
        same(banks[0]) == same(banks[1]), "Nested cuts disagree on the bounded records"
    )
    data = same(banks[0])
    return dict(
        release="20261203-electric-seams-v1",
        manifests={
            k: r["manifest_sha256"] for k, r in zip((3000, 7904), banks, strict=True)
        },
        archive=data,
        replay=chronology(data),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--wide", action="store_true")
    args = cli.parse_args()
    out = json.dumps(result(args.archive, args.wide), indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(
            out
            == (
                HERE / ("wide-readings.json" if args.wide else "readings.json")
            ).read_text(),
            "Changed source survey",
        )
        print(
            "Verified archive clocks and mouths, source-preserving signals, two-ended timing and local direction rank."
        )
    else:
        print(out, end="")
