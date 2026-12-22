"""Certify the entire stationary reference family's maximum mass on finite carriers."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import log
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAP = Q(14, 5)
BINS = 4096


def gap_floor(density):
    return Q(5, 4) + 64 * max(0, 1 - 1 / (4 * density)) if density else Q(5, 4)


def mean_gap_ceiling(density):
    return Q(27, 8) + Q(1365, 8) * density


def exp_lower(z):
    term = total = Q(1)
    for i in range(1, 21):
        term = term * z / i
        total += term
    return total


def cell_certificate(carrier):
    edges = {tuple(e) for e in carrier["edges"]}
    assert len(edges) == 30 and all(a < b for a, b in edges)
    faces = {tuple(f) for f in carrier["faces"]}
    assert len(faces) == 20 and all(list(f) == sorted(f) for f in faces)
    assert Counter(v for f in faces for v in f) == {v: 5 for v in range(12)}
    assert Counter(e for f in faces for e in combinations(f, 2)) == {
        e: 2 for e in edges
    }
    min_bonds = [30] * 13
    for mask in range(4096):
        bonds = sum(((mask >> a) & (mask >> b) & 1) for a, b in edges)
        n = mask.bit_count()
        min_bonds[n] = min(min_bonds[n], bonds)
    assert max(n for n, b in enumerate(min_bonds) if b == 0) == 3
    assert all(count >= n - 3 for n, count in enumerate(min_bonds))
    for n, e, ext in carrier["federations"]:
        assert 8 * e == 21 * n and 8 * ext == n and n % 12 == 0
    return dict(
        local_masks=4096,
        minimum_bonds_at_local_load=min_bonds,
        independence_number=3,
        one_double_kinetic_upper="19/4",
        cell_face_incidence=[5, 2],
    )


def uniform_budget():
    # For x in [lo,hi], h <= true gap per load and u >= true mean gap per load.
    # exp(z) > its positive rational Taylor sum. No rounded log enters the proof.
    margins = []
    enclosures = []
    for i in range(BINS // 2):
        lo, hi = Q(i, BINS), Q(i + 1, BINS)
        h = gap_floor(lo)
        u = mean_gap_ceiling(hi)
        assert h <= u
        exponent = 1 + (CAP * Q(455, 4) - 198) / u
        margin = exp_lower(exponent) - u / h
        assert margin > 0, (i, float(margin))
        margins.append(margin)
        enclosures.append((198 + float(u) * (log(float(u / h)) - 1)) / 113.75)
    worst = max(range(len(enclosures)), key=enclosures.__getitem__)
    return dict(
        density_partitions=len(margins),
        cell_width=f"1/{BINS}",
        exp_terms=21,
        worst_numeric_bin=[str(Q(worst, BINS)), str(Q(worst + 1, BINS))],
        largest_numeric_enclosure=enclosures[worst],
        certified_ceiling=str(CAP),
        smallest_taylor_margin=float(min(margins)),
    )


def lens_test(lens, table):
    row = lens["row"]
    read = row["v_stat_syst_kms"]
    if table is not None:
        raw = table.read_bytes()
        assert sha256(raw).hexdigest() == lens["table_sha256"]
        lines = [s.split() for s in raw.decode().splitlines()]
        (line,) = [
            s
            for s in lines
            if len(s) == 14 and s[:2] == ["All", str(row["radius_kpc"])]
        ]
        assert list(map(float, line[2:])) == [v for triple in read for v in triple]
    out = {}
    for name, sigma in (
        ("two_stat_plus_systematic", 2),
        ("simultaneous_four_normal_95", 2.2414027276),
    ):
        rows = []
        for (v, stat, syst), mass in zip(read, lens["log_mass_upper"], strict=True):
            v2 = max(0, v * v - 2 * v * (sigma * stat + syst))
            lower = (row["radius_kpc"] / 1000) * v2 / lens["G"]
            baryons = 2 * 10**mass
            req = lower / (baryons * float(Q(1001, 999)))
            assert 0.75 * req > float(CAP)
            rows.append(
                dict(
                    total_over_doubled_baryons=req,
                    required_over_reference_cap=req / float(CAP),
                    after_25_percent_lensing_reduction=0.75 * req / float(CAP),
                )
            )
        out[name] = rows
    return dict(
        radius_kpc=row["radius_kpc"],
        input_table_sha256=lens["table_sha256"],
        optical_mass_allowance="1001/999",
        cases=out,
    )


def run(table=None):
    record = json.loads((HERE / "reference.json").read_bytes())
    return dict(
        cell=cell_certificate(record["carrier"]),
        uniform=uniform_budget(),
        lensing=lens_test(record["lens_input"], table),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument(
        "--table",
        type=Path,
        help="Verify against the original machine-readable Mistele et al. Table 1",
    )
    args = p.parse_args()
    if args.table is None:
        original = HERE.parent / "data" / "flow_lens_table.txt"
        if original.is_file():
            args.table = original
    result = run(args.table)
    path = HERE / "lens_bound.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(path.read_bytes())
    print(result["uniform"])
    for case, rows in result["lensing"]["cases"].items():
        print(case, [round(r["required_over_reference_cap"], 4) for r in rows])
