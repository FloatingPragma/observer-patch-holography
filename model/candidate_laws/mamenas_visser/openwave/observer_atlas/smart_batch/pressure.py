"""Measure the store-only work slope on matched uncompensated volume arms."""

import gzip
import json
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

from .records import counts, digest, radius

SHOTS = 2**43
SEEDS = (302601, 302603)


def acquire():
    gravity = Path(__file__).resolve().parents[2] / "gravity_geometry"
    bench_dir = gravity / "row26_stationarity" / "conditioned_stress"
    # This existing detector is a standalone replay whose imports are local.
    sys.path.insert(0, str(bench_dir))
    try:
        bench = import_module("transport")
        normalized = import_module("experiment").normalized
    finally:
        sys.path.remove(str(bench_dir))
    preparation = bench.REFERENCE / "records.json.gz"
    geometry_result = bench.REFERENCE / "results.json"
    clocks = bench_dir / "records.json.gz"
    raw = json.loads(gzip.decompress(preparation.read_bytes()))
    clock = json.loads(gzip.decompress(clocks.read_bytes()))
    volume = json.loads(geometry_result.read_text())
    assert clock["source_sha256"] == digest(preparation)
    matched = np.flatnonzero(bench.MATCH)

    source_arms = {("ordinary", 0), ("fixed_volume", -1 / 32), ("fair_sign", -1 / 32)}
    source_arms.update(("free_volume", a) for a in (-1 / 32, -1 / 64, 1 / 64, 1 / 32))
    geometry_rows = {(p["source"], p["a"]): p["volume"] for p in volume["contrasts"]}
    panels = [p for p in raw["panels"] if (p["source"], p["a"]) in source_arms]
    assert len(panels) == len(source_arms)
    tag_ids = [
        2 * ((np.arange(4096) >> i) & 1) + ((np.arange(4096) >> j) & 1)
        for i, j in bench.EDGES[matched]
    ]
    deposits = bench.DEPOSIT
    local = [
        [bench.probabilities(tuple(bench.EDGES[e]), s, "retained") for s in (0, 1)]
        for e in matched
    ]

    stations = []
    for seed, standard in zip(SEEDS, clock["stations"], strict=True):
        rng = np.random.default_rng(seed)
        scales = np.array(
            [[normalized(standard["standards"][e][s]) for s in (0, 1)] for e in matched]
        )
        gmax = float(scales.max())
        base = None
        rows = []
        for panel in panels:
            name, strength = panel["source"], panel["a"]
            retained = np.array(panel["retained"])
            n = int(retained.sum())
            offered, passed = (sum(panel[k]) for k in ("before", "ordinary"))
            assert 0 < n <= passed <= offered
            gates = [offered - passed, passed - n, n]
            g0, g1 = scales[:, [0, 0, 1, 1]], scales[:, [0, 1, 0, 1]]
            tables = []
            for labels, (clear, marked) in zip(tag_ids, local, strict=True):
                weights = np.bincount(labels, weights=retained, minlength=4) / n
                stocks = (clear, marked)
                p = np.array(
                    [
                        weight * np.outer(stocks[k // 2], stocks[k % 2])
                        for k, weight in enumerate(weights)
                    ]
                )
                tables.append(counts(rng, p, SHOTS))
            bank = np.array(tables)
            first = (bank * deposits[None, None, :, None]).sum(axis=(2, 3)) / SHOTS
            second = (bank * deposits[None, None, None, :]).sum(axis=(2, 3)) / SHOTS
            product = (bank * np.outer(deposits, deposits)).sum(axis=(2, 3)) / SHOTS
            gross = float(
                np.sum(first * g0.mean(axis=-1) + second * g1.mean(axis=-1)) / 6
            )
            row = {
                "source": name,
                "strength": strength,
                "original_start_gate_counts": gates,
                "joint": bank.tolist(),
                "store_work_per_retained_pair": gross,
                "store_work_per_original_start": gross * n / offered,
            }
            if base is None:
                assert name == "ordinary"
                base = first, second, product, n
            else:

                def difference(values, coefficients):
                    spans = np.sort(values[..., None] * coefficients, axis=-1)
                    return spans.sum(axis=(0, 1)) / 6

                df, ds, dp = [
                    x - y
                    for x, y in zip((first, second, product), base[:3], strict=True)
                ]
                samples = 2 * radius(SHOTS, alpha=0.005)
                source = radius(n, alpha=0.005) + radius(base[3], alpha=0.005)
                d_sum = difference(df, g0) + difference(ds, g1)
                d_sum += np.array([-1, 1]) * 16 * gmax * (samples + source)
                d_prod = difference(dp, g0 * g1)
                d_prod += np.array([-1, 1]) * 16 * gmax**2 * (samples + source)
                assert d_sum[0] <= 0 <= d_sum[1]
                row["store_sum_change_interval"] = d_sum.tolist()
                row["store_product_change_interval"] = d_prod.tolist()
                dv = geometry_rows[name, strength]
                row["clock_volume_change"] = dv
                if name == "free_volume":
                    assert np.prod(dv["interval"]) > 0
                    candidates = np.outer(-d_sum, 1 / np.array(dv["interval"]))
                    row["negative_store_slope_interval"] = [
                        float(candidates.min()),
                        float(candidates.max()),
                    ]
                    assert np.prod(d_prod) > 0
                if name == "fair_sign":
                    assert d_prod[0] <= 0 <= d_prod[1]
            rows.append(row)
        stations.append(
            {"seed": seed, "energy_unit_bands_by_seam": scales.tolist(), "arms": rows}
        )
    return {
        "source_sha256": digest(preparation),
        "geometry_sha256": digest(geometry_result),
        "clock_sha256": digest(clocks),
        "shots": SHOTS,
        "matched_seams": bench.EDGES[matched].tolist(),
        "local_event_order": bench.EVENTS,
        "stations": stations,
    }
