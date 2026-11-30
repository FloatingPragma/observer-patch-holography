"""Replay the conditioned source's vetoes, work pointers and two range clocks."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..conditioned_stress.control_work import SOURCE, STORES, calibrate, source_bench


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
DESIGN = "859304148044e5bc5a88b1fa77d97772801bb255fed0b39ee73c7e14c5179bf5"
STARTS = 2**36
RANGES = 2**44
CALIBRATION = 2**27
STATIONS = (262743, 262747)
STOP_WORDS = ((1, 3, 5), (0, 2, 4))
STRAINS = (1 / 64, 1 / 32)
FAILURE = 0.005
FAMILY_LOG = log(2 * 32768 / FAILURE)
RADIUS = sqrt(FAMILY_LOG / (2 * STARTS))


def observed_flags(bench):
    veto = bench.HERALD * (1 - bench.MATCH_SIGN)
    words = np.arange(1, 64)
    bit = (words[:, None] >> np.arange(6)) & 1
    refused = np.where(bit[:, None, :], veto[None, :, :], (1 - veto)[None, :, :])
    return np.prod(refused, axis=-1).mean(axis=1)


def flags(bench, panel, veto):
    strength = [panel["a"], panel["b"]]
    law = [(int(mask), float(v)) for mask, v in enumerate(veto, 1)]
    retained = np.zeros_like(bench.P0)
    passed = bench.ORDINARY_GATE / len(bench.P0)
    matched = np.flatnonzero(bench.MATCH)
    crossing = np.flatnonzero(~bench.MATCH)
    selection = panel["source"] == "fair_sign"
    for group, (setting, edges, offset) in enumerate(
        zip(strength, (matched, crossing), (bench.RHO, 0), strict=True)
    ):
        for e in edges:
            plus = 0.5 if selection else (7 + bench.PAIR[:, e]) / 12
            for y, p in ((1, plus), (-1, 1 - plus)):
                arrive = passed * p / (2 * len(edges))
                keep = arrive * (0.5 + setting * (6 * y - 1 - offset))
                retained += keep
                law.extend(
                    (
                        ([group, int(e), y, 0], float((arrive - keep).sum())),
                        ([group, int(e), y, 1], float(keep.sum())),
                    )
                )
    count = sum(panel["before"])
    np.testing.assert_allclose(
        retained, np.asarray(panel["retained"]) / count, atol=5e-7, rtol=0
    )
    np.testing.assert_allclose(
        veto.sum(), 1 - sum(panel["ordinary"]) / count, atol=2e-7, rtol=0
    )
    keys, probs = zip(*law, strict=True)
    np.testing.assert_allclose(sum(probs), 1, atol=1e-13)
    # Check the source's independently sampled one-by-one commissioning bank.
    commission = panel["commissioning"]
    size = commission["starts"]
    radius = sqrt(FAMILY_LOG / (2 * size))
    assert abs(commission["clear_six"] / size - (1 - veto.sum())) < radius
    assert abs(commission["clear_both"] / size - retained.sum()) < radius
    mean_vetoes = sum(mask.bit_count() * p for mask, p in enumerate(veto, 1))
    assert abs(commission["ordinary_veto_bits"] / size - mean_vetoes) < 6 * radius
    expected_signs = [
        sum(p for e, p in law[63:] if e[0] == group and e[2] == sign)
        for group in range(2)
        for sign in (-1, 1)
    ]
    np.testing.assert_allclose(
        np.asarray(commission["intervention_signs"]) / size,
        expected_signs,
        atol=radius,
        rtol=0,
    )
    return list(keys), np.array(probs), retained / retained.sum()


def swap(state, i, j):
    changed = list(state)
    changed[i], changed[j] = changed[j], changed[i]
    return tuple(changed)


def work_readout(bank, flags, mode):
    # Three fixed registers are independently read at each flag, including
    # a veto or final refusal. Each flag has its own initial supply rung.
    assert all(
        swap(swap(x, i, j), i, j) == x and sum(swap(x, i, j)) == sum(x)
        for x in product((0, 1), repeat=3)
        for i, j in ((0, 1), (1, 2))
    )
    initial = (1, 0, 0)
    charged = swap(initial, 0, 1)
    reset = swap(charged, 0, 1) if mode == "recover" else swap(charged, 1, 2)
    assert charged[1] == 1 and reset[1] == 0
    n = int(bank @ flags)
    return dict(
        pointer_rungs_written=n * charged[1],
        pointer_rungs_after_reset=n * reset[1],
        final_supply_loss=n * (initial[0] - reset[0]),
        dump_rungs=n * reset[2],
    )


def menus(events):
    offered, retained, refused = [], [], []
    accepted = []
    for flag in events:
        if isinstance(flag, int):
            offered.append(flag.bit_count())
            retained.append(0)
            refused.append(0)
            accepted.append(0)
        else:
            group, _, sign, keeps = flag
            offered.append(int(sign == -1) + 1 - keeps)
            retained.append(int(group == 0 and sign == 1 and keeps == 1))
            refused.append(int(group == 0 and sign == 1 and keeps == 0))
            accepted.append(keeps)
    return dict(
        all_veto_negative_and_refusal=offered,
        matched_plus_retained=retained,
        matched_plus_refused=refused,
    ), np.asarray(accepted)


def held_work(panels, events, accept, weights, strength, gate_fraction, rho):
    pos, neg = panels[strength], panels[-strength]
    delta = pos - neg
    p = gate_fraction / 2
    both = p * (7 + rho) * (5 - rho) / 12
    coefficient = np.array(
        [0 if isinstance(e, int) or e[0] else e[2] * (2 * e[3] - 1) / 6 for e in events]
    )
    np.testing.assert_allclose(pos @ accept, p, atol=1e-14)
    np.testing.assert_allclose(neg @ accept, p, atol=1e-14)
    np.testing.assert_allclose(
        delta, (2 * strength * both) * coefficient, atol=1e-14, rtol=0
    )
    assert abs(delta @ weights["all_veto_negative_and_refusal"]) < 1e-14
    return delta / p


def ranges(bench, rng, source, laws, reads):
    shape = []
    for mask in STOP_WORDS:
        assert min(law[list(mask)].sum() for law in laws.values()) > 0.25
        measured = []
        for d, moments in enumerate(source):
            same = int(rng.binomial(RANGES, (1 + moments) / 2))
            bank = [
                bench.cycle_counts(rng, n, laws[d, eq], mask)
                for eq, n in enumerate((RANGES - same, same))
            ]
            for row in bank:
                reads.decode(row, mask)
            length = sum(row[1] for row in bank) / RANGES
            measured.append({"range": length, "cycle_counts": bank})
        shape.append(measured)
    return shape


def interval(z):
    return [float(z.lo), float(z.hi)]


def volumes(acquisitions, calibration, reads):
    radius = reads.tick_radius(RANGES)
    first, second = (
        [reads.estimate(v["range"], radius) for v in menu] for menu in calibration
    )
    scale = [a / b for a, b in zip(first, second, strict=True)]
    out = {}
    for a, menus in acquisitions.items():
        lengths = [[reads.estimate(v["range"], radius) for v in menu] for menu in menus]
        lengths[1] = [d * k for d, k in zip(lengths[1], scale, strict=True)]
        out[a] = [
            list(interval(reads.shape(reads.Jet(u), reads.Jet(v))[1].v))
            for u, v in lengths
        ]
    return out, [interval(x) for x in scale]


def difference(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def ratio_span(num, denom, maximum):
    return [
        max(0, num - maximum * RADIUS) / (denom + RADIUS),
        (num + maximum * RADIUS) / (denom - RADIUS),
    ]


def run():
    import sys
    import importlib

    sys.path.insert(0, str(SOURCE))
    try:
        bench = source_bench()
        reads = importlib.import_module("readouts")
    finally:
        sys.path.remove(str(SOURCE))
    if sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError(
            "Controller and volume protocol differs from the enrolled design"
        )
    raw = json.loads(gzip.decompress(bench.RAW.read_bytes()))
    geometry = json.loads((SOURCE / "results.json").read_text())
    store = json.loads(gzip.decompress(STORES.read_bytes()))["result"]
    assert store["source_sha256"] == sha256(bench.RAW.read_bytes()).hexdigest()
    assert (
        store["geometry_sha256"]
        == sha256((SOURCE / "results.json").read_bytes()).hexdigest()
    )
    source = {
        p["a"]: p for p in raw["panels"] if p["source"] in ("ordinary", "free_volume")
    }
    veto = observed_flags(bench)
    expected = {}
    moments = {}
    for a, panel in source.items():
        events, expected[a], word = flags(bench, panel, veto)
        moments[a] = [float(word @ x) for x in (bench.MATCHED, bench.CROSSING)]
    weight, accepted = menus(events)
    exact = {
        a: held_work(
            expected, events, accepted, weight, a, bench.ORDINARY_GATE.mean(), bench.RHO
        )
        for a in STRAINS
    }
    # A fair intervention sign may change admissions on original starts. On
    # veto-free emitted material it leaves the word law invariant.
    for panel in raw["panels"]:
        if panel["source"] == "fair_sign":
            _, _, word = flags(bench, panel, veto)
            np.testing.assert_allclose(word, bench.P0, rtol=0, atol=1e-15)

    laws, _, _ = bench.signs()
    archive_volume = {
        v["a"]: v["volume"]["interval"]
        for v in geometry["contrasts"]
        if v["source"] == "free_volume"
    }
    labs = []
    for seed, reference in zip(STATIONS, store["stations"], strict=True):
        work_rng, clock_rng, range_rng = map(
            np.random.default_rng, np.random.SeedSequence(seed).spawn(3)
        )
        clocks = calibrate(clock_rng, sqrt(FAMILY_LOG / (2 * CALIBRATION)))
        calibration = ranges(bench, range_rng, moments[0], laws, reads)
        acquisition = {
            a: ranges(bench, range_rng, moments[a], laws, reads) for a in source
        }
        chart_volume, scale = volumes(acquisition, calibration, reads)
        register = {a: work_rng.multinomial(STARTS, p) for a, p in expected.items()}
        work = {}
        for a, bank in register.items():
            np.testing.assert_allclose(bank / STARTS, expected[a], atol=RADIUS, rtol=0)
            n = int(bank @ accepted)
            assert abs(n / STARTS - expected[a] @ accepted) <= RADIUS
            work[a] = {}
            for name, levels in weight.items():
                payments = {
                    mode: work_readout(bank, levels, mode)
                    for mode in ("dump", "recover")
                }
                dumped = payments["dump"]["dump_rungs"]
                bound = ratio_span(dumped / STARTS, n / STARTS, max(levels))
                exact_mean = float(expected[a] @ levels / (expected[a] @ accepted))
                assert bound[0] <= exact_mean <= bound[1]
                work[a][name] = dict(
                    payments=payments, dump_rungs_per_emitted_interval=bound
                )
        store_bands = {
            v["strength"]: v["store_sum_change_interval"]
            for v in reference["arms"]
            if v["source"] == "free_volume"
        }
        slopes = []
        for a in STRAINS:
            dv = [
                difference(v, u)
                for v, u in zip(chart_volume[a], chart_volume[-a], strict=True)
            ]
            prior = difference(archive_volume[a], archive_volume[-a])
            assert max(prior[0], dv[0][0]) <= min(prior[1], dv[0][1])
            assert dv[0][0] > 0 > dv[1][1]
            dw = difference(store_bands[a], store_bands[-a])
            compared = {}
            for name, levels in weight.items():
                dump = difference(
                    *(work[t][name]["dump_rungs_per_emitted_interval"] for t in (a, -a))
                )
                assert dump[0] <= exact[a] @ levels <= dump[1]
                band = np.outer(dump, clocks["gap_interval"])
                total = [float(band.min()) + dw[0], float(band.max()) + dw[1]]
                compared[name] = [interval_slope(total, d) for d in dv]
            assert (
                compared["matched_plus_retained"][0][1]
                < 0
                < compared["matched_plus_refused"][0][0]
            )
            assert (
                compared["matched_plus_refused"][1][1]
                < 0
                < compared["matched_plus_retained"][1][0]
            )
            slopes.append(
                dict(
                    strength=a,
                    clock_volume_difference=dv,
                    store_difference=dw,
                    controller_contrast_for_resolved_store_sum=(
                        max(abs(x) for x in dw)
                        / (2 * a * (7 + bench.RHO) * (5 - bench.RHO) / 12)
                    ),
                    dump_work_slope=compared,
                    recover_work_slope=[interval_slope(dw, d) for d in dv],
                )
            )
        labs.append(
            dict(
                seed=seed,
                work_clock=clocks,
                range_reference=calibration,
                changed_range_scales=scale,
                ranges=[dict(strength=a, banks=c) for a, c in acquisition.items()],
                controller=[
                    dict(
                        strength=a,
                        flags=bank.tolist(),
                        emitted=int(bank @ accepted),
                        work=work[a],
                    )
                    for a, bank in register.items()
                ],
                slopes=slopes,
            )
        )
    inputs = (bench.RAW, SOURCE / "results.json", Path(bench.__file__), STORES)
    return dict(
        design_sha256=DESIGN,
        input_sha256={
            str(p.relative_to(HERE.parents[6])): sha256(p.read_bytes()).hexdigest()
            for p in inputs
        },
        starts=STARTS,
        ranging_starts=RANGES,
        event_order=events,
        stop_words=STOP_WORDS,
        work_flags=weight,
        stations=labs,
    )


def interval_slope(work, volume):
    band = np.outer(-np.asarray(work), 1 / np.asarray(volume))
    return [float(band.min()), float(band.max())]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(run(), sort_keys=True)
    output = (
        json.dumps(
            json.loads(raw, parse_float=lambda x: float(f"{float(x):.10g}")), indent=2
        )
        + "\n"
    )
    if args.write:
        RECEIPT.write_text(output)
    elif output != RECEIPT.read_text():
        raise ValueError(
            "Work-controller or range count differs from the deposited receipt"
        )
    print(
        "Verified full veto and reset readings, held work contrasts and opposite clock-volume slopes"
    )


if __name__ == "__main__":
    main()
