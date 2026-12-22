"""Close separate supply and bath books on archived comparison-register words."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from ....observer_atlas.smart_batch.records import digest
from ..controller_record_custody import __main__ as custody
from ..controller_word_refresh import __main__ as words
from ..native_refresh_work import __main__ as original
from ..ranged_strain_work import __main__ as fixture

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
MODEL = Path(original.formation.__file__).parent
GROUPS = np.array(
    [[(byte & 0x55).bit_count(), (byte & 0xAA).bit_count()] for byte in range(256)]
)
TAPES = (2696021, 2696033)
BIT_GAPS = (1 / 16, 3 / 32)


def ledger(raw, copy):
    """Book the load, both possible sinks and every residual by gap class."""
    blanked = raw ^ copy
    raised = ~raw & copy
    lowered = raw & copy
    load, debit, release, residual = (GROUPS[v] for v in (raw, raised, lowered, blanked))
    net_recover = load + debit - release
    net_dump = load + debit
    np.testing.assert_array_equal(net_recover, residual)
    np.testing.assert_array_equal(net_dump - release, residual)
    n = int(raw.size)
    return {
        "words": n,
        "blank_after_refresh": int(np.count_nonzero(blanked == 0)),
        "first_load_bits": load.reshape(-1, 2).sum(axis=0).tolist(),
        "rewrite_bits_bought": debit.reshape(-1, 2).sum(axis=0).tolist(),
        "lowered_bits": release.reshape(-1, 2).sum(axis=0).tolist(),
        "residual_bits": residual.reshape(-1, 2).sum(axis=0).tolist(),
        "returned_net_work_rungs": net_recover.reshape(-1, 2).sum(axis=0).tolist(),
        "dumped_net_work_rungs": net_dump.reshape(-1, 2).sum(axis=0).tolist(),
        "dumped_bath_rungs": release.reshape(-1, 2).sum(axis=0).tolist(),
    }


def level_13(config, capture):
    captures = (([], []), ([], []))
    seen = set()
    for a in custody.usb_addresses():
        for k in range(3):
            b, t = original.formation.peer(config, 13, a, k)
            key = tuple(sorted((a, b)))
            if key in seen:
                continue
            seen.add(key)
            for j, (start, end) in enumerate(captures, 1):
                start.append(bytes.fromhex(capture[str(a)][j])[k])
                end.append(bytes.fromhex(capture[str(b)][j])[t])
    result = {}
    for sweep, (start, end) in enumerate(captures, 1):
        left = np.array(start, dtype=np.uint8)
        right = np.array(end, dtype=np.uint8)
        np.testing.assert_array_equal(left & 15, right & 15)
        result[f"four_bit_sweep{sweep}"] = ledger(left & 15, right & 15)
        result[f"incorrectly_including_local_clicks_{sweep}"] = ledger(left, right)
    return result


def private_book(raw):
    frequencies = np.bincount(raw.ravel(), minlength=256)
    totals = GROUPS.sum(axis=1)
    count_intervals = []
    for n in range(9):
        occupied = GROUPS[totals == n]
        numerators = occupied @ np.array([2, 3])  # Unstrained units of 1/32.
        count_intervals.append([int(numerators.min()), int(numerators.max())])
    count_intervals = np.array(count_intervals)
    widths = np.diff(count_intervals, axis=1)[:, 0]
    same_word_energies = GROUPS @ np.array([2, 3])
    assert all(
        lo <= energy <= hi
        for energy, (lo, hi) in zip(same_word_energies, count_intervals[totals], strict=True)
    )
    return {
        "words": int(raw.size),
        "byte_counts": frequencies.tolist(),
        "ambiguous_from_count": int(frequencies[widths[totals] > 0].sum()),
        "count_energy_intervals_in_32nds": count_intervals.tolist(),
        "mean_width_at_unit_shape": int(frequencies @ widths[totals]) / (32 * raw.size),
    }


def switch_gap_class(config, owners, banks, clicks, own, event):
    """Change just the first eligible cross-class pair of recorded positions."""
    sim = original.formation
    seam, raw = event["seam"], event["original_byte"]
    first = next(i for i in range(8) if raw & (1 << i))
    second = next(i for i in range(8) if i % 2 != first % 2 and not raw & (1 << i))
    variant = raw ^ (1 << first) ^ (1 << second)
    assert raw.bit_count() == variant.bit_count()
    public = sim.wide_draws(202)

    def draw(sweep, family, slot, addresses, num):
        numbers = public(sweep, family, slot, addresses, num)
        if (sweep, family, slot) == (0, sim.INTERNAL, seam):
            row = addresses.index(own)
            numbers[row, [first, second]] = numbers[row, [second, first]]
        return numbers

    ring = sim.build_slice(config, 202, own, custody.CORE_RADIUS + custody.SWEEPS,
                           sim.certified_gateways(config, 202))
    replay = sim.evolve(ring, 202, custody.CORE_RADIUS, custody.SWEEPS, draw)
    rows = [owners.index(a) for a in replay["owners"]]
    expected = banks[:custody.SWEEPS, rows].copy()
    expected[0, replay["owners"].index(own), seam] = variant
    np.testing.assert_array_equal(replay["sign_banks"], expected)
    np.testing.assert_array_equal(replay["click_words"], clicks[:custody.SWEEPS, rows])
    fixed = GROUPS[[raw, variant]]
    assert not np.array_equal(*fixed)
    return {
        "positions_equal_count": [first, second],
        "bytes": [raw, variant],
        "energy_by_gap_occupations": fixed.tolist(),
        "energies_in_32nds": (fixed @ [2, 3]).tolist(),
        "identical_later_observer_words": True,
    }


def wide_recovery(config):
    snapshot, owners, banks, clicks = custody.wide_recovery(config)
    indexes = {a: i for i, a in enumerate(owners)}
    links = []
    for i, a in enumerate(owners):
        for k in range(3):
            b, t = original.formation.peer(config, 202, a, k)
            if a < b and b in indexes:
                links.append((i, k, indexes[b], t))
    i, k, j, t = np.array(links).T
    left, right = banks[:, i, 30 + k], banks[:, j, 30 + t]
    assert len(links) == snapshot["reciprocal_enrolled_links"] == 576
    np.testing.assert_array_equal(left, right)
    paired = ledger(left, right)
    assert paired["blank_after_refresh"] == paired["words"] == 27_648
    delayed = ledger(left[1:], right[:-1])
    assert delayed["blank_after_refresh"] == snapshot["shifted_appointment_equal"]

    ctrl = custody.replay_selected_internal(config, owners, banks, clicks)
    history = json.loads(original.CENTER.read_bytes())["owners"][0]
    control = switch_gap_class(
        config, owners, banks, clicks, int(history["owner"]), ctrl["source_appointment"]
    )
    center = np.array([row["sign_banks"] for row in history["history"]], dtype=np.uint8)
    idx = indexes[int(history["owner"])]
    np.testing.assert_array_equal(center[:48], banks[:, idx])
    return (
        {"matched": paired, "previous_appointment": delayed},
        {
            "centre": private_book(center[:, :30]),
            "other_wide_owners": private_book(np.delete(banks[:, :, :30], idx, axis=1)),
            "original_internal_continuations": ctrl,
            "cross_class_same_count_continuation": control,
        },
    )


def measure_station(seed, load_counts, n):
    """Book independent ranges and both memory frequency standards."""
    rng = np.random.default_rng(seed)
    rates = (0.53, 0.71)
    standards, clocks = zip(*(fixture.phase_read(rng, r) for r in rates), strict=True)
    work_exposure = 14
    panels, stats = {}, {}
    for kind in ("dilation", "compensated"):
        for limit in fixture.STRENGTHS:
            for t in (-limit, limit):
                lengths = fixture.fixture(kind, t)
                geometry, volumes = fixture.book_fixture(rng, lengths, rates, clocks)
                gap_counts, bands = zip(
                    *(fixture.phase_read(rng, work_exposure * g * lengths[0]) for g in BIT_GAPS),
                    strict=True,
                )
                gaps = [band / work_exposure for band in bands]
                deposited = sum(gap * (m / n) for gap, m in zip(gaps, load_counts, strict=True))
                panels[f"{kind}/{t:+g}"] = {
                    "geometry": geometry,
                    "gap_counts": gap_counts,
                    "gap_intervals": [g.pair() for g in gaps],
                    "write_work_per_word": deposited.pair(),
                    "net_work_credit_reset": [0, 0],
                    "net_work_dump_reset": deposited.pair(),
                    "bath_heat_dump_reset": deposited.pair(),
                    "bath_heat_credit_reset": [0, 0],
                }
                stats[kind, t] = deposited, volumes
    contrasts = {}
    for kind in ("dilation", "compensated"):
        for limit in fixture.STRENGTHS:
            low, v0 = stats[kind, -limit]
            high, v1 = stats[kind, limit]
            dw = high - low
            dv = [b - a for a, b in zip(v0, v1, strict=True)]
            assert dw.low > 0
            if kind == "dilation":
                assert all(v.low > 0 for v in dv)
                pressure = [(-dw / v).pair() for v in dv]
            else:
                assert all(v.covers(0) for v in dv)
                pressure = None
            contrasts[f"{kind}/{limit:g}"] = {
                "volume_change": [b.pair() for b in dv],
                "dump_net_work_change": dw.pair(),
                "recover_net_work_change": [0, 0],
                "dump_pressure_secants": pressure,
            }
    return {"seed": seed, "ruler_standards": standards, "arms": panels, "contrasts": contrasts}


def acquire(usb, stored_capture):
    conf = original.formation.read_protocol(original.PROTOCOL)
    legacy = custody.usb_capture(conf, usb) if usb else stored_capture
    links, private = wide_recovery(conf)
    witness = links["matched"]
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "controller_sources": {
            "python_sha256": digest(Path(original.formation.__file__)),
            "cpu_sha256": digest(MODEL / "lss202_cpu/kernel.cpp"),
            "level202_wide_sha256": digest(words.WIDE),
            "level202_centre_sha256": digest(original.CENTER),
        },
        "sphere_excerpts": legacy,
        "level13": level_13(conf, legacy),
        "level202": links,
        "private_work_compatibility": private,
        "ranging_fixture_sha256": digest(fixture.RECEIPT),
        "clocked_reset_work": [
            measure_station(seed, witness["first_load_bits"], witness["words"]) for seed in TAPES
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", type=Path)
    opts = parser.parse_args()
    if not opts.archive and not OUT.exists():
        parser.error("Initial enrollment needs the registered formation archive")
    old = gzip.decompress(OUT.read_bytes()) if OUT.exists() else None
    stored = None if opts.archive else json.loads(old)["sphere_excerpts"]
    result = acquire(opts.archive, stored)
    raw = (json.dumps(result, separators=(",", ":"), sort_keys=True) + "\n").encode()
    if opts.write:
        OUT.write_bytes(gzip.compress(raw, mtime=0))
    elif raw != old:
        raise SystemExit("Refresh-cycle receipt differs")
    print("Verified archived register reuse, work/heat balances, and separately clocked strain.")


if __name__ == "__main__":
    main()
