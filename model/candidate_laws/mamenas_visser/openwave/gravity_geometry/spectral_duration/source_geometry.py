"""Separate timed and geometric redshifts under an independent common stretch."""

import argparse
import json
import numpy as np
from common_stretch import MULTIPLIER, native, summary
from predict import (
    HERE,
    USB,
    archive_json,
    board_material,
    clock_stream,
    digest,
    gains,
    hand,
    record,
)


def environmental(level):
    cfg = archive_json("protocol.json")
    files = json.loads((USB / "manifest.json").read_text())["files"]
    gates, sectors, stocks, neighbors, hashes = board_material(level, cfg, files)
    a = np.repeat(np.arange(len(gates)), 3)
    return material_readings(
        gates,
        sectors,
        stocks,
        a,
        neighbors[:, 0],
        np.arange(len(a)) % 3,
        np.arange(len(gates)),
        hashes,
    )


def material_readings(gates, sectors, stocks, a, b, slots, cell_ids, hashes):
    first, cl = clock_stream(gates, sectors, stocks)
    _, cd = clock_stream(gates, sectors, stocks, exclude=first)
    p = gates[a, slots] & 15
    q = gates[a, slots] >> 4
    live = (cl[a] > 0) & (cl[b] > 0) & (cd[a] > 0) & (cd[b] > 0)
    lines = np.ones((2, len(p)))
    duration = np.ones_like(lines)
    visible = live.copy()
    for sector in (0, 1):
        gamma = np.array([hand(i, sector)["gamma"] for i in range(12)])
        lam = np.array([hand(i, sector)["lam"] for i in range(12)])
        np.testing.assert_allclose(gamma, gamma[0], rtol=0, atol=1e-13)

        def readings(addr, ports):
            u = 1 / (1 + 2 * cl[addr] * (1 - np.exp(1j * gamma[ports])))
            return np.angle(u), np.log1p(2 * cd[addr] * (1 - lam[ports]))

        wa, ka = readings(a, p)
        wb, kb = readings(b, q)
        lines[sector, live] = wb[live] / wa[live]
        duration[sector, live] = kb[live] / ka[live]
        adequate = np.zeros_like(live)
        for src, dest in set(zip(p.tolist(), q.tolist())):
            for f in (False, True):
                if gains(int(src), int(dest), f, sector, False).min() / 2 >= 0.01:
                    adequate |= (p == src) & (q == dest) & ((a < b) == f)
        visible &= adequate
    addresses = dict(
        cell=cell_ids[a[visible]],
        peer=cell_ids[b[visible]],
        slot=slots[visible],
        emission_line_rate=cl[a[visible]],
        reference_line_rate=cl[b[visible]],
        emission_duration_rate=cd[a[visible]],
        reference_duration_rate=cd[b[visible]],
    )
    return (
        lines[:, visible],
        duration[:, visible] / lines[:, visible],
        hashes,
        len(a),
        addresses,
    )


def report(level, variant, band):
    lines, clock_Q, hashes, total, addresses = (
        native if variant == "same emitter" else environmental
    )(level)
    geometry_Q = 1 / lines
    if variant == "same emitter":
        # The sign theorem makes one strictly sub-unity value incompatible with
        # the other. Suppress only floating equality at identical rates.
        assert not ((geometry_Q < 1 - 1e-10) & (clock_Q < 1 - 1e-10)).any()
    observed = MULTIPLIER * lines - 1
    near = (observed >= 0.95) & (observed <= 1.05)
    both = near.all(axis=0)
    log_diff = np.abs(np.log(lines[0] / lines[1]))
    entry = dict(
        level=level,
        variant=variant,
        board_sha256=hashes,
        total=total,
        visible_and_running=lines.shape[1],
        both_lines_near_one=int(both.sum()),
        clock_Q_on_each_near_window=[
            summary(row[sel]) for row, sel in zip(clock_Q, near, strict=True)
        ],
        geometric_Q_on_each_near_window=[
            summary(row[sel]) for row, sel in zip(geometry_Q, near, strict=True)
        ],
    )
    if band is None:
        return entry
    lo, hi = [(1 + observed) ** (b - 1) for b in band]
    geo = near & (geometry_Q >= lo) & (geometry_Q <= hi)
    clock = near & (clock_Q >= lo) & (clock_Q <= hi)
    joint = geo & clock
    entry.update(
        per_line_clock_only=clock.sum(axis=1).tolist(),
        per_line_geometric=geo.sum(axis=1).tolist(),
        per_line_both=joint.sum(axis=1).tolist(),
        both_lines_geometric=int(geo.all(axis=0).sum()),
    )
    duration = clock_Q * lines
    common = []
    selections = []
    for sector in (0, 1):
        q = duration[sector] / lines
        sel = (geo & (q >= lo) & (q <= hi)).all(axis=0)
        selections.append(sel)
        ids = np.flatnonzero(sel)
        matches = [
            dict(
                cell=int(addresses["cell"][i]),
                peer=int(addresses["peer"][i]),
                slot=int(addresses["slot"][i]),
                intrinsic_duration=float(duration[sector, i]),
                geometric_Q=geometry_Q[:, i].tolist(),
                clock_Q=q[:, i].tolist(),
                log_line_disagreement=float(log_diff[i]),
            )
            for i in ids[:1]
        ]
        common.append(
            dict(
                duration_triplet=sector,
                all_requirements=int(sel.sum()),
                line_disagreement_log=summary(log_diff[sel]),
                first_example=matches,
            )
        )
    entry["one_transient_both_lines"] = common
    entry["both_transient_choices_simultaneously"] = int(
        (selections[0] & selections[1]).sum()
    )
    return entry


def run(use_sky):
    band = None
    if use_sky:
        sky = HERE.parent / "row28_level" / "observer_comparisons" / "cmb-reweight.json"
        band = json.loads(sky.read_text())[
            "level_conditioned_by_HLambda_kernel_km_s_Mpc"
        ]["0.025"]["BAO_and_full_CMB"]["interval_95"]
    rows = [
        report(level, model, band)
        for level in (2, 6)
        for model in ("same emitter", "separate source environments")
    ]
    output = dict(
        protocol_sha256=digest(HERE / "GEOMETRY_CHECK.md"),
        common_scale_factor_stretch=MULTIPLIER,
        populations=rows,
    )
    if use_sky:
        base = HERE / "geometric-native.json"
        output.update(native_sha256=digest(base), sky_sha256=digest(sky), band=band)
        for old, new in zip(
            json.loads(base.read_text())["populations"], rows, strict=True
        ):
            assert old["both_lines_near_one"] == new["both_lines_near_one"]
        ex = json.loads((HERE / "selected-offset.json").read_text())
        output["post_selected_same_emitter_geometry_Q"] = [
            1 / v for v in ex["setup"]["line_scales"]
        ]
        output["post_selected_same_emitter_duration"] = [
            x * y
            for x, y in zip(ex["setup"]["line_scales"], ex["setup"]["Q"], strict=True)
        ]
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--sky", action="store_true")
    opt = cli.parse_args()
    record(
        "geometric-sky.json" if opt.sky else "geometric-native.json",
        run(opt.sky),
        opt.write,
    )
    print(
        "Verified the native timed and geometric ratios"
        + (" against the independent cosmological interval." if opt.sky else ".")
    )
