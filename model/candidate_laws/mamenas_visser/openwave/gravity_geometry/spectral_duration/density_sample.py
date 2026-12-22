"""Evaluate independently chosen slower-source populations on deep formation screens."""

import argparse
import hashlib
import json
import numpy as np
from predict import HERE, USB, active_stocks, archive_json, digest, peer, record
from source_geometry import environmental, material_readings


def byte_hash(array):
    return hashlib.sha256(array.tobytes()).hexdigest()


def sampled(level):
    cfg = archive_json("protocol.json")
    files = json.loads((USB / "manifest.json").read_text())["files"]
    scale = 4**level
    stratum = scale // 4
    block = 512
    rng = np.random.default_rng(202611290731 + level)
    cells = np.concatenate(
        [
            root * scale
            + j * stratum
            + block * rng.integers(stratum // block)
            + np.arange(block)
            for root in range(20)
            for j in range(4)
        ]
    )
    starts = np.repeat(cells, 3)
    slots = np.tile(np.arange(3), len(cells))
    ends, recip = np.array(
        [peer(cfg, level, int(a), int(s)) for a, s in zip(starts, slots, strict=True)]
    ).T
    ids = np.unique(np.r_[starts, ends])
    a = np.searchsorted(ids, starts)
    b = np.searchsorted(ids, ends)
    hashes = dict(
        sampled_addresses=byte_hash(ids.astype("<u8")),
        blocks=byte_hash(cells[::block].astype("<u8")),
    )

    def read(suffix, size):
        path = USB / f"L{level}.{suffix}"
        assert path.stat().st_size == files[path.name]["bytes"] == 20 * scale * size
        mm = np.memmap(path, dtype="u1", mode="r", shape=(20 * scale, size))
        data = np.array(mm[ids], copy=True)
        hashes[path.name] = dict(
            manifest_sha256=files[path.name]["sha256"], sampled_sha256=byte_hash(data)
        )
        return data

    gates = read("gates", 3)
    raw = read("internal", 9)
    forward = gates[a, slots]
    reverse = gates[b, recip]
    assert np.array_equal((forward >> 4) | ((forward & 15) << 4), reverse)
    sectors, stocks = active_stocks(raw)
    return material_readings(gates, sectors, stocks, a, b, slots, ids, hashes)


def describe(level, band):
    line, q, hashes, total, addr = (
        environmental(level) if level == 6 else sampled(level)
    )
    duration = line * q
    geo = 1 / line
    z = 2 * line - 1
    near = ((z >= 0.95) & (z <= 1.05)).all(axis=0)
    slower = addr["emission_line_rate"] < addr["reference_line_rate"] - 1e-10
    matched = (
        abs(addr["emission_duration_rate"] - addr["reference_duration_rate"]) < 1e-10
    )
    standard = (abs(duration - 1) < 1e-10).all(axis=0)

    def distrib(x):
        return np.quantile(x, [0.025, 0.5, 0.975]).tolist() if len(x) else None

    cohorts = {}
    for name, sel in (
        ("all", near),
        ("standard_transients", near & standard),
        ("slower_line_matched_duration_drives", near & slower & matched),
        ("slower_line_and_standard_transients", near & slower & matched & standard),
    ):
        d = dict(
            routes=int(sel.sum()),
            geom_Q=[distrib(u[sel]) for u in geo],
            timed_Q=[distrib(u[sel]) for u in q],
            fractional_line_disagreement=distrib(abs(line[0, sel] / line[1, sel] - 1)),
        )
        if band is not None:
            lo, hi = [(1 + z) ** (x - 1) for x in band]
            geometric = ((geo >= lo) & (geo <= hi)).all(axis=0)
            d["both_geometry_and_clock_counts"] = []
            for transient in duration:
                timed = transient / line
                both = geometric & ((timed >= lo) & (timed <= hi)).all(axis=0)
                d["both_geometry_and_clock_counts"].append(int((sel & both).sum()))
        cohorts[name] = d
    return dict(
        level=level,
        raw=hashes,
        directed_routes=total,
        admitted=line.shape[1],
        cohorts=cohorts,
    )


def run(use_sky):
    band = None
    if use_sky:
        src = HERE.parent / "row28_level" / "observer_comparisons" / "cmb-reweight.json"
        band = json.loads(src.read_text())[
            "level_conditioned_by_HLambda_kernel_km_s_Mpc"
        ]["0.025"]["BAO_and_full_CMB"]["interval_95"]
    data = dict(
        design_sha256=digest(HERE / "DENSITY_SAMPLE.md"),
        manifest_sha256=digest(USB / "manifest.json"),
        quantile_order=[0.025, 0.5, 0.975],
        populations=[describe(level, band) for level in (6, 12, 13)],
    )
    if use_sky:
        data.update(
            native_sha256=digest(HERE / "density-native.json"),
            sky_sha256=digest(src),
            b_95=band,
        )
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--sky", action="store_true")
    opt = cli.parse_args()
    record(
        "density-sky.json" if opt.sky else "density-native.json",
        run(opt.sky),
        opt.write,
    )
    print(
        "Verified the slower-source selection on the complete level-6 and held level-12 and level-13 samples."
    )
