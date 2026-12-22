"""Census intrinsic offsets on two transitions under a supplied common time dilation."""

import argparse
import json
import numpy as np
from predict import (
    HERE,
    USB,
    archive_json,
    board_material,
    clock_stream,
    compare,
    digest,
    gains,
    hand,
    record,
)

MULTIPLIER = 2.0


def native(level):
    cfg = archive_json("protocol.json")
    files = json.loads((USB / "manifest.json").read_text())["files"]
    gate, sectors, stocks, neighbors, hashes = board_material(level, cfg, files)
    _, rates = clock_stream(gate, sectors, stocks)
    a = np.repeat(np.arange(len(gate)), 3)
    b = neighbors[:, 0]
    p = gate.ravel() & 15
    q = gate.ravel() >> 4
    live = (rates[a] > 0) & (rates[b] > 0)
    eligible = live.copy()
    N = len(p)
    lines = np.ones((2, N))
    ratios = np.ones((2, N))
    for sector in (0, 1):
        admitted = np.zeros(N, bool)
        for port in np.unique(p):
            subset = (p == port) & live
            h = hand(int(port), sector)
            s, Q, *_ = compare(h["gamma"], h["lam"], rates[a[subset]], rates[b[subset]])
            lines[sector, subset] = 1 + s
            ratios[sector, subset] = Q
            for target in np.unique(q[p == port]):
                for forward in (False, True):
                    route = (p == port) & (q == target) & ((a < b) == forward)
                    gain = (
                        gains(int(port), int(target), forward, sector, False).min() / 2
                    )
                    if gain >= 0.01:
                        admitted |= route
        eligible &= admitted
    addresses = dict(
        cell=a[eligible],
        peer=b[eligible],
        slot=np.flatnonzero(eligible) % 3,
        source_port=p[eligible],
        receiver_port=q[eligible],
        p_source=rates[a[eligible]],
        p_receiver=rates[b[eligible]],
    )
    return lines[:, eligible], ratios[:, eligible], hashes, N, addresses


def summary(arr):
    return np.quantile(arr, [0, 0.025, 0.5, 0.975, 1]).tolist() if arr.size else None


def observational_range(s, b_range):
    return [(1 + s) ** (b - 1) for b in b_range]


def report(level, sky=None):
    lines, ratios, hashes, total, addresses = native(level)
    observed = MULTIPLIER * lines - 1
    near = (observed >= 0.95) & (observed <= 1.05)
    mismatch = abs(np.log(lines[0] / lines[1]))
    recordset = []
    for j in (0, 1):
        m = near[j]
        recordset.append(
            dict(
                eligible_near_one=int(m.sum()),
                Q=summary(ratios[j, m]),
                below_unity=int(np.sum(m & (ratios[j] < 1 - 1e-10))),
            )
        )
    both = near.all(axis=0)
    out = dict(
        level=level,
        raw_sha256=hashes,
        total=total,
        both_clocks_and_both_transitions=len(mismatch),
        by_transition=recordset,
        both_near_one=int(both.sum()),
        log_line_disagreement=summary(mismatch[both]),
        both_near_and_equal_lines=int((both & (mismatch < 1e-10)).sum()),
    )
    if sky is not None:
        lo, hi = observational_range(observed, sky)
        agree = near & (ratios >= lo) & (ratios <= hi)
        # No one baseline factor can remove a mismatch between the two spectra.
        # A freely chosen factor for each route is weaker than the proposed test.
        # These wide independent boxes permit either line to be anywhere in the
        # near-one window, even when no identical common factor can realize both.
        box = [float((1 + s) ** (b - 1)) for s in (0.95, 1.05) for b in sky]
        relaxed = (ratios >= min(box)) & (ratios <= max(box))
        # Fix the SAME transient at the two stations when reading both lines.
        # The original two-material test paired each line with its own decay.
        same_duration = []
        for j in (0, 1):
            shared_Q = ratios[j] * lines[j] / lines
            joint = (near & (shared_Q >= lo) & (shared_Q <= hi)).all(axis=0)
            same_duration.append(
                dict(
                    duration_triplet=j,
                    number=int(joint.sum()),
                    log_line_disagreement=summary(mismatch[joint]),
                )
            )
        dual = agree.all(axis=0)

        def setup(i):
            row = {
                k: (float(v[i]) if k.startswith("p_") else int(v[i]))
                for k, v in addresses.items()
            }
            return dict(
                **row,
                line_scales=lines[:, i].tolist(),
                Q=ratios[:, i].tolist(),
                log_line_disagreement=float(mismatch[i]),
            )

        out["sky"] = dict(
            required_Q_envelope=[min(box), max(box)],
            per_line_count=[int(v.sum()) for v in agree],
            both_count=int(dual.sum()),
            both_conditional_paths=[setup(i) for i in np.flatnonzero(dual)],
            same_transient_both_lines=same_duration,
            with_fixed_common_stretch_log_line_mismatch_if_either_fits=summary(
                mismatch[agree.any(axis=0)]
            ),
            any_common_stretch_per_line_count=[int(v.sum()) for v in relaxed],
            any_common_stretch_both_Q_count=int(relaxed.all(axis=0).sum()),
            any_common_stretch_log_line_mismatch_if_either_Q_fits=summary(
                mismatch[relaxed.any(axis=0)]
            ),
        )
    return out


def run(with_sky):
    native_file = HERE / "common-stretch-native.json"
    params = None
    if with_sky:
        expected = json.loads(native_file.read_text())["populations"]
        path = (
            HERE.parent / "row28_level" / "observer_comparisons" / "cmb-reweight.json"
        )
        params = json.loads(path.read_text())[
            "level_conditioned_by_HLambda_kernel_km_s_Mpc"
        ]["0.025"]["BAO_and_full_CMB"]["interval_95"]
    rows = [report(level, params) for level in (2, 6)]
    out = dict(
        protocol_sha256=digest(HERE / "COMPOSITION.md"),
        supplied_common_stretch=MULTIPLIER,
        quantile_order=[0, 0.025, 0.5, 0.975, 1],
        populations=rows,
    )
    if with_sky:
        for source, comparison in zip(expected, rows, strict=True):
            for key in (
                "total",
                "both_clocks_and_both_transitions",
                "both_near_one",
                "both_near_and_equal_lines",
            ):
                assert source[key] == comparison[key]
        out.update(
            native_sha256=digest(native_file),
            sky_sha256=digest(path),
            exponent_interval=params,
        )
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--sky", action="store_true")
    opt = cli.parse_args()
    record(
        "common-stretch-sky.json" if opt.sky else "common-stretch-native.json",
        run(opt.sky),
        opt.write,
    )
    print(
        "Verified the common-dilation, two-transition census"
        + (" with the sky comparison." if opt.sky else ".")
    )
