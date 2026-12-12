"""Test material sensitivity in a Level 202 population selected by a matched electric zero."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
MOUNT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
    / RUN
    / "material"
)
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
TABLE = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
PORTS = (4, 8)
ALPHA = 0.05


def check(ok, message):
    if not np.all(ok):
        raise ValueError(message)


def checked(path, digest):
    h = sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 22):
            h.update(chunk)
    check(h.hexdigest() == digest, f"Wrong digest for {path.name}")


def probabilities():
    # Table layout in coupled/make_tables.py. The charge-changing blades
    # lose their interference once the terminal comparison traces out the link.
    table = gzip.decompress((LAW / "coupled/tables.bin.gz").read_bytes())
    check(sha256(table).hexdigest() == TABLE, "Wrong calibration")
    offset = 8 + 20736 + 3600 + 60 + 120 + 1440
    p = np.frombuffer(table, "<f8", count=120 * 157 * 24 * 2, offset=offset).reshape(
        120, 157, 24, 2
    )
    p = p.copy()
    p[:, :, 22:, :] = 0.5
    return p


def calibration():
    corrected = probabilities()[30:32, 1:25, :, 1]
    check(np.abs(corrected[0] - corrected[1]) < 5e-12, "Chart calibration mismatch")
    delta = corrected[0, ::2] - corrected[0, 1::2]
    peaks = np.argwhere(np.abs(delta) >= np.max(np.abs(delta)) - 5e-12)
    check(peaks.tolist() == [[p, 2] for p in PORTS], "Wrong control settings")
    return delta


def load(directory):
    manifest = directory / "manifest.json"
    if not manifest.exists():
        manifest = directory.parent / "manifest.json"
    checked(manifest, MANIFEST)
    run = json.loads(manifest.read_bytes())
    check((run["release"], run["run"]) == (RELEASE, RUN), "Incorrect acquisition")
    for name, key in [
        ("coupled_run.cpp", "native_kernel_sha256"),
        ("electric_run.cpp", "electric_kernel_sha256"),
    ]:
        checked(LAW / "coupled" / name, run[key])
    n = run["owners"]
    hashes = {}

    def verify(name):
        ref = run["files"][f"{RUN}/material/{name}"]
        path = directory / name
        check(path.stat().st_size == ref["bytes"], "Wrong file length")
        checked(path, ref["sha256"])
        hashes[name] = ref["sha256"]
        return path

    def array(name, typ, width=1):
        path = verify(name)
        return np.memmap(
            path, dtype=typ, mode="r", shape=n if width == 1 else (n, width)
        )

    geometry = json.loads(verify("geometry.json").read_bytes())
    electric = json.loads(verify("electric-summary.json").read_bytes())
    check(
        electric["shot"] == 0 and electric["seed"] == run["seed"],
        "Wrong electric preparation",
    )
    check(
        json.loads(verify("boundary.json").read_bytes())["core_certified"],
        "Uncertified core",
    )
    data = (
        array("core-mask.u8", "u1"),
        array("rows.u8", "u1", 48),
        array("neighbors.u32", "<u4", 3),
        array("reverse.u8", "u1", 3),
        array("electric.i8", "i1", 8),
        array("keys.u64", "<u8"),
    )
    check(np.count_nonzero(data[0]) == run["reporting_owners"], "Wrong observer count")
    return data, hashes, geometry["address_base"]


def require_copy(raw, corrected, copy):
    check(
        (raw <= 1) & (corrected <= 1) & (copy == 8 + 2 * raw + corrected),
        "Receiver copy disagrees",
    )


def tally(core, rows, peers, back, field, keys):
    counts = Counter()
    witnesses = {}
    panel = np.zeros((12, 2, 24, 2), dtype=np.int64)
    used = np.zeros(len(core), dtype=bool)
    for i in range(0, len(core), 2**19):
        r = rows[i : i + 2**19]
        a = (
            np.flatnonzero(
                (core[i : i + len(r)] == 1)
                & (r[:, 22] == 1)
                & (r[:, 2] == 1)
                & (r[:, 29] >= 1)
                & (r[:, 29] <= 24)
            )
            + i
        )
        counts["held_signed_core_issuers"] += len(a)
        s = rows[a, 23]
        check(s < 3, "Invalid booking slot")
        b = peers[a, s]
        check(b < len(core), "Unknown recipient")
        keep = core[b] == 1
        counts["receiver_outside"] += int((~keep).sum())
        counts["receiver_not_prepared_single_in_core"] += int(
            (keep & (rows[b, 2] != 1)).sum()
        )
        a = a[keep & (rows[b, 2] == 1)]
        s = rows[a, 23]
        b, t = peers[a, s], back[a, s]
        check(t < 3, "Bad peer slot")
        check(
            (peers[b, t] == a) & (back[b, t] == s) & (a != b), "Nonreciprocal booking"
        )
        for x, u in ((a, s), (b, t)):
            check(
                np.all(rows[x, :4] == [1, 1, 1, 255], axis=1)
                & (rows[x, 47] == 1)
                & (rows[x, 4 + u] == 5)
                & np.all((rows[x, 4:7] >> 4) != 1, axis=1),
                "Wrong stock or primary receipt",
            )
            check(
                (field[x, 7] == u)
                & (field[x, u] == 0)
                & (field[x, 4] == 0)
                & (field[x, 5] == field[x, 6])
                & np.isin(field[x, 6], [-3, 0, 1]),
                "Missing quiet or inverse observation",
            )
        check(
            (field[a, 3] == -field[b, 3]) & (field[a, 3] == field[b, 6] - field[a, 6]),
            "Wrong electric comparison",
        )
        keep = field[a, 3] == 0
        counts["two_prepared_nonzero_idle_transfer"] += int((~keep).sum())
        a, s, b, t = a[keep], s[keep], b[keep], t[keep]
        if not len(a):
            continue
        ends = np.r_[a, b]
        check(
            not np.any(used[ends]) and len(np.unique(ends)) == len(ends),
            "Repeated participant",
        )
        used[ends] = True
        chart, trial, blade = rows[a, 24], rows[a, 29], rows[a, 30]
        check(np.isin(chart, [30, 31]) & (blade < 24), "Unknown material setting")
        copy = rows[b, 37 + t]
        require_copy(rows[a, 31], rows[a, 32], copy)
        counts["matched_zero_pairs"] += len(a)
        for c in (30, 31):
            counts[f"chart_{c}"] += int((chart == c).sum())
        for q in (-3, 0, 1):
            counts[f"equal_charge_{q}"] += int((field[a, 6] == q).sum())
        # Count each booking once using the recipient copy. Material columns
        # 31 and 32 belong to separate arms. Only 32 enters the contrast.
        port, sign = (trial - 1) // 2, (trial - 1) % 2
        np.add.at(panel[..., 0], (port, sign, blade), 1)
        np.add.at(panel[..., 1], (port, sign, blade), copy & 1)
        for p in PORTS:
            for j in (0, 1):
                label = f"port_{p}_{'plus' if j == 0 else 'minus'}"
                if label in witnesses:
                    continue
                matches = np.flatnonzero((port == p) & (blade == 2) & (sign == j))
                if len(matches):
                    k = matches[0]
                    witnesses[label] = dict(
                        zip(
                            (
                                "issuer_offset",
                                "issuer_slot",
                                "receiver_offset",
                                "receiver_slot",
                                "chart",
                                "trial",
                                "blade",
                                "matched_charge_thirds",
                                "raw",
                                "corrected",
                                "receiver_copy",
                            ),
                            map(
                                int,
                                (
                                    keys[a[k]],
                                    s[k],
                                    keys[b[k]],
                                    t[k],
                                    chart[k],
                                    trial[k],
                                    blade[k],
                                    field[a[k], 6],
                                    rows[a[k], 31],
                                    rows[a[k], 32],
                                    copy[k],
                                ),
                            ),
                        )
                    )
    check(
        len(witnesses) == 4
        and int(panel[..., 0].sum()) == counts["matched_zero_pairs"],
        "Incomplete comparison",
    )
    check(
        counts["held_signed_core_issuers"]
        == sum(
            counts[k]
            for k in [
                "receiver_outside",
                "receiver_not_prepared_single_in_core",
                "two_prepared_nonzero_idle_transfer",
                "matched_zero_pairs",
            ]
        ),
        "Unaccounted signed trial",
    )
    first = next(iter(witnesses.values()))
    try:
        require_copy(first["raw"], first["corrected"], first["receiver_copy"] ^ 1)
    except ValueError:
        pass
    else:
        raise ValueError("A flipped receiver sign passed")
    return dict(counts), witnesses, panel


def compare(panel, calibrated):
    m = calibrated.size
    check(np.all(panel[..., 0] > 0), "Missing setting")
    rows = []
    for p, b in np.ndindex(calibrated.shape):
        (n, a), (k, c) = panel[p, :, b].tolist()
        d = a / n - c / k
        w = sqrt(0.5 * (1 / n + 1 / k) * log(2 * m / ALPHA))
        rows.append(
            [
                p,
                b,
                n,
                a,
                k,
                c,
                round(d, 10),
                round(w, 10),
                round(float(calibrated[p, b]), 10),
            ]
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path, default=MOUNT)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    delta = calibration()
    arrays, hashes, base = load(args.material)
    totals, examples, panel = tally(*arrays)
    contrasts = compare(panel, delta)
    result = dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=MANIFEST,
        material_sha256=hashes,
        calibration_sha256=TABLE,
        shot=0,
        address_base=base,
        counts=totals,
        first_by_native_offset=examples,
        flipped_copy_rejected=True,
        family_confidence=1 - ALPHA,
        comparisons=len(contrasts),
        columns=[
            "port",
            "analyzer",
            "positive_trials",
            "positive_plus",
            "negative_trials",
            "negative_plus",
            "corrected_contrast",
            "simultaneous_half_width",
            "calibrated_contrast",
        ],
    )
    # One line per cell keeps all the counts readable in an ordinary diff.
    out = (
        json.dumps(result, indent=2)[:-2]
        + ',\n  "panel": [\n    '
        + ",\n    ".join(map(json.dumps, contrasts))
        + "\n  ]\n}\n"
    )
    dest = HERE / "signed.json"
    if args.verify:
        check(out == dest.read_text(), "Receipt differs")
    else:
        dest.write_text(out)
    print(totals)
    for r in contrasts:
        if r[0] in PORTS and r[1] in (2, 22, 23):
            print(r)
    print(
        "Resolved",
        sum(abs(r[6]) > r[7] for r in contrasts),
        "blind resolved",
        sum(abs(r[6]) > r[7] for r in contrasts if r[1] >= 22),
        "outside calibration",
        sum(abs(r[6] - r[8]) > r[7] for r in contrasts),
    )


if __name__ == "__main__":
    main()
