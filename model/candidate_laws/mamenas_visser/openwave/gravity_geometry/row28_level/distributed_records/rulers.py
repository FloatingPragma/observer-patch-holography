"""Infer the area price and acoustic ruler from correlated released cosmological samples."""

from bisect import bisect_left
import gzip
import hashlib
from itertools import accumulate
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEVEL = 202
PIXEL = 1.6309682414
FACES = 20 * 4**LEVEL
AREA_NATS = PIXEL / 4
TARGET = 3 * math.pi * 1e122 / (FACES * AREA_NATS)
C = 299792458
MPC = 3.0856775814913673e22
LP = 1.616255e-35
HVAC = C * (MPC / 1000) * math.sqrt(TARGET / 3) / (LP * 1e61)


def summary(pairs):
    ordered = sorted(pairs)
    cum = list(accumulate(w for _, w in ordered))
    mean = math.fsum(v * w for v, w in ordered) / cum[-1]
    sd = math.sqrt(math.fsum(w * (v - mean) ** 2 for v, w in ordered) / cum[-1])
    return {
        "mean": mean,
        "sd": sd,
        "central95": [
            ordered[bisect_left(cum, x * cum[-1])][0] for x in (0.025, 0.975)
        ],
        "upper95": ordered[bisect_left(cum, 0.95 * cum[-1])][0],
    }


def one(records, compact=False):
    x = summary([(row[2], row[0]) for row in records])
    out = {
        "rows": len(records),
        "weight": sum(row[0] for row in records),
        "vacuum_1e122_Planck_units": x,
        "level_minus_mean_SD": (TARGET - x["mean"]) / x["sd"],
        "level_lower_tail_weight": sum(row[0] for row in records if row[2] <= TARGET),
    }
    if not compact:
        for index, key in (
            (3, "required_nats_per_triangle"),
            (4, "rdrag_Mpc"),
            (5, "required_rdrag_at_fixed_shape_Mpc"),
            (6, "ruler_ratio"),
            (7, "mnu_eV"),
        ):
            out[key] = summary([(row[index], row[0]) for row in records])
    return out


def evaluate(amounts):
    provenance = json.loads((HERE / "sky-source.json").read_bytes())
    answer = {}
    for name, prior in (
        ("base", "value: 0.06"),
        ("base_mnu", "min: 0.0\n"),
        ("base_mnu059", "min: 0.059\n"),
    ):
        spec = (
            (HERE / (name + ".yaml"))
            .read_text()
            .split("  mnu:\n")[1]
            .split("\n  nnu:")[0]
        )
        if prior not in spec:
            raise ValueError("Misidentified mass prior")
        raw = gzip.decompress((HERE / (name + ".txt.gz")).read_bytes())
        if (
            hashlib.sha256(raw).hexdigest()
            != provenance["projections"][name]["raw_sha256"]
        ):
            raise ValueError("Projection changed")
        lines = raw.decode().splitlines()
        if lines[0] != "# chain weight H0 omegal rdrag mnu":
            raise ValueError("Unexpected column order")
        banks = {c: [] for c in range(1, 5)}
        for line in lines[1:]:
            c, w, h, om, rd, mass = map(float, line.split())
            if c not in banks or not w.is_integer() or w <= 0 or min(h, om, rd) <= 0:
                raise ValueError("Invalid observation")
            x = 3 * om * (h * 1000 / MPC * (LP * 1e61) / C) ** 2
            ratio = math.sqrt(x / TARGET)
            required = AREA_NATS * TARGET / x
            banks[c].append((int(w), h, x, required, rd, rd * ratio, ratio, mass))
        rows = [row for bank in banks.values() for row in bank]
        all_rows = one(rows)
        lo, hi = all_rows["required_nats_per_triangle"]["central95"]
        all_rows["durations_in_area_interval"] = [
            int(k) for k, amount in amounts.items() if lo <= amount <= hi
        ]
        answer[name] = {
            "all": all_rows,
            "per_chain": {k: one(v, True) for k, v in banks.items()},
            "drop_first_quarter_each": one(
                [r for bank in banks.values() for r in bank[len(bank) // 4 :]], True
            ),
        }
    return {
        "screen_nats_per_triangle": AREA_NATS,
        "level202_vacuum_in_1e122_Planck_units": TARGET,
        "level202_H_vac_km_per_s_per_Mpc": HVAC,
        "branches": answer,
    }
