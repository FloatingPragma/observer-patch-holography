"""Evaluate a geometric vacuum using constant-vacuum chains and conserved controls."""

from bisect import bisect_left
import gzip
import hashlib
from itertools import accumulate
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PIXEL = 1.6309682414
LP = 1.616255e-35
C = 299792458
MPC = 3.0856775814913673e22
TARGET = 3 * math.pi * 1e122 / (5 * PIXEL * 4**202)


def moments(pairs):
    total = sum(w for x, w in pairs)
    mean = math.fsum(x * w for x, w in pairs) / total
    sd = math.sqrt(math.fsum((x - mean) ** 2 * w for x, w in pairs) / total)
    return mean, sd


def describe(rows):
    pairs = sorted((x, w) for _, w, x, _, _ in rows)
    mean, sd = moments(pairs)
    cum = list(accumulate(w for x, w in pairs))
    c95 = [pairs[bisect_left(cum, f * cum[-1])][0] for f in (0.025, 0.975)]
    return {
        "rows": len(rows),
        "weight": cum[-1],
        "mean": mean,
        "sd": sd,
        "central_95": c95,
        "offset_in_posterior_sd": (TARGET - mean) / sd,
        "tail_rows": sum(x <= TARGET for x, w in pairs),
        "tail_weight": sum(w for x, w in pairs if x <= TARGET),
        "H0_mean_sd": list(moments([(h, w) for _, w, x, h, k in rows])),
        "Omega_K_mean_sd": list(moments([(k, w) for _, w, x, h, k in rows])),
    }


def measure(file, key, source):
    raw = gzip.decompress(file.read_bytes())
    if hashlib.sha256(raw).hexdigest() != source["uncompressed_sha256"][key]:
        raise ValueError("Unknown astronomical projection")
    lines = raw.decode().splitlines()
    curved = key == "base_omegak"
    columns = ["#", "chain", "weight", "H0", "omegal"] + (["omk"] if curved else [])
    if lines[0].split() != columns:
        raise ValueError("Astronomical column mapping differs")
    banks = {k: [] for k in range(1, 5)}
    for line in lines[1:]:
        idx, weight, h0, vac, *extra = map(float, line.split())
        if not (
            idx in banks and weight.is_integer() and weight > 0 and h0 > 0 and vac > 0
        ):
            raise ValueError("Invalid weighted sample")
        x = 3 * vac * (h0 * 1000 / MPC * (LP * 1e61) / C) ** 2
        banks[idx].append((idx, int(weight), x, h0, extra[0] if curved else 0.0))
    return {
        "all": describe([v for bank in banks.values() for v in bank]),
        "per_chain": {str(k): describe(bank) for k, bank in banks.items()},
        "drop_first_quarter_each": describe(
            [v for bank in banks.values() for v in bank[len(bank) // 4 :]]
        ),
    }


def continuation(baseline, screen):
    surplus = baseline - screen
    if surplus <= 0:
        raise ValueError(
            "These positive-energy continuations require a smaller screen vacuum"
        )

    def density_pressure(u):
        if u <= 0:
            return surplus, -surplus, 0.0
        density = surplus / (1 + u * u)
        derivative = -2 * surplus * u / (1 + u * u) ** 2
        pressure = -density - derivative / 3
        return density, pressure, derivative

    # u = log(a), a = 1 at the receiver. The extra sector is homogeneous
    # and has zero perturbations on the common observed history.
    epochs = {}
    for u in (-7, -1, -0.1, 0, 0.1, 0.5, 1, 2, 10):
        rho, p, slope = density_pressure(u)
        if (
            abs(slope + 3 * (rho + p)) > 1e-15
            or not -1.0000000001 <= p / rho <= -0.6666666666
        ):
            raise ValueError(
                "Stress violates the specified work relation or energy bounds"
            )
        epochs[str(u)] = {
            "total_effective_vacuum_density": screen + rho,
            "w_extra": p / rho,
        }
    if any(
        abs(epochs[str(u)]["total_effective_vacuum_density"] - baseline) > 1e-14
        for u in (-7, -1, -0.1, 0)
    ):
        raise ValueError("Histories no longer agree on the observed interval")
    return {
        "units": "1e122 times the equivalent Lambda times l_P squared",
        "positive_residual_if_assigned": surplus,
        "residual_fraction_of_mean": surplus / baseline,
        "observed_vacuum_active_density_in_residual_units": -2,
        "future_limits": [baseline, screen],
        "examples_log_a": epochs,
    }


def evaluate():
    source = json.loads((HERE / "desi-source.json").read_text())
    flat = measure(HERE.parent / "bao-cmb-columns.txt.gz", "base", source)
    curved = measure(HERE / "curvature.txt.gz", "base_omegak", source)
    h, _ = curved["all"]["H0_mean_sd"]
    k, sk = curved["all"]["Omega_K_mean_sd"]
    # DESI DR2 paper II Table 5 uses a posterior summary convention of its own.
    if (
        abs(h - 68.50) > 0.04
        or abs(1000 * k - 2.3) > 0.15
        or abs(1000 * sk - 1.1) > 0.15
    ):
        raise ValueError("Independent comparison with DESI Table 5 failed")
    return {
        "level202": TARGET,
        "flat": flat,
        "curved": curved,
        "continuations": continuation(flat["all"]["mean"], TARGET),
    }
