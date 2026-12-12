"""Fixed, unfitted disk transfers to the two reductions of AGC 114905."""

import argparse
from hashlib import sha256
import json
from math import isclose, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
RINGS = HERE.parents[6] / "code/cosmology/rar_deep_regime/udg_transfer/rings.json"
PRICES = HERE.parent / "prices.json"
PINS = {
    "rings": "86e1973373db576b93c22694931b8de6b759a3cd438016869b84e72aea5729c7",
    "prices": "ff0bc4b4b4b5e2078df954b82d8a4154eb03ff17e4e9f96bcf787d515cf7fdb7",
}
C = 299792458
KPC = 3.0856775814913673e19
HORIZON = 1.616255e-35 * sqrt(20 * 4**202 * 1.6309682414 / (4 * pi))
CASES = {
    "mask_paired": ("mask", "paired", 14, 0.5),
    "stock_cold": ("inputs", "cold", 4, 1.0),
}


def read(path, key):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != PINS[key]:
        raise ValueError(f"Changed input {path.name}")
    return json.loads(raw)


def scales():
    # Recalculate the two scales without reading any ring.
    prior = read(PRICES, "prices")
    if not isclose(HORIZON, prior["radius_m"]):
        raise ValueError("Horizon mismatch")
    rows = {}
    for name, (record, stress, numerator, k) in CASES.items():
        spatial = 9 * log(7) * (numerator / 225) * C**2 / ((29 / 15) * HORIZON)
        orbit = k**2 * spatial
        declared = prior["comparisons"][record][stress]
        if not (
            isclose(declared["orbit_scale"], orbit)
            and isclose(declared["leading_spatial_scale"], spatial)
        ):
            raise ValueError("Scale mismatch")
        rows[name] = dict(orbit_factor=k, spatial_m_s2=spatial, orbit_m_s2=orbit)
    return rows


def limits(radius, bar, observed, width):
    # Positive additional squared speed. Inversion is monotone for bar > 0.
    hi = (observed + width) ** 2 - bar**2
    lo = max(0.0, max(observed - width, 0.0) ** 2 - bar**2)
    if hi < 0:
        raise ValueError("Even the unmodified baryonic curve exceeds this endpoint")
    return dict(
        lower_m_s2=(lo / bar) ** 2 / radius,
        upper_m_s2=(hi / bar) ** 2 / radius,
        upper_factor_times_deficit=2 * hi / (3 * C**2),
    )


def compare(panel, models, bar_key="baryonic_kms"):
    rows = []
    for ring in panel["rings"]:
        r = KPC * ring["radius_kpc"]
        b = 1000 * ring[bar_key]
        v = 1000 * ring["circular_kms"]
        e = 1000 * ring["plotted_error_kms"]
        if not (0 < b * b / r < 1.2e-11 and v > e > 0):
            raise ValueError("Ring outside the comparison domain")
        ceilings = [limits(r, b, v, j * e) for j in (1, 2)]
        row = dict(
            radius_kpc=r / KPC,
            observed_kms=v / 1000,
            width_kms=e / 1000,
            ordinary_kms=b / 1000,
            ordinary_widths=(b - v) / e,
            gbar_m_s2=b * b / r,
            limits=ceilings,
        )
        for name, model in models.items():
            k = model["orbit_factor"]
            excess = b * sqrt(model["orbit_m_s2"] * r)
            speed = sqrt(b * b + excess)
            row[name] = dict(
                speed_kms=speed / 1000,
                widths=(speed - v) / e,
                equivalent_deficit=2 * excess / (3 * k * C**2),
                upper_deficits=[c["upper_factor_times_deficit"] / k for c in ceilings],
            )
        rows.append(row)
    if len(rows) != 5:
        raise ValueError("Expected all five rings")
    bounds = []
    for j in (0, 1):
        lower, high = (
            [r["limits"][j][k] for r in rows] for k in ("lower_m_s2", "upper_m_s2")
        )
        bounds.append(
            dict(
                widths=j + 1,
                maximum_lower_m_s2=max(lower),
                minimum_upper_m_s2=min(high),
                compatible=max(lower) <= min(high),
                limiting_ring=1 + high.index(min(high)),
                upper_profile_fractions={
                    name: sqrt(min(high) / model["orbit_m_s2"])
                    for name, model in models.items()
                },
            )
        )
    return dict(rings=rows, bounds=bounds)


def clean(value):
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, list):
        return [clean(v) for v in value]
    if isinstance(value, float):
        return float(f"{value:.10g}")
    return value


def result():
    models = scales()
    data = read(RINGS, "rings")
    panels = data["panels"]
    return clean(
        dict(
            input_sha256=PINS,
            archive_sha256=data["source_sha256"],
            figure_sha256={k: v["source_sha256"] for k, v in panels.items()},
            horizon_m=HORIZON,
            models=models,
            widths_in_order=[1, 2],
            reductions={k: compare(p, models) for k, p in panels.items()},
            alternate_figure8_bounds=compare(
                panels["figure8"], models, "baryonic_from_second_curve_kms"
            )["bounds"],
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    text = json.dumps(result(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().verify:
        if text != (HERE / "resolved.json").read_text():
            raise SystemExit("Changed ring comparison")
        print(
            "Verified both input hashes, two scales and all five rings in both reductions."
        )
    else:
        print(text, end="")
