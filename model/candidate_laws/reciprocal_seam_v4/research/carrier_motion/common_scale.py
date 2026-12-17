"""Test one proposed physical dictionary on the published Level 202 comparisons."""

import csv
import json

from flint import arb, ctx

from .registration import HERE, digest

ROOT = HERE.parents[1] / "openwave" / "rest_reference"
INPUT = ROOT / "mass_table.csv"
SIGN = ROOT / "sharp_return.json"


def evaluate(row, port):
    """Use three different comparisons, with the phase reference for the sign."""
    if int(row["return_holder"]) != port["holder"] or any(
        float(row[f"return_{k}"]) != port["rates"][k - 1] for k in [2, 4]
    ):
        raise ValueError("Different return record")
    e = arb("1.0002e-8")
    X = arb(row["return_2"], e)
    Y = arb(row["return_4"], e)
    p = 1 - X.sqrt()
    b = (((1 - p * p) ** 2 - Y) / (8 * p * (1 - p))).sqrt()
    c = p + b
    if row["pattern"] != "uniform":
        assert c > 1
        return None
    passed = (X + p * p - 2 * p * b) / 2
    other = (X + p * p + 2 * p * b) / 2
    signal = arb(str(port["phase_check"]), e)
    if not passed.overlaps(signal) or other.overlaps(signal):
        raise ValueError("Missing or wrong phase reference")
    assert 0 < c < 1
    I = (1 - c * c).sqrt() / p
    # Positive half beat from the held port frequencies, no gap fit.
    delta = arb(
        row["half_split_rad_per_sweep"], arb(row["half_split_tolerance"]) + arb("1e-12")
    )
    lo, hi = arb(row["spatial_kappa_lo"]), arb(row["spatial_kappa_hi"])
    k = arb((hi + lo) / 2, (hi - lo) / 2 + arb("1e-12"))
    # A free relativistic dispersion in the raw units needs common
    # speed and, if continued to the pole, Q=1 for every setting.
    return ((delta / I).sqrt(), k / (delta * I).sqrt())


def bounds(vals):
    return [min(float(x.lower()) for x in vals), max(float(x.upper()) for x in vals)]


def report():
    ref = json.loads(SIGN.read_bytes())
    keys = {(t["group"], t["entry"], t["key"]): t for t in ref["tests"]}
    with INPUT.open() as f:
        rows = list(csv.DictReader(f))
    assert len(keys) == len(rows) == 108
    ratios = []
    poles = {"strong": [], "weak": []}
    guides = {}
    seen = set()
    with ctx.workprec(160):
        for r in rows:
            assert r["mass_eV"] == r["mass_kg"] == ""
            assert (r["manifest_sha256"], r["packet_sha256"]) == (
                ref["manifest"],
                ref["packet"],
            )
            key = (int(r["group"]), int(r["entry"]), r["profile"])
            assert key not in seen
            seen.add(key)
            value = evaluate(r, keys[key])
            if value is None:
                continue
            tag = "strong" if int(r["f"]) in (-3, 0) else "weak"
            poles[tag].append(value[1])
            guides.setdefault(key[:2], {"strong": [], "weak": []})[tag].append(value[0])
        for g in guides.values():
            ratios.extend(a / b for a in g["strong"] for b in g["weak"])
        assert len(guides) == 9 and len(ratios) == 36
        assert all(x > 1 for x in ratios)
        assert all(x < 1 for x in poles["strong"]) and all(
            x.contains(1) for x in poles["weak"]
        )
        return {
            "source": {
                "release": "20261203-electric-seams-v1",
                "run": "level202-r13952",
                "seed": 2026120202,
                "manifest_sha256": ref["manifest"],
                "packet_sha256": ref["packet"],
                "input_sha256": {f.name: digest(f) for f in [INPUT, SIGN]},
            },
            "settings": len(rows),
            "empty_mass_assignments": len(rows),
            "controls_outside_uniform": len(rows) - sum(map(len, poles.values())),
            "guides": [list(k) for k in sorted(guides)],
            "comparisons": len(ratios),
            "speed_ratio": bounds(ratios),
            "Q": {k: bounds(v) for k, v in poles.items()},
            "scope": "Retrospective test of the raw common free square-root dispersion at fixed settings. No species identification or absolute mass calibration.",
        }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
