"""Predict both inertia measurements from the standing waves and launch meters."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TWO = run_path(str(HERE / "read.py"))
C = TWO["C"]
MODES = HERE.parents[7] / "energy_closure/free_modes"
WAVE = run_path(str(MODES / "phase_drift/read.py"))
product, ratio, minus, band = (TWO[k] for k in ("product", "ratio", "minus", "band"))


def wave_scale(level):
    narrow = WAVE["book"](MODES / "phase_drift/books.json.gz")[level]["free"]
    coarse = WAVE["book"](MODES / "books.json.gz")[level]["free"]
    values = WAVE["drift_samples"](coarse, WAVE["clocks"](narrow))
    shape = WAVE["OLD"]["kinetic_shape"]
    return ratio(minus(values[2], values[0]), minus(shape(96), shape(32)))


def forecast(hopping, launch, overflow, leak):
    assert launch[3] == 0
    C["boundary"](leak)
    coherence = band(F(launch[2], C["G"]), F(1, C["G"]))
    angle = [C["sine"](v / 16) for v in C["PI"]]
    dv = product(product(hopping, coherence), (angle[0][0] / 8, angle[1][1] / 8))
    dv = minus(dv, band(F(0), F(1, 10**9)))
    edge = band(F(overflow, 2**35), C["WRAP_ERR"])
    dp = minus(C["times"](2, C["PI"]), product(C["times"](32, C["PI"]), edge))
    return dv, ratio(dp, dv)


def main():
    archive = WAVE["book"](HERE / "books.json.gz")
    for level in ("4", "202"):
        hopping = wave_scale(level)
        # For the mounted dispersion E(k)=K(1-cos(kh)), h=1/16.
        m_band = ratio((F(256), F(256)), hopping)
        assert C["contains"](m_band, 1)
        print(f"Level {level} long-wave band inertia", TWO["show"](m_band, 10))
        bounds = []
        for mode in (1, 2):
            records = archive[level]
            launch = WAVE["clocks"](records[f"{mode}/launch"])
            full = WAVE["clocks"](records[f"{mode}/interior/512"])
            standard = WAVE["clocks"](records[f"{mode}/standard/512"])
            C["calibration"](standard, 512)
            dv, inertia = forecast(hopping, launch, full[11], full[12])
            # Only now open the positions and measured momentum jump for scoring.
            x = [band(F(z, 2**18), C["CODE"]) for z in full[:5]]
            observed_dv = minus(minus(x[4], x[2]), minus(x[2], x[0]))
            p = [band(F(z, 2**18), C["CODE"]) for z in full[7:9]]
            observed_m = ratio(minus(p[1], p[0]), observed_dv)
            assert observed_dv[0] <= dv[0] <= dv[1] <= observed_dv[1]
            assert observed_m[0] <= inertia[0] <= inertia[1] <= observed_m[1]
            bounds.append(inertia)
            print(
                f"Launch {mode} forecast velocity change and finite inertia",
                TWO["show"](dv, 8),
                TWO["show"](inertia, 8),
            )
        assert bounds[0][1] < bounds[1][0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
