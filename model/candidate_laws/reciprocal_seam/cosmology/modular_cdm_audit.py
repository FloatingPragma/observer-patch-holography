"""Replay two fixed cold-transfer controls and check exact matter-era degeneracies."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular


HERE = Path(__file__).resolve().parent
CODE = HERE.parents[3] / "code" / "cosmology"


def read(path):
    return json.loads(path.read_text())


def mode_equations():
    """Use exact coefficients of the powers a, a^(-3/2), 1, a^(-1/2)."""
    powers = (Fraction(1), Fraction(-3, 2), Fraction(0), Fraction(-1, 2))
    b = Fraction(2237, 14237)  # declared matter-era example, no late massive-neutrino matter

    def solution(tot, tot_vel, diff, diff_vel):
        mass = ((3*tot + 2*tot_vel)/5, 2*(tot-tot_vel)/5, 0, 0)
        displacement = (0, 0, diff+2*diff_vel, -2*diff_vel)
        baryon = tuple(m + (1-b)*d for m, d in zip(mass, displacement, strict=True))
        dark = tuple(m - b*d for m, d in zip(mass, displacement, strict=True))
        for i, p in enumerate(powers):
            joint = b*baryon[i] + (1-b)*dark[i]
            assert joint == mass[i] and baryon[i]-dark[i] == displacement[i]
            assert (p*p+p/2)*baryon[i] == (p*p+p/2)*dark[i] == Fraction(3, 2)*joint
        pwr_at_4 = (4, Fraction(1, 8), 1, Fraction(1, 2))

        def observe(values):
            return [str(sum(values)), str(sum(c*p for c, p in zip(values, powers, strict=True))),
                    str(sum(c*v for c, v in zip(values, pwr_at_4, strict=True)))]

        return {"baryon": observe(baryon), "dark": observe(dark), "gravitation_total": observe(mass)}

    # All solutions below are scaled by an arbitrarily small common contrast.
    a = solution(Fraction(1), 0, 0, 0)
    c = solution(Fraction(0), 0, 1/(1-b), 0)
    d = solution(Fraction(1), 0, 1/(1-b), 0)
    assert a["baryon"][:2] == c["baryon"][:2] == ["1", "0"]
    assert a["baryon"][-1] == "49/20" and c["baryon"][-1] == "1"
    assert a["gravitation_total"] == d["gravitation_total"] and a["baryon"] != d["baryon"]
    return {"matter_era_flat_subhorizon_two_GR_dust_fluids": True,
            "coordinates": ["contrast_at_a1", "d_contrast_d_lna_at_a1", "contrast_at_a4"],
            "baryon_fraction": str(b), "adiabatic": a, "compensated": c,
            "equal_total_with_baryon_relative_offset": d,
            "units": "All amplitudes divided by the same small initial contrast scale."}


def paid_mixtures():
    """Verify the imported exact linear inventory identity, not a cosmological rate."""
    result = read(CODE / "paid_trail_bao" / "mixture.json")
    paid = list(map(Fraction, result["native_paid"]))
    extra = Fraction(result["upper_inventory_minus_paid"])
    reserve = list(map(lambda n: Fraction(n, 202), (476, 1088, 2176)))
    assert all(c-q == extra for q, c in zip(paid, reserve, strict=True))
    arms = ((0, 1, 0), (Fraction(272, 425), 0, Fraction(153, 425)))
    verified = []
    for arm in arms:
        assert sum(arm) == 1 and min(arm) >= 0
        q = sum(w*x for w, x in zip(arm, paid, strict=True))
        withheld = sum(w*x for w, x in zip(arm, reserve, strict=True))
        var = sum(w*(x-q)**2 for w, x in zip(arm, paid, strict=True))
        assert q == paid[1] and withheld == q+extra
        verified.append({"baryon_weights": list(map(str, arm)), "same_total_ratio": str(q),
                         "same_inventory_cap": str(withheld), "unequal_ratio_variance": str(var)})
    assert verified[0]["unequal_ratio_variance"] != verified[1]["unequal_ratio_variance"]
    return {"law": "Commissioned Interval Echo paid trail comparison, not Reciprocal Seam.",
            "paid_ratios": list(map(str, paid)), "generous_upper_inventory_ratios": list(map(str, reserve)),
            "equal_mean_examples": verified}


def sky_check():
    from cosmology.cold_acoustic_polarization.boltzmann import compute
    import camb

    folder = CODE / "cold_acoustic_polarization"
    repository = read(folder / "results.json")
    assert camb.__version__ == repository["CAMB"] == "1.6.6"
    model = repository["models"]["0.02237"]
    arrays = folder / "plik_lite.npz"
    with np.load(arrays, allow_pickle=False) as raw:
        lo, hi = 30 + raw["bin_start"], 30 + raw["bin_end"]
        selected = np.flatnonzero((lo >= 100) & (hi <= 1500))
        n = len(selected)
        all_idx = np.concatenate([selected+j for j in (0, 215, 414)])
        tlo, thi = lo[selected], hi[selected]
        weights = raw["weight"]
        data = raw["observation"][all_idx, 1]
        full_cov = np.zeros((613, 613))
        full_cov[np.tril_indices(613)] = raw["lower_triangle"]
    cov = (full_cov + np.tril(full_cov, -1).T)[np.ix_(all_idx, all_idx)]
    full_chol = cholesky(cov, lower=True)
    planck_tt = CODE / "cold_dilution" / "native_boundary"
    tt_stored = read(planck_tt / "results.json")
    tt_table = planck_tt / "planck_tt.dat"
    assert sha256(tt_table.read_bytes()).hexdigest() == tt_stored["planck_tt"]["sha256"]
    measured = np.loadtxt(tt_table, usecols=(0, 1))
    exact_bins = [float(measured[measured[:, 0] == ell, 1].item())
                  for ell in tt_stored["measured"]["measured_peak_ell"]]
    assert exact_bins == tt_stored["measured"]["measured_peaks"]
    value = exact_bins[2]/exact_bins[1]
    assert np.isclose(value, tt_stored["measured"]["third_over_second"], rtol=1e-14)
    scores = {}
    for label in ("zero", "standard_control"):
        case = model[label]
        theory, equal = compute(0.02237, case["ratio"])
        assert np.isclose(equal, case["z_equality"], rtol=1e-6)
        fit = case["amplitude_scale_tilt"]
        amplitude, shape, tilt = fit["temperature_calibration"]
        full = []
        for index in range(3):
            for bottom, top in zip(tlo, thi, strict=True):
                ell = np.arange(bottom, top+1)
                dl = np.interp(ell/shape, np.arange(len(theory)), theory[:, index])
                cl = amplitude*dl*2*np.pi*(ell/500)**tilt/(ell*(ell+1))
                full.append(float(np.dot(weights[ell-30], cl)))
        # The lower Cholesky factor starts with TT. The squared remaining
        # coordinates are the conditional likelihood by Gaussian factorization.
        t, p = np.split(solve_triangular(full_chol, data-full, lower=True), [n])
        checks = {"TT": float(t @ t), "conditional_P": float(p @ p)}
        assert all(np.isclose(y, fit["scores"][k], rtol=3e-5) for k, y in checks.items())
        scores[label] = {"literal_cold_to_baryon_input": case["ratio"],
                         "calculated_equality_z": round(equal, 8),
                         "TT_and_conditioned_polarization_scores": {k: round(y, 5) for k, y in checks.items()}}
    return {"separate_TT_peak_comparison": {
                "planck_PR3_measured_effective_bins_third_to_second": value,
                "ordinary_cold_control": tt_stored["variants"]["ordinary_cold_control"]["third_over_second"],
                "one_layer_perfect_delivery": tt_stored["variants"]["maximal_one_layer"]["third_over_second"],
                "zero": tt_stored["variants"]["zero"]["third_over_second"]},
            "nominal_conditional_TE_EE_scores_by_model": {
                k: case["amplitude_scale_tilt"]["scores"]["conditional_P"] for k, case in model.items()},
            "independent_temperature_fit_fixed_score_replays": scores,
            "polarization_bands": 2*n, "archived_planck_table_sha256": sha256(tt_table.read_bytes()).hexdigest(),
            "plik_lite_sha256": sha256(arrays.read_bytes()).hexdigest()}


def fixed_shape_growth():
    from scipy.integrate import solve_ivp

    source = read(CODE / "level202_screen" / "runtime" / "level202_bao.json")
    cases = source["fixed_cases_H0_and_matter"]
    _, omega = cases["OPH_conditional"]
    assert cases["Planck_flat_LCDM"][1] == omega
    z = 0.07  # Effective redshift of the separately named DESI consensus entry.
    sigma_8 = source["Planck_sigma8_input"]

    def equation(t, y):
        fraction = omega/(omega+(1-omega)*np.exp(3*t))
        return [y[1], 1.5*fraction*y[0]-(2.-1.5*fraction)*y[1]]

    ivp = solve_ivp(equation, (-12, 0), (np.exp(-12), np.exp(-12)), rtol=1e-10, atol=1e-14,
                    dense_output=True)
    assert ivp.success
    d, slope = ivp.sol(-np.log1p(z))
    normalized = d/ivp.y[0, -1]
    reading = sigma_8*slope/ivp.y[0, -1]
    return {"construction": "Shared flat GR dust+constant vacuum ODE and supplied sigma8, no native stress.",
            "mass_fraction": omega, "redshift": z, "supplied_sigma8": sigma_8,
            "D_over_D_today": round(float(normalized), 9), "f": round(float(slope/d), 9),
            "f_sigma8": round(float(reading), 9), "DESI_reading": source["DESI_consensus_at_z_0p07"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "modular-cdm-audit.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    value = {"same_background_growth_family": mode_equations(), "fixed_shared_growth": fixed_shape_growth(),
             "standard_transfer_controls": sky_check(), "native_paid_mixture_identity": paid_mixtures()}
    result = json.dumps(value, allow_nan=False, indent=2)+"\n"
    if args.verify:
        assert args.output.read_text() == result
    else:
        args.output.write_text(result)
