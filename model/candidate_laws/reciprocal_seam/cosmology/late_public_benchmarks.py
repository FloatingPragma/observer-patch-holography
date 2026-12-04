"""Thermal and abundance benchmarks with public sources and explicit model premises."""
import argparse
from hashlib import sha256
import json
from math import asinh, pi, sqrt
from pathlib import Path

HERE=Path(__file__).resolve().parent
MPC_M = 3.0856775814913673e22
KB = 1.380649e-23
HBAR = 6.62607015e-34/(2*pi)
C = 299792458
G = 6.67430e-11
YEAR = 31557600


def assemble():
    p=HERE/"early_universe.json"
    native=HERE/"predictions.json"
    r=json.loads(p.read_text())
    src=json.loads(native.read_text())
    params=r["flat_lcdm_inputs"]
    T0=r["observed_cmb_mean_temperature_K"]["value"]
    h0=params["h"]*100
    omega_m=params["omega_total_matter"]/params["h"]**2
    omega_r=params["omega_total_matter"]/(1+params["redshift_equality"])/params["h"]**2
    omega_l=1-omega_m-omega_r
    h_l=h0*sqrt(omega_l)
    # This numerical input is already associated with the conditional OPH horizon in the model receipt.
    oph_h=src["physical_branches"]["H_lambda_km_s_Mpc"]

    def horizon(rate):
        H=1000*rate/MPC_M
        T=HBAR*H/(2*pi*KB)
        S=pi*C**5/(HBAR*G*H**2)
        # Both late branches use the same Planck dust share for this illustration.
        # Neglect present radiation, small already and falling faster than matter.
        f=sqrt((1-omega_m)/omega_m)
        a=T0/T
        crossing=(2/(3*H))*(asinh(f*a**1.5)-asinh(f))/(1e9*YEAR)
        return {"asymptotic_H_km_s_Mpc":rate,"horizon_detector_temperature_kelvin":T,
                "horizon_entropy_in_kB":S,
                "projected_Gyr_from_today_until_CMB_temperature_matches_horizon_response":crossing}
    rows=[
        {"record":"Local CMB blackbody","z":0,"measurement_kelvin":T0,
         "error":r["observed_cmb_mean_temperature_K"]["quoted_error"],"source":"https://arxiv.org/abs/0911.1955"},
        {"record":"Molecular excitation in PKS 1830−211","z":0.88582,"measurement_kelvin":5.08,"error":0.10,
         "source":"https://arxiv.org/abs/1212.5456"},
        {"record":"Water absorption in HFLS3","z":6.34,"quoted_interval_kelvin":[16.4,30.2],
         "source":"https://www.nature.com/articles/s41586-021-04294-5"},
    ]
    for row in rows:
        row["calculated_blackbody_kelvin_with_measured_T0"] = T0 * (1+row["z"])
    thermal_ratio=KB*T0/(HBAR*C)
    return {
        "source_receipt_sha256": {q.name:sha256(q.read_bytes()).hexdigest() for q in (p,native)},
        "background_temperature":rows,
        "photon_entropy_density_in_kB_per_cm3_inferred_from_blackbody":4*pi**2/45*thermal_ratio**3/1e6,
        "photon_number_density_per_cm3_inferred_from_blackbody":2*1.202056903159594/pi**2*thermal_ratio**3/1e6,
        "temperature_scope": "Measured local normalization, with standard collisionless redshift of an existing blackbody. "
                             "A calibrated OPH branch satisfying the same transport assumes the same redshift relation. "
                             "This neither derives a blackbody nor assigns a temperature to the archived material.",
        "future": {"flat_lcdm_planck_normalized":horizon(h_l), "conditional_oph_screen_horizon":horizon(oph_h),
                   "omega_m_both":omega_m,
                   "scope": "Constant positive vacuum continued indefinitely and a calibrated branch, with a comoving local proper clock and adiabatic CMB free flow. "
                            "Horizon detector temperature is distinct from remaining CMB photons. The crossover is not a date of heat death. "
                            "The two estimates share Planck calibration inputs. No future quantity is directly measured.",
                   "public_expansion": "https://arxiv.org/abs/2503.14738",
                   "horizon_theory":"https://journals.aps.org/prd/abstract/10.1103/PhysRevD.15.2738"},
        "abundances": {"light_nuclei_measurements":r["observed_primordial_abundances"],
                        "planck_anchored_standard_nuclear_model":r["planck_bbn_reference"],
                        "helium_bbn_reference_matched_to_aver_2026":{"value":0.2467,"error":0.0002,
                            "source":"https://arxiv.org/html/2601.22238v1#S7.SS4"},
                        "standard_relic_neutrino_radiation_neff":3.044,
                        "planck_plus_bao_effective_relativistic_density":{"value":2.99,"error":0.17},
                        "cold_dark_matter_mass_density_over_baryon_density_in_planck_reference":params["omega_cdm"]/params["omega_baryons"],
                        "nu_theory":"https://arxiv.org/abs/2008.01074","nu_fit":"https://arxiv.org/abs/1807.06209",
                        "scope":"Neff measures radiation energy, not a neutrino particle count. CDM to baryon is a density ratio, not a measured dark particle number."}
    }


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--output",type=Path,default=HERE/"late-public-benchmarks.json")
    arg.add_argument("--verify",action="store_true")
    a=arg.parse_args()
    out=json.dumps(assemble(),indent=2,allow_nan=False)+"\n"
    if a.verify:
        if a.output.read_text()!=out:
            raise ValueError("Public benchmark receipt differs")
    else:
        a.output.write_text(out)
