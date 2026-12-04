"""Separate the ordinary-matter inventory from the source of extra gravity."""
import argparse
from hashlib import sha256
import json
from math import pi
from pathlib import Path
import camb
import numpy as np
from . import late_sky_comparison as late

HERE=Path(__file__).resolve().parent
BBN={"omega_b":.02218,"sigma":.00055,"source":"https://arxiv.org/html/2503.14738v3#S4.SS1",
     "scope":"Primordial deuterium/helium, nuclear rates and CMB monopole temperature. No CMB anisotropy fit."}
G=6.67430e-11
MPC=3.0856775814913673e22
M_NUCLEON=1.67262192369e-27  # proton mass proxy
RHO100=3*(1e5/MPC)**2/(8*pi*G)


def spectra(registry, omega_c, lk):
    reference=registry["background"]
    params=camb.CAMBparams()
    helium=float(np.asarray(camb.bbn.get_predictor().Y_He(reference["ombh2"],0.0)).item())
    params.set_cosmology(**{**reference,"omch2":omega_c},YHe=helium)
    params.InitPower.set_params(As=registry["As"],ns=registry["control_ns"])
    params.set_for_lmax(registry["lmax"],lens_potential_accuracy=1)
    # Compare both at linear matter power for lensing. The nonlinear halo
    # fit is not validated in the zero-cold control.
    params.NonLinear=camb.model.NonLinear_none
    results=camb.get_results(params)
    model=results.get_total_cls(lmax=registry["lmax"],CMB_unit="muK")[:,[0,3,1]]
    scores, tt_fit=late.model(lk,model)
    return {"omega_c":omega_c,"camb_z_equality":float(results.z_eq), "scores":scores,
            "camb_z_recombination":float(results.get_derived_params()["zstar"])}, tt_fit


def run():
    for p,h in late.PINS.items():
        late.require(sha256(p.read_bytes()).hexdigest()==h, f"Different public inputs: {p}")
    ref=json.loads(late.PEAKS.read_text())
    early_p=HERE/"early_universe.json"
    early=json.loads(early_p.read_text())
    lk=late.public.Likelihood()
    omega_b, omega_c = (ref["background"][k] for k in ("ombh2","omch2"))
    full=early["flat_lcdm_inputs"]
    late.require(omega_b==full["omega_baryons"] and omega_c==full["omega_cdm"],"Different standard normalizations")
    original,d_standard=spectra(ref,omega_c,lk)
    control,d_control=spectra(ref,0,lk)
    n=lk.n
    ell=lk.eff
    f=ell*(ell+1)/(2*pi)
    z_star=full["redshift_last_scattering"]
    omega_r=full["omega_total_matter"]/(full["redshift_equality"]+1)
    rest=full["omega_total_matter"]-omega_b-omega_c
    # A simple background ledger with identical radiation normalization. For
    # this illustrative comparison only, retain the small effective residual.
    approximate_densities={}
    for name,cold in (("planck_reference",omega_c),("no_cold_control",0)):
        d=np.array([omega_r*(1+z_star),omega_b,cold,rest])
        approximate_densities[name]={
            "fraction_at_reference_redshift":dict(zip(("radiation","baryon","extra","other_effective_matter"),
                                                      (d/d.sum()).tolist(),strict=True)),
            "equality_redshift_approx":(omega_b+cold+rest)/omega_r-1}
    # independent manipulation check: the no-cold transfer actually changes
    # equality and the Planck variance score, while the baryon input is fixed.
    late.require(original["camb_z_equality"]>3000 and control["camb_z_equality"]<700,"Unexpected equality response")
    late.require(control["scores"]["fixed"]["joint"]>original["scores"]["fixed"]["joint"],"No-cold diagnostic did not change")
    normal={}
    for key,w,e in (("planck",omega_b,.00015),("bbn",BBN["omega_b"],BBN["sigma"])):
        normal[key]={"omega_b":w,"sigma":e,
                    "mean_rest_mass_kg_m3":[RHO100*w,RHO100*e],
                    "today_nucleons_per_cubic_metre_approx":[RHO100*w/M_NUCLEON,RHO100*e/M_NUCLEON],
                    "at_reference_z_nucleons_per_cubic_centimetre_approx":
                      [RHO100*w/M_NUCLEON*(1+z_star)**3/1e6,RHO100*e/M_NUCLEON*(1+z_star)**3/1e6]}
    return {"estimand":"Source terms inferred from public optical and microwave comparisons, not a direct census of particles.",
            "pinned_input_sha256":{**{str(p.relative_to(late.REPO)):h for p,h in late.PINS.items()},
                                   early_p.name:sha256(early_p.read_bytes()).hexdigest()},
            "public_sources":{"planck":"https://arxiv.org/html/1807.06209v4#S3.T2",
                              "cold_around_equality":"https://arxiv.org/abs/1802.09541",
                              "dilution":"https://arxiv.org/abs/1601.05097"},
            "reference_redshift": z_star,
            "input_background_both_except_cold_and_flat_vacuum_completion":ref["background"],
            "input_primordial_scalar_slope_both":ref["control_ns"],
            "normal_matter":normal,"bbn_benchmark":BBN,
            "normal_matter_scope":"Mean densities given calibrated redshift and conserved ordinary baryon number in a comoving volume. "
                 "The nucleon count uses proton mass as a proxy. These are observationally anchored targets, not OPH predictions of baryon "
                 "normalization, chemistry or clustering. Changing the source of extra gravity need not change the ordinary inventory.",
            "omega_c_per_omega_b":omega_c/omega_b,"omega_c_sigma_planck":.0012,
            "required_early_effective_cold_density_from_alternative_FLRW_fit":
                 {"value":.1193,"minus":.0035,"plus":.0036,"confidence":.95},
            "conserved_modular_charge_fraction_after_a_doubling":1/8,
            "published_constant_w_dilution_fraction_99p7_bounds":[.12438,.12524],
            "background_illustration":{"omega_b":omega_b,"omega_c_standard":omega_c,
                 "small_effective_residual":rest,"omega_r_reference":omega_r,"branches":approximate_densities,
                 "scope":"Illustrative split at the same reference redshift, where vacuum is negligible. Uses an effective radiation "
                         "normalization and a small residual matter term; CAMB equality numbers are the separate detailed physical checks."},
            "spectra":{"camb":camb.__version__,"reference":original,"no_cold_control":control,"bins_each":n,
                 "multipoles":ell.tolist(),"planck_TT_D_ell_uK2":(lk.y[:n]*f).tolist(),
                 "planck_marginal_sigma_D_ell_uK2":(np.sqrt(np.diag(lk.cov)[:n])*f).tolist(),
                 "reference_TT_D_ell_uK2_with_TT_only_gain":(d_standard[:n]*f).tolist(),
                 "no_cold_control_TT_D_ell_uK2_with_TT_only_gain":(d_control[:n]*f).tolist(),
                 "scope":"Controlled removal of the cold component only. Same H0, radiation, ordinary density, primordial slope, helium and "
                         "transfer physics; flat-vacuum completion, linear lensing power in both, and one fitted TT-only gain per curve. This is not a fit of all "
                         "possible baryon-only/modified-gravity models and is not OPH. OPH can reuse the reference curve only IF the "
                         "measured source supplies the same background AND perturbation stress in the Einstein–Boltzmann equations, with "
                         "the same ordinary initial conditions and radiation transfer."}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE/"modular-source-comparison.json")
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    d=run()
    if args.verify:
        old=json.loads(args.output.read_text())
        for name in ("normal_matter","background_illustration","pinned_input_sha256","reference_redshift"):
            late.require(d[name]==old[name],name)
        for n in ("reference","no_cold_control"):
            for k in ("camb_z_equality","camb_z_recombination"):
                late.require(np.isclose(d["spectra"][n][k],old["spectra"][n][k],rtol=2e-7),n+"/"+k)
            for key in ("fixed","tt_gain_fit"):
                for a,v in d["spectra"][n]["scores"][key].items():
                    if isinstance(v,float):
                        late.require(np.isclose(v,old["spectra"][n]["scores"][key][a],rtol=2e-7),n+"/"+a)
        for k,raw in d["spectra"].items():
            if isinstance(raw,list):
                late.require(np.allclose(raw,old["spectra"][k],rtol=2e-7),k)
    else:
        args.output.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
