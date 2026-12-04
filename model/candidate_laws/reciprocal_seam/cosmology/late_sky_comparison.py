"""Compare public late-time TT, TE and EE with two fixed-geometry source tilts."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import camb
import numpy as np
from scipy.linalg import cholesky

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "code"))
from cosmology.cold_acoustic_polarization import measure as public
PEAKS = REPO / "code/cosmology/tilt_posterior/planck_peaks.json"
DATA = public.HERE / "plik_lite.npz"
PINS = {DATA: "ce3a78053a72a8cd544077d8ad99a9e3e10aa441086dec40843f292744251a73",
        PEAKS: "093d5f90921f8a19c3760e19b8d2c11d7a010366157c6201927e14c0e50f327a"}


def require(condition, why):
    if not condition:
        raise ValueError(why)


def transfer(registry, ns):
    p = camb.CAMBparams()
    helium = float(np.asarray(camb.bbn.get_predictor().Y_He(registry["background"]["ombh2"], 0.0)).item())
    p.set_cosmology(**registry["background"], YHe=helium)
    p.InitPower.set_params(As=registry["As"], ns=ns)
    p.set_for_lmax(registry["lmax"], lens_potential_accuracy=1)
    return camb.get_results(p).get_total_cls(lmax=registry["lmax"], CMB_unit="muK")[:, [0, 3, 1]]


def model(lk, source):
    n, cov = lk.n, lk.cov
    m = lk.transformed(source, (1, 1, 0))
    res = lk.y - m
    joint = public.norm(cholesky(cov, lower=True), res)
    fixed = lk.check_polarization(m)
    require(abs(joint - fixed["TT"] - fixed["conditional_P"]) < 1e-9, "Joint Gaussian factorization failed")

    tt_meter = public.whiten(lk.T, m[:n])
    gain_variance = 1 / (tt_meter @ tt_meter)
    gain = gain_variance * (tt_meter @ lk.temp)
    spectrum = gain * m
    residual = lk.y - spectrum
    err_p = residual[n:] - lk.B @ residual[:n]
    response_p = m[n:] - lk.B @ m[:n]
    pred = lk.conditional_cov + gain_variance * np.outer(response_p, response_p)
    held = public.norm(cholesky(pred, lower=True), err_p)
    check = lk.check_polarization(spectrum)
    return {"fixed": {"joint": joint, **fixed}, "tt_gain_fit": {
        "gain": float(gain), "gain_sigma_conditional_on_fixed_shape": float(np.sqrt(gain_variance)),
        "temperature_chi2": check["TT"], "held_polarization_chi2_with_gain_error": held,
        "held_polarization_without_gain_error": check["conditional_P"],
        "plotted_polarization_windows": lk.summary_bands(spectrum)}}, spectrum


def compare():
    for path, key in PINS.items():
        require(sha256(path.read_bytes()).hexdigest() == key, f"Unregistered input {path}")
    registry = json.loads(PEAKS.read_text())
    lk = public.Likelihood()
    controls, plots = {}, {}
    for name, ns in [("lcdm_control", registry["control_ns"]), ("conditional_oph_tilt", registry["branch_ns"])]:
        control, spec = model(lk, transfer(registry, ns))
        controls[name] = {"ns": ns, **control}
        plots[name] = spec
    factors = np.tile(lk.eff * (lk.eff + 1) / (2*np.pi), 3)
    observed = lk.y * factors
    sigma = np.sqrt(np.diag(lk.cov)) * factors
    shown = (np.arange(3*lk.n) // lk.n).astype(int)
    plot = {}
    for n, label in enumerate(public.CHANNELS):
        sel = shown == n
        plot[label] = {"ell": lk.eff.tolist(), "observed_D_ell_uK2": observed[sel].tolist(),
                       "marginal_sigma_D_ell_uK2": sigma[sel].tolist(),
                       **{name: (v*factors)[sel].tolist() for name,v in plots.items()}}
    return {"data": "Planck PR3 foreground-marginalized Plik-lite high-ell spectra",
            "original_archive": json.loads((public.HERE/"provenance.json").read_text())["archive"],
            "input_sha256": {str(p.relative_to(REPO)): h for p,h in PINS.items()},
            "official_check_loglike": lk.check, "official_reference_loglike": lk.reference_check,
            "range_used": [int(lk.low[0]),int(lk.high[-1])], "bins_each": lk.n,
            "camb": camb.__version__, "fixed_background_both": registry["background"],
            "starting_As_both": registry["As"], "comparisons": controls,
            "observed_polarization_windows": lk.summary_bands(lk.y),
            "marginal_window_uncertainties": lk.summary_bands(lk.y, errors=True),
            "scope": "Conditional OPH input changes only primordial scalar tilt. Radiation, recombination, galaxy-background "
                     "parameters, distance projection and standard transfer are supplied to both. Polarization is not used to "
                     "fit the added amplitude, but the shared background and reference tilt already use Planck. "
                     "Retrospective diagnostic, not an independent OPH sky prediction or a new likelihood fit.",
            "plot_bins": plot}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=HERE/"late-sky-comparison.json")
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    r=compare()
    if a.verify:
        expected=json.loads(a.output.read_text())
        require(r.keys()==expected.keys(), "Receipt fields differ")
        for key in ("official_check_loglike", "official_reference_loglike"):
            require(abs(r[key]-expected[key])<1e-8, key)
        for key in ("range_used", "bins_each","fixed_background_both","input_sha256"):
            require(r[key]==expected[key],key)
        for name, entry in r["comparisons"].items():
            for block in ("fixed","tt_gain_fit"):
                for key, value in entry[block].items():
                    if isinstance(value,float):
                        require(np.isclose(value,expected["comparisons"][name][block][key],rtol=2e-7,atol=1e-10),key)
        for name, entry in r["plot_bins"].items():
            for key, values in entry.items():
                require(np.allclose(values,expected["plot_bins"][name][key],rtol=2e-7,atol=1e-10),f"{name} {key}")
    else:
        a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
