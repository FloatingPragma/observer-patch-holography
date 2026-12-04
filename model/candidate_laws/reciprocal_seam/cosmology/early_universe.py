"""Read the Planck TT release, compute an illustrative ΛCDM mix, and bind the OPH readings."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
TILT = HERE.parents[3] / "code/cosmology/tilt_posterior"
PLANCK_PARAMETERS = "https://arxiv.org/abs/1807.06209"
PLANCK_TABLE = (
    "https://wiki.cosmos.esa.int/planck-legacy-archive/images/4/43/Baseline_params_table_2018_68pc_v2.pdf"
)
PLANCK_TT = (
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/"
    "COM_PowerSpect_CMB-TT-binned_R3.01.txt"
)
PLANCK_TT_SHA = "ed2b8b51b033e668e661f6cf4eb7705f15bcaf358189dfc4a4481cc7020130cd"
PARAMETERS = {
    "h": 0.6736,
    "omega_baryons": 0.02237,
    "omega_cdm": 0.1200,
    "omega_total_matter": 0.1430,
    "redshift_equality": 3402,
    "redshift_last_scattering": 1089.92,
}


def density_fractions(redshift):
    """Effective Planck-normalized radiation and matter terms after e± annihilation."""
    one_plus_z = 1 + np.asarray(redshift, dtype=float)
    baryons = PARAMETERS["omega_baryons"]
    matter = PARAMETERS["omega_total_matter"]
    radiation = matter / (1 + PARAMETERS["redshift_equality"])
    vacuum = PARAMETERS["h"] ** 2 - matter - radiation
    components = np.array([
        radiation * one_plus_z**4,
        (matter - baryons) * one_plus_z**3,
        baryons * one_plus_z**3,
        vacuum * np.ones_like(one_plus_z),
    ])
    return components / components.sum(axis=0)


def chart_axes(rows=1, height=4.05):
    fig, axes = plt.subplots(rows, 1, figsize=(8.15, height), layout="constrained")
    fig.patch.set_facecolor("#071115")
    for ax in np.atleast_1d(axes):
        ax.set_facecolor("#071115")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#65848a")
        ax.tick_params(colors="#a9c4c8")
        for axis in (ax.xaxis, ax.yaxis):
            axis.label.set_color("#cae9e9")
    return fig, axes


def draw_tt(tt, conditional_peaks, output):
    fig, ax = chart_axes()
    ell, measured, lower, upper, best_fit = tt.T
    ax.plot(ell, best_fit, color="#4af1f2", linewidth=1.6, label="Released flat ΛCDM fit")
    ax.errorbar(ell, measured, yerr=(lower, upper), fmt="o", markersize=2.4, linewidth=.6,
                capsize=0, color="#ffb562", label="Planck data")
    ax.scatter(*np.array([peak["branch"] for peak in conditional_peaks]).T, marker="D", s=33,
               facecolors="none", edgecolors="#e3b1da", zorder=4,
               label="OPH tilt plugged into Planck model (five peaks)")
    ax.set(xlim=(0, 2520), ylim=(0, 6300), xlabel="Angular multipole ℓ (larger ℓ means smaller patches)",
           ylabel="Temperature fluctuation power (µK²)")
    ax.set_title("The microwave sky has a series of peaks", color="#e6f5f4", loc="left", pad=12)
    ax.grid(axis="y", color="#29424a", linewidth=.5)
    ax.legend(loc="upper right", facecolor="#071115", edgecolor="#29424a", labelcolor="#cae9e9")
    fig.savefig(output / "early_universe_cmb.png", dpi=160)
    plt.close(fig)


def draw_mix(output):
    fig, ax = chart_axes()
    scale = np.geomspace(1, 1e6, 901)
    fractions = density_fractions(scale - 1)
    ax.stackplot(scale, 100 * fractions,
                 colors=("#087c85", "#385e89", "#b37b48", "#66435f"),
                 labels=("Radiation", "Mostly cold dark matter", "Ordinary matter", "Dark energy"))
    equality = PARAMETERS["redshift_equality"]
    last_scattering = PARAMETERS["redshift_last_scattering"]
    for redshift, label, offset in [
        (equality, "Matter and radiation equal", (-8, 0)),
        (last_scattering, "Microwave light escapes", (8, 0)),
    ]:
        ax.axvline(redshift + 1, color="#d3e4e3", linewidth=.8, linestyle="--")
        ax.annotate(label, xy=(redshift + 1, 69), xytext=offset, textcoords="offset points",
                    ha="right" if offset[0] < 0 else "left", color="#fff5e9", fontsize=9)
    ax.set(xscale="log", xlim=(1e6, 1), ylim=(0, 100),
           xlabel="1 + redshift (larger values mean earlier times)",
           ylabel="Share of total energy density (%)")
    ax.set_title("What dominated as the universe expanded?", color="#e6f5f4", loc="left", pad=12)
    ax.legend(ncol=2, loc="lower left", facecolor="#071115", edgecolor="#29424a", labelcolor="#cae9e9")
    fig.savefig(output / "early_universe_components.png", dpi=160)
    plt.close(fig)


def draw_abundances(receipt, output):
    fig, axes = chart_axes(rows=2, height=4.25)
    measured = receipt["observed_primordial_abundances"]
    model = receipt["planck_bbn_reference"]
    rows = [
        ("Deuterium nuclei per 100,000 hydrogen nuclei",
         "deuterium_to_hydrogen_nuclei_per_100000", 1, (2.44, 2.66)),
        ("Helium-4 mass share of ordinary matter (%)",
         "helium4_baryonic_mass_fraction", 100, (24.36, 24.80)),
    ]
    for ax, (label, name, factor, bounds) in zip(axes, rows, strict=True):
        observed = measured[name]
        prediction = model[name]
        value = prediction.get("value", prediction.get("value_approximately"))
        error = prediction.get("quoted_error")
        ax.set(xlim=bounds, ylim=(-.5, 1.5), xlabel=label)
        ax.set_yticks([0, 1], ["Planck baseline BBN", "Inferred from spectra"])
        ax.grid(axis="x", color="#29424a", linewidth=.5)
        ax.errorbar(factor * observed["value"], 1, xerr=factor * observed["quoted_error"],
                    color="#ffb562", fmt="o", markersize=5, capsize=4)
        ax.errorbar(factor * value, 0, xerr=None if error is None else factor * error,
                    color="#4af1f2", fmt="D", markersize=5, capsize=4)
    fig.savefig(output / "early_universe_abundances.png", dpi=160)
    plt.close(fig)


def replay(output):
    data = HERE / "early_universe_planck_tt.txt"
    if sha256(data.read_bytes()).hexdigest() != PLANCK_TT_SHA:
        raise ValueError("Unexpected Planck temperature bin file")
    tt = np.loadtxt(data)
    if tt.shape != (83, 5) or not np.all(np.diff(tt[:, 0]) > 0):
        raise ValueError("Unexpected Planck TT bins")
    feature_source = (TILT / "planck_peaks.json").read_bytes()
    features = json.loads(feature_source)
    if features["planck"]["TT"]["sha256"] != PLANCK_TT_SHA:
        raise ValueError("The retrospective tilt comparison uses a different TT acquisition")
    for channel in features["features"].values():
        if any(row["branch"][0] != row["control"][0] for row in channel):
            raise ValueError("The two branches select different angular bins")
    posterior_source = (TILT / "results.json").read_bytes()
    tilt_tail = json.loads(posterior_source)["pooled"]["positions"]["edge_center"]
    if tilt_tail["target_decimal"] != features["branch_ns"]:
        raise ValueError("The ACT comparison uses a different tilt")

    defect_path = HERE / "defects.json"
    defect_input = defect_path.read_bytes()
    defects = json.loads(defect_input)
    run, = (r for r in defects["runs"] if r["run"] == "level202-r7904")
    earliest = run["journal_origins"]
    outer_band = run["arrival_bands"][-1]

    stages = {
        "well_before_equality": 99999,
        "matter_radiation_equality": PARAMETERS["redshift_equality"],
        "last_scattering": PARAMETERS["redshift_last_scattering"],
        "today": 0,
    }
    component_names = ("radiation", "matter_other_than_baryons", "baryons", "dark_energy")
    receipt = {
        "sources": {
            "planck_parameters": PLANCK_PARAMETERS,
            "planck_parameter_tables": PLANCK_TABLE,
            "planck_temperature_bins": PLANCK_TT,
            "planck_temperature_bin_sha256": PLANCK_TT_SHA,
            "planck_spectra": "https://arxiv.org/abs/1907.12875",
            "act_spectra": "https://arxiv.org/abs/2503.14452",
            "cmb_mean_temperature": "https://arxiv.org/abs/0911.1955",
            "deuterium_observed": "https://arxiv.org/abs/1710.11129",
            "helium_observed": "https://arxiv.org/abs/2601.22238",
            "light_element_rate_comparison": "https://arxiv.org/abs/2104.11148",
        },
        "flat_lcdm_inputs": PARAMETERS,
        "cold_dark_matter_to_baryon_density_ratio": PARAMETERS["omega_cdm"] / PARAMETERS["omega_baryons"],
        "fraction_scope": "Illustrative post-annihilation Planck background. Matter scales as (1+z)^3, "
                          "radiation as (1+z)^4, normalized at Planck equality. Detailed neutrino evolution "
                          "is outside this interpolation.",
        "energy_fractions": {
            name: {"redshift": z, **dict(zip(component_names, density_fractions(z).tolist(), strict=True))}
            for name, z in stages.items()
        },
        "observed_cmb_mean_temperature_K": {"value": 2.72548, "quoted_error": 0.00057},
        "observed_primordial_abundances": {
            "deuterium_to_hydrogen_nuclei_per_100000": {"value": 2.527, "quoted_error": 0.030},
            "helium4_baryonic_mass_fraction": {"value": 0.2458, "quoted_error": 0.0013},
        },
        "planck_bbn_reference": {
            "deuterium_to_hydrogen_nuclei_per_100000": {"value": 2.585, "quoted_error": 0.027},
            "helium4_baryonic_mass_fraction": {"value_approximately": 0.2454},
            "scope": "Planck baseline table BBN predictions. The helium nucleon fraction is defined separately. "
                     "Later nuclear rates give differing deuterium predictions.",
        },
        "temperature_spectrum": {"bins": len(tt), "unit": "microkelvin_squared",
                                 "columns": ["ell", "Dl", "lower_error", "upper_error", "released_best_fit"]},
        "conditional_oph_tilt": {
            "tilt": features["branch_ns"], "fixed_planck_control_tilt": features["control_ns"],
            "planck_background": features["background"], "supplied_primordial_amplitude": features["As"],
            "camb_version": features["camb"], "peak_input_sha256": sha256(feature_source).hexdigest(),
            "peak_comparison": features["features"],
            "max_peak_change_relative_to_marginal_bin_error": {
                name: max(abs(peak["branch"][1] - peak["control"][1])
                          / max(peak["marginal_error_minus_plus"]) for peak in peaks)
                for name, peaks in features["features"].items()
            },
            "act_joint_lcdm_posterior_mass_at_or_below": tilt_tail["posterior_mass_le_target"],
            "act_joint_posterior_input_sha256": sha256(posterior_source).hexdigest(),
            "scope": "Retrospective source-tilt substitution on the supplied lensed Planck transfer. "
                     "The native sky, fluctuation amplitude and matter-radiation coupling need their own observer records.",
        },
        "oph": {
            "release": defects["release"],
            "run": run["run"],
            "manifest_sha256": run["manifest_sha256"],
            "defects_receipt_sha256": sha256(defect_input).hexdigest(),
            "centre": run["observer"],
            "last_certified_version": run["last_certified_version"],
            "stations_in_centre_journal": earliest["origins"],
            "local_sharp_charge_counts_for_these_stations": {
                name: value for name, value in earliest.items()
                if name in ("retained_single_plus_e_over_3", "formed_half_negative_e", "formed_half_neutral")
            },
            "outer_arrival_band": outer_band,
        },
    }

    output.mkdir(parents=True, exist_ok=True)
    (output / "early_universe.json").write_text(json.dumps(receipt, indent=2) + "\n")
    draw_tt(tt, features["features"]["TT_max"], output)
    draw_mix(output)
    draw_abundances(receipt, output)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    replay(parser.parse_args().output)
