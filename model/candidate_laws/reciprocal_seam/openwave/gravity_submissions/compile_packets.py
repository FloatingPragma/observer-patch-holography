"""Compile checksum-verified, research-only OpenWave packets at one Git commit."""

import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[5]
OW = Path("model/candidate_laws/reciprocal_seam/openwave")
REPOSITORY = "https://github.com/FloatingPragma/observer-patch-holography"
MASS_GRAVITY = "model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity"
SHARED_ORDER = "model.candidate_laws.reciprocal_seam.openwave.row_28.comoving_echo.shared_order"
PAPER = "paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def compile_row(row, commit, output):
    draft = OW / f"row_{row}/submission_preparation"
    manifest = (draft / "EVIDENCE.sha256").as_posix()

    def at_pin(path):
        return git("show", f"{commit}:{path}")

    files = {manifest: at_pin(manifest)}
    for line in files[manifest].decode().splitlines():
        digest, name = line.split("  ", 1)
        contents = at_pin(name)
        if sha256(contents).hexdigest() != digest:
            raise ValueError(f"OW-{row} checksum mismatch for {name} at {commit}")
        files[name] = contents
    name = (draft / "PR_DRAFT.md").as_posix()
    files[name] = at_pin(name)
    clock_mass = "row_26.tagged_mass_response.clock_monopole.clock_mass"
    row_replays = {
        26: ("row_26.tagged_mass_response.finite_balance", "row_26.passive_weighing.counts",
             "row_26.released_probe_ranges.experiment", "row_26.tagged_mass_response.released_source.release",
             "row_26.tagged_mass_response.released_source.matched_rim", clock_mass),
        27: ("row_27.clock_reconstruction.experiment", "row_27.source_written_clock.experiment",
             "row_27.common_retiming.experiment", clock_mass),
    }
    replay_commands = "".join(
        f"  python -B -m model.candidate_laws.reciprocal_seam.openwave.{module} --verify\n"
        for module in row_replays.get(row, ())
    )
    # These two fixed-volume and reference tests also constrain the ordinary
    # source calibration used in the particle-free excess-gravity proposal.
    for command in (
        "gravity_submissions.rest_ball_area.experiment --verify",
        "gravity_submissions.rest_ball_area.reviewer",
        "gravity_submissions.rim_clock_extension.experiment --verify",
        "gravity_submissions.rim_clock_extension.reviewer",
    ):
        replay_commands += f"  python -B -m model.candidate_laws.reciprocal_seam.openwave.{command}\n"
    if row in (26, 27):
        for command in (
            "row_27.tagged_clock_survey.matched_pilot",
            "row_26.tagged_mass_response.remote_calorimeter.calorimeter --verify",
            "row_26.tagged_mass_response.remote_calorimeter.active_readout --verify",
            "row_26.tagged_mass_response.remote_calorimeter.reviewer",
            "row_26.tagged_mass_response.released_source.central_variance --verify",
            "row_27.tagged_clock_survey.material_hands",
            "row_26.tagged_mass_response.strain_identification.joint_support --verify",
            "row_27.tagged_clock_survey.rate_identification.clock_spectrum --verify",
            "row_26.tagged_mass_response.clock_monopole.release_test --verify",
            "row_26.tagged_mass_response.strain_identification.holder_history --verify",
            "row_27.tagged_clock_survey.material_scattering.experiment --verify",
            "gravity_submissions.region_entropy.experiment --verify",
            "gravity_submissions.check_source_comparisons",
            "gravity_submissions.radar_release.experiment",
            "gravity_submissions.receiver_ports.experiment --verify",
            "gravity_submissions.receiver_ports.reviewer",
            "row_26.exterior_stock.experiment --verify",
            "row_26.exterior_stock.reviewer",
            "gravity_submissions.vacancy_direction.experiment --verify",
            "gravity_submissions.vacancy_direction.reviewer",
            "row_27.tagged_clock_survey.clocked_echo.experiment",
            "row_27.tagged_clock_survey.clocked_echo.reviewer",
            "gravity_submissions.areal_mass.experiment",
            "gravity_submissions.field_work.experiment",
            "gravity_submissions.chamber_reference.experiment --verify",
            "gravity_submissions.chamber_reference.reviewer",
            "row_26.neutral_gradient.experiment --verify",
            "row_26.free_pair_binding.experiment --verify",
            "row_26.free_pair_binding.reviewer",
            "row_27.scattering_and_delay.experiment",
            "row_27.scattering_and_delay.reviewer",
            "row_27.tagged_clock_survey.optical_range_bound",
        ):
            replay_commands += f"  python -B -m model.candidate_laws.reciprocal_seam.openwave.{command}\n"
    if row == 27:
        for module in ("measure", "pulse_spectrum", "paired_receivers"):
            replay_commands += f"  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.tagged_clock_survey.{module}\n"
    files["README.txt"] = (
        f"OW-{row} | Reciprocal Seam research packet | 20261203-electric-seams-v1\n\n"
        f"Start with {name}. It identifies the named observers, preparations, "
        "results, controls, theorem domain and standing under the official criterion.\n"
        f"Source and dependencies: {REPOSITORY}/tree/{commit}\n"
        f"Gravity paper: {REPOSITORY}/blob/{commit}/{PAPER}\n"
        f"Browsable packet: {REPOSITORY}/blob/{commit}/{name}\n"
        "From the extraction directory, verify the archive contents with\n"
        "  LC_ALL=C shasum -a 256 -c SHA256SUMS\n\n"
        "Run the following independent comparisons with a Python environment containing "
        "the packages in model/requirements.txt. These use the included finite evidence.\n"
        f"{replay_commands}"
        f"  python -B -m {MASS_GRAVITY}.two_nulls\n"
        f"  python -B -m {MASS_GRAVITY}.release.native_passage\n"
        f"  python -B -m {MASS_GRAVITY}.stress.strain.comparison\n"
        f"  python -B -m {MASS_GRAVITY}.common_geometry.forecast\n"
        f"  python -B -m {MASS_GRAVITY}.common_geometry.conformal\n"
        f"  python -B -m {SHARED_ORDER}.measure\n"
        f"  python -B -m {SHARED_ORDER}.frames\n"
        f"  python -B -m {SHARED_ORDER}.embedding.thickening\n"
        f"  python -B -m {SHARED_ORDER}.einstein_domain.measure\n"
        f"  python -B -m {SHARED_ORDER}.calibration.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.shell_mass.observer_metric.measure\n"
        f"  python -B -m {MASS_GRAVITY}.release.charged_reader.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.marked_front.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.two_light_arrivals.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.free_radar.measure\n"
        f"  python -B -m {SHARED_ORDER}.de_sitter_clocks.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.central_release.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.source_optical_triangle.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.two_clock_radar.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.material_balance.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.material_balance.work\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.localized_paths.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.central_capacity.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_current.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.common_light.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.reciprocal_frequency.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.local_spectrum.measure\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.local_spectrum.stream\n"
        "  python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.carrier_ruler.measure\n"
        "\nThe separate astronomical comparison uses the included DESI data and galaxy-clock "
        "summaries. Its bounds describe published sky observations. Run it with\n"
        "  python -B code/cosmology/level202_screen/ruler_free_vacuum.py\n"
        "  python -B code/cosmology/level202_screen/radial_ruler.py --verify\n"
        "The independent level test holds Level 202 fixed and compares the discrete hierarchy "
        "with published late-time distance summaries. The included posterior quantiles suffice "
        "for its standard-library replay.\n"
        "  python -B code/cosmology/level202_screen/independent_levels.py\n"
        "For an independent audit of all posterior draws, install h5py and NumPy and set "
        "OPH_LENS_CHAINS to a local directory. The optional acquisition command below "
        "downloads three public HDF5 chains and verifies each release SHA-256 before use. "
        "With the files already present, omit --download.\n"
        '  python -B code/cosmology/level202_screen/independent_levels.py --chains "$OPH_LENS_CHAINS" --download\n'
        "Source links and calculation details are in code/cosmology/level202_screen/LEVEL_CHECKS.md.\n\n"
        "With the archived Level 2 and both Level 202 cuts available, set "
        "OPH_OBSERVATIONS to the release's observations directory and run\n"
        f'  python -B -m {MASS_GRAVITY}.common_geometry.clock.measure --archive "$OPH_OBSERVATIONS"\n'
        f'  python -B -m {MASS_GRAVITY}.common_geometry.matter.probe --archive "$OPH_OBSERVATIONS"\n'
        f'  python -B -m {MASS_GRAVITY}.clock.remote --archive "$OPH_OBSERVATIONS"\n'
        f'  python -B -m {MASS_GRAVITY}.stress.park --archive "$OPH_OBSERVATIONS"\n'
        "The following compare material work, reciprocal phase clocks, stock routes "
        "and independent gap measurements on the parked source. Run each against the same cuts.\n"
        f'  python -B -m {MASS_GRAVITY}.stress.strain.source_work --archive "$OPH_OBSERVATIONS"\n'
        f'  python -B -m {MASS_GRAVITY}.stress.strain.ranging --archive "$OPH_OBSERVATIONS"\n'
        f'  python -B -m {MASS_GRAVITY}.stress.strain.ruler --archive "$OPH_OBSERVATIONS"\n'
        f'  python -B -m {MASS_GRAVITY}.stress.strain.spectroscopy --archive "$OPH_OBSERVATIONS"\n'
        "Archive acquisition instructions are in model/candidate_laws/reciprocal_seam/RUNS.md. "
        "The linked source checkout supplies the full Lean project, Collider runtime "
        "and prerequisites for the other historical experiments.\n"
    ).encode()
    files["SHA256SUMS"] = "".join(
        f"{sha256(data).hexdigest()}  {name}\n" for name, data in sorted(files.items())
    ).encode()
    path = output / f"ow-{row}-research.zip"
    with ZipFile(path, "w") as archive:
        for name, data in sorted(files.items()):
            info = ZipInfo(name)
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=ZIP_DEFLATED)
    print(f"OW-{row}: {len(files)} files, {path.stat().st_size:,} bytes, {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--commit", default="HEAD")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--row", type=int, choices=(19, 26, 27), help="compile only this row")
    args = parser.parse_args()
    commit = git("rev-parse", "--verify", f"{args.commit}^{{commit}}").decode().strip()
    args.output.mkdir(parents=True, exist_ok=True)
    rows = (19, 26, 27) if args.row is None else (args.row,)
    for row in rows:
        compile_row(row, commit, args.output)
