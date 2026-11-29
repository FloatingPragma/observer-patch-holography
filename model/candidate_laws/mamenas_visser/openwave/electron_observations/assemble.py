"""Bind the new row evidence, validate the independent verdicts, and stage local packets."""

import argparse
import json
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.electron_closure import (
    assemble as form,
)
from model.candidate_laws.mamenas_visser.openwave.electron_followup import science

HERE = Path(__file__).resolve().parent
OW = HERE.parent
RER = form.RER
FORMER = OW / "electron_closure"
EDITION = "observations_01"
CODES = {
    "row_01/conserved_transport": [
        ("measure.py", "branches", "negative native sign and matched neutral labels"),
        ("measure.py", "phase_scan", "compact regional Fourier response"),
        (
            "measure.py",
            "remote",
            "mechanical and clock differences across the registered ports",
        ),
    ],
    "row_02/rest_reference": [
        (
            "instrument.py",
            "outcomes",
            "known material biases, orbital returns and the pointer-conditioned pair or optical quadrature",
        ),
        (
            "instrument.py",
            "histogram",
            "complete selected, rejected and signed detector records",
        ),
        (
            "orbit.py",
            "acquire",
            "cyclic measurements of the orbital sign on fresh copies",
        ),
    ],
    "row_04/sphere_coincidence": [
        (
            "measure.py",
            "probabilities",
            "joint comparison sign and two terminal sector reads",
        ),
        (
            "headline.py",
            "compare_standard",
            "whole-interval optical frequency comparison with the measured timing curve",
        ),
        (
            "contact.py",
            "terminal",
            "three optical readouts and the retained comparison sign after a repair",
        ),
    ],
    "row_06/charged_singleton": [
        (
            "measure.py",
            "mixed_contact",
            "two comparison signs, the occupied address, both material orbital readings and the signed polarimeter control",
        ),
        (
            "measure.py",
            "address_distribution",
            "unconditional first negative and surviving trials on the sharp sector-one transplant",
        ),
        (
            "headline.py",
            "shell_prediction",
            "independent exact dyadic survival probabilities for each seam word and launch port",
        ),
    ],
    "row_06/dark_shell": [
        (
            "measure.py",
            "overlaps",
            "release probability of the stationary spatial mode",
        ),
        (
            "measure.py",
            "repeated_angular",
            "Alice's angular bin, intervening service signs and Bob's bin on the same material",
        ),
        (
            "measure.py",
            "survey_stock",
            "prepared local polarization for the radial and meridional readouts",
        ),
        (
            "measure.py",
            "angular",
            "ten-bin fivefold spatial turn with its half-phase calibration",
        ),
    ],
}


def payload_and_rows(settings):
    # Reuse the frozen version's compact packet and checklist format in the new edition.
    form.HERE = HERE
    form.PRIOR = FORMER
    binding, bank = form.make_payload(settings)
    shape = form.load(HERE / "SCIENCE.json")
    for row, files in bank.items():
        entry = settings["rows"][row]
        names = [entry["study"], *entry.get("support", [])]
        replays = ["previous/headline.py"]
        table = ["| Source function | Registered quantity |", "| --- | --- |"]
        links = []
        designs = []
        for study in names:
            base = f"{form.PREFIX}/{study}"
            for path, expected in shape["files_sha256"].items():
                if path.startswith(base + "/"):
                    data = (RER / path).read_bytes()
                    if form.sha(data) != expected:
                        raise ValueError(f"Scientific input changed: {path}")
                    files[path] = data
            links.append(f"[{study}]({base}/README.md)")
            designs.append(base + "/DESIGN.md")
            if study.endswith("sphere_coincidence"):
                designs.extend(
                    base + "/" + n for n in ("LONG_DESIGN.md", "CONTACT_DESIGN.md")
                )
            for file, symbol, label in CODES[study]:
                path = base + "/" + file
                if (f"def {symbol}(").encode() not in files[path]:
                    raise ValueError(
                        f"Term map names an unavailable function: {path}, {symbol}"
                    )
                table.append(f"| [{symbol}]({path}) | {label} |")
            for file in settings["studies"][study].get("replays", ["headline.py"]):
                replays.append(base + "/" + file)
        for dest in (
            "docs/OPENWAVE_SUBMISSION_GUIDELINES.md",
            "model/evaluation/openwave_criteria.json",
        ):
            files[dest] = (RER / dest).read_bytes()
        files["GATES.md"] = files["GATES.md"].replace(
            b"(../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md)",
            b"(docs/OPENWAVE_SUBMISSION_GUIDELINES.md)",
        )
        files["CHECKLIST.md"] = files["CHECKLIST.md"].replace(
            b"(previous/model/evaluation/openwave_criteria.json)",
            b"(model/evaluation/openwave_criteria.json)",
        )
        common = form.lines(
            "\n\n## Current experimental sources\n\n" + " · ".join(links)
        )
        for dest in ("CLAUSES.md", "CONTROLS.md", "README.md"):
            files[dest] += b"\n" + common
        files["METHOD_NOTE.md"] += b"\n" + form.lines(
            "## Terms, source and implementation\n\n"
            + "\n".join(table)
            + "\n\n**Scope**: The inference covers the named finite preparation, recorded outcomes and observer instrument. "
            + entry["choice"]
            + "\n\n"
            + " · ".join(links)
        )
        files["CELL.md"] = form.lines(
            entry["draft_mark"] + " " + entry["cell"] + "\n\n" + " · ".join(links)
        )
        receipt = json.loads(files["RECEIPT.json"])
        receipt["suggested_mark_if_assessed"] = entry["draft_mark"]
        receipt["current_studies"] = names
        files["RECEIPT.json"] = science.encoded(receipt)
        files["PREREG.json"] = science.encoded(
            {
                "row": row,
                "designs": designs,
                "public_preregistration_before_new_acquisition": False,
                "held_inputs_used": False,
                "scope": "target-aware development; prospective experiments in separate protocols",
            }
        )
        files["headline.py"] = form.lines(
            '"""Check all historical and current compact evidence from the extracted packet."""\n'
            "import subprocess\nimport sys\nfrom pathlib import Path\n\nroot = Path(__file__).resolve().parent\n"
            + "for name in "
            + repr(replays)
            + ":\n"
            + '    path = root / name\n    subprocess.run([sys.executable, "-I", "-B", str(path)], cwd=path.parent, timeout=55, check=True)'
        )
        binding["rows"][row] = form.sha(
            science.encoded({n: form.sha(b) for n, b in sorted(files.items())})
        )
    return binding, bank


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--science", action="store_true")
    mode.add_argument("--bind", action="store_true")
    mode.add_argument("--build", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    settings = form.load(HERE / "ROWS.json")
    form.HERE = HERE
    if args.science:
        form.frozen_science(settings["studies"])
        return
    payload, bank = payload_and_rows(settings)
    binding = science.encoded(payload)
    form.record(HERE / "PAYLOAD.json", binding, args.bind)
    if args.bind:
        return
    reviews = form.load(HERE / "REVIEW.json")
    if reviews["payload_sha256"] != form.sha(binding):
        raise ValueError("Verdict applies to different packet bytes")
    grades = form.load(OW / "assessments.json")
    index = {}
    for row, files in bank.items():
        spec = settings["rows"][row]
        decision = reviews["rows"][row]
        if (
            decision["packet_sha256"] != payload["rows"][row]
            or decision["verdict"] != "HOLD"
            or decision["grade"] != spec["grade"]
            or grades[row]["status"] != spec["grade"]
        ):
            raise ValueError(f"Unbound grade for {row}")
        for name in decision["reports"]:
            if not Path(name).is_relative_to("reviews") or ".." in Path(name).parts:
                raise ValueError(f"Invalid review path: {name}")
            data = (HERE / name).read_bytes()
            if form.sha(data) != reviews["report_sha256"][name]:
                raise ValueError(f"Review changed: {name}")
            files[name] = data
        links = " · ".join(
            f"[{Path(n).stem.replace('_', ' ')}]({n})" for n in decision["reports"]
        )
        files["REVIEW.md"] = form.lines(
            f"# {row} independent local decision\n\n{decision['finding']}\n\n"
            f"The assessed packet has SHA-256   {decision['packet_sha256']}. "
            f"The full-credit filing decision is HOLD.\n\n{links} · [Bound decision](REVIEW.json)"
        )
        files["REVIEW.json"] = (HERE / "REVIEW.json").read_bytes()
        files["MANIFEST.sha256"] = "".join(
            f"{form.sha(b)}  {n}\n" for n, b in sorted(files.items())
        ).encode()
        archive = science.archive_bytes({row + "/" + n: b for n, b in files.items()})
        directory = form.STAGE / ("row_" + row[-2:]) / EDITION
        path = directory / f"{row}.zip"
        form.record(path, archive, args.build)
        form.old.check_zip(path, row)
        intro = form.lines(
            f"# {row} Mamenas–Visser review\n\n{spec['cell']}\n\n"
            f"Local grade **{spec['grade']}**. Full-credit filing **HOLD**. "
            f"[Download row packet]({row}.zip) · [Evidence and reviews](../../../../{form.PREFIX}/electron_observations/README.md)"
        )
        form.record(directory / "README.md", intro, args.build)
        index[row] = dict(
            archive=path.relative_to(RER).as_posix(),
            sha256=form.sha(archive),
            bytes=len(archive),
            packet_sha256=payload["rows"][row],
        )
        print(row, "passed extracted replay", flush=True)
    form.record(
        HERE / "DELIVERY.json",
        science.encoded(
            {
                "rows": index,
                "payload_sha256": form.sha(binding),
                "scientific_zip_sha256": payload["scientific_zip_sha256"],
                "review_sha256": form.sha((HERE / "REVIEW.json").read_bytes()),
            }
        ),
        args.build,
    )


if __name__ == "__main__":
    main()
