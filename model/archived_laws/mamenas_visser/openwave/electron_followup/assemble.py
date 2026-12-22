"""Prepare, seal and independently replay versioned electron follow-up packets."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from science import archive_bytes, encoded, save  # noqa: E402


HERE = Path(__file__).resolve().parent
OW = HERE.parent
RER = HERE.parents[4]
STAGE = RER / "openwave/mamenas_visser"
BASE = OW / "electron_submission"
RULES = RER / "docs/OPENWAVE_SUBMISSION_GUIDELINES.md"
BASELINE = json.loads((BASE / "DELIVERY.json").read_bytes())
OFFICIAL = json.loads((BASE / "UPSTREAM.json").read_bytes())
OFFICIAL_URL = OFFICIAL["upstream_sources"]["MODELS.md"]["url"]


def sha(b):
    return sha256(b).hexdigest()


def rd(p):
    return json.loads(p.read_bytes())


def fmt(s):
    return (s.strip() + "\n").encode()


def codes():
    before = (
        RULES.read_text()
        .split("## 10. Mandatory submission checklist", 1)[1]
        .split("## 11.", 1)[0]
    )
    entries = re.findall(r"- \[ \] \*\*([A-F]\d)\. (.*?)\.\*\*", before)
    if len(entries) != 36:
        raise ValueError(
            "OpenWave checklist changed; compare the new criteria before packaging"
        )
    return entries


def statuses(checklist):
    status = {}
    active = None
    for line in checklist.splitlines():
        tab = re.match(
            r"\| ([A-F]\d) \| (PASS|FAIL|OPEN|PARTIAL|REVIEW|N/A|HOLD)", line
        )
        if tab:
            status[tab.group(1)] = (
                tab.group(2),
                line.split("|", 3)[3].strip().rstrip("|").strip(),
            )
            continue
        h = re.match(r"(?:### |\*\*)([A-F]\d)\.", line)
        if h:
            active = h.group(1)
            continue
        if active:
            match = re.match(
                r"(?:\*\*)?(PASS|FAIL|OPEN|PARTIAL|REVIEW|N/A|HOLD)\b", line.strip()
            )
            if match:
                status[active] = (
                    match.group(1),
                    line.strip()[match.end() :].lstrip("* —.:-").strip(),
                )
                active = None
    if set(status) != {code for code, _ in codes()}:
        raise ValueError(
            f"Check original item dispositions: {set(x for x, _ in codes()) - set(status)}"
        )
    return status


def originals(row):
    file = RER / BASELINE["rows"][row]["archive"]
    if sha(file.read_bytes()) != BASELINE["rows"][row]["sha256"]:
        raise ValueError(f"{row} earlier signed archive changed")
    with ZipFile(file) as z:
        prefix = row + "/"
        if any(not n.startswith(prefix) or ".." in Path(n).parts for n in z.namelist()):
            raise ValueError(f"{row} earlier archive layout changed")
        return {"previous/" + n[len(prefix) :]: z.read(n) for n in z.namelist()}


def dossier(row, info, science, old):
    title = OFFICIAL["rows"][row]["title"]
    criterion = OFFICIAL["rows"][row]["simplest_test"]
    official = OFFICIAL["rows"][row]["official_cell"]
    refs = " · ".join(
        f"[{study.split('/')[-1].replace('_', ' ')}](model/candidate_laws/mamenas_visser/openwave/{study}/README.md)"
        for study in info["studies"]
    )
    links = f"[Official criterion]({OFFICIAL_URL}#L{OFFICIAL['rows'][row]['criterion_line']}) · [Official M10 cell]({OFFICIAL_URL}#L{OFFICIAL['rows'][row]['m10_line']})"
    root = f"model/candidate_laws/mamenas_visser/openwave/row_{row[-2:]}/submission"
    prior = "previous/" + root + "/"
    previous_status = statuses(old[prior + "CHECKLIST.md"].decode())
    # OPEN on the earlier scientific/routing grounds continues for these exploratory
    # acquisitions; the complete historical checklist is archived beside the new one.
    reasons = {
        "A1": "The row terms and official M10 decision are in CLAUSES.md.",
        "A2": "CLAUSES.md and METHOD_NOTE.md identify the new measured antecedent and remaining clause.",
        "A3": "CONTROLS.md identifies which part of the signal is produced by free service or by the receiving instrument.",
        "A4": "The raw starts, observer decisions and their finite implication are in the attached studies.",
        "B4": "Both the altered law or altered instrument and the retained reference are specified in CONTROLS.md.",
        "D3": "The development protocols and earlier knowledge are recorded in PREREG.json; public prospective terms were not registered for these new runs.",
        "E5": "The independent review and the release verification record the executions on these bytes.",
        "F2": "No outgoing full-credit platform change is proposed under the current HOLD verdict.",
        "F3": "The independent reviewers sign the local HOLD version. Scientific clearance for an outgoing full-credit version remains open.",
        "F4": "Current authorization covers local preparation. Any future outgoing release requires its own cleared version.",
    }
    lines = []
    for k, label in codes():
        st, earlier = previous_status[k]
        if st in ("PARTIAL", "REVIEW"):
            st = "OPEN"
        if k in ("D3", "F2", "F3", "F4") and st != "FAIL":
            st = "OPEN"
        # Links in the inherited rationale remain relative to their original dossier.
        earlier = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", earlier).replace("|", "\\|")
        note = (
            reasons.get(k, earlier)
            or "See the inherited row-specific evidence for this item."
        )
        lines.append(f"| {k} · {label} | {st} | {note} |")
    gate = (
        "G0 records the sources and terms. G1 remains open for public prospective registration. G2 identifies the full numerical acquisitions. "
        "G3 covers the altered-law, instrumental and sensitivity comparisons. G4 is the bounded offline replay and inventory. "
        "G5 supplies the scoped method and cell. G6 is the independent decision on this version. G7 distinguishes the public and nominated laws. "
        "G8 asks if the full criterion follows on the nominated candidate. G9 remains open for a public filing and decision."
    )
    doc = {
        "README.md": fmt(
            f"# {row} · {title}\n\nThe published M10 Interval Echo cell is {official}. This package evaluates the separate Mamenas–Visser law. Its local grade is **{info['grade'].capitalize()}** and its full-credit filing decision is **HOLD**. {links}\n\n{info['cell']}\n\nRun `python3 -I -B headline.py` from the extracted directory. It checks the previous independent result and all new experiments for this row with the included measurement banks and the Python standard library. The complete acquisition kit is staged with the common package index. [Recover the full scientific source](RECOVER.md). [Previous packet](previous/README.md) · [New studies]({('model/candidate_laws/mamenas_visser/openwave/' + info['studies'][0] + '/README.md')}) · [Checklist](CHECKLIST.md) · [Method](METHOD_NOTE.md) · [Independent review](G6.md) · [Observer Atlas](http://127.0.0.1:8765/#particles/e)"
        ),
        "CELL.md": fmt(info["cell"]),
        "CLAUSES.md": fmt(
            f"# Official criterion and decision\n\n**{criterion}.** {links}\n\n{info['implication']}\n\n{info['remaining']}\n\nThe inherited clause-by-clause evidence and ancestry remain available. [Original clause ledger]({prior}CLAUSES.md) · {refs}"
        ),
        "METHOD_NOTE.md": fmt(
            f"# Observable and finite scope\n\n$$\n{info['equation']}\n$$\n\n{info['code_map']}\n\n{info['method']}\n\n{info['implication']}\n\n{info['remaining']}\n\n{refs} · [Earlier method]({prior}METHOD_NOTE.md)"
        ),
        "CONTROLS.md": fmt(
            f"# Controls on this result\n\n{info['controls']}\n\n{refs} · [Earlier control ledger]({prior}CONTROLS.md)"
        ),
        "CHECKLIST.md": fmt(
            f"# {row} follow-up checklist\n\n**HOLD** for the complete criterion on Mamenas–Visser. Local grade **{info['grade']}**. The full row assessment, change of instrument and previous evidence are incorporated below. G6.md and the aggregate review bind the version. The earlier claim-specific rationale for every item remains part of this packet. [Earlier checklist]({prior}CHECKLIST.md) · [Current clauses](CLAUSES.md) · [Independent verdict](G6.md)\n\n| Required item | Disposition | Evidence for this revision |\n| --- | --- | --- |\n"
            + "\n".join(lines)
            + "\n\n"
            + gate
        ),
        "PREREG.json": encoded(
            {
                "law": "Mamenas–Visser",
                "official_public_m10_pin": OFFICIAL["published_m10_pin"],
                "local_nomination": OFFICIAL["proposed_local_law_release"],
                "uses": "Development and retrospective specificity tests",
                "new_confirmatory_preregistration": False,
                "held_inputs_used": False,
                "scope": info["remaining"],
                "study_designs": [
                    f"model/candidate_laws/mamenas_visser/openwave/{p}/DESIGN.md"
                    for p in info["studies"]
                ],
            }
        ),
        "RECEIPT.json": encoded(
            {
                "row": row,
                "official_criterion": criterion,
                "official_cell": official,
                "local_grade": info["grade"],
                "verdict": "HOLD",
                "source_zip_sha256": science,
                "earlier_zip_sha256": BASELINE["rows"][row]["sha256"],
                "study_paths": info["studies"],
                "measured": info["cell"],
                "remaining": info["remaining"],
            }
        ),
    }
    doc["RECOVER.md"] = (HERE / "RECOVER.md").read_bytes()
    doc["PIN.md"] = fmt(
        f"# Candidate and immutable acquisition source\n\nThe published M10 pin is Interval Echo `{OFFICIAL['published_m10_pin']}`. The locally nominated Mamenas–Visser pin is `{OFFICIAL['proposed_local_law_release']}`. The historical declaration and change from the ancestor are in the [original pin record]({prior}PIN.md). The new measured source is bound by SHA-256 `{science}` of the shared scientific ZIP. The candidate implementation retains Git blob `431b490713c40f873d7d3041a211ae3030c5b2e7`. [Reconstruct the candidate and measurements](RECOVER.md) · [Input and receipt](RECEIPT.json)."
    )
    master = (
        RULES.read_text()
        .split("## 10. Mandatory submission checklist", 1)[1]
        .split("## 11.", 1)[0]
    )
    items = (
        master[master.index("- [ ] **A1.") :]
        .strip()
        .replace(
            "(../model/evaluation/openwave_criteria.json)",
            "(model/evaluation/openwave_criteria.json)",
        )
    )
    doc["CHECKLIST.md"] += fmt(
        "\n## Verbatim item definitions used in this decision\n\n"
        + re.sub(r"^- \[ \] ", "- ", items, flags=re.M)
    )
    if len(info["cell"].split()) > 65:
        raise ValueError(f"{row} proposed cell exceeds 65 words")
    script = '"""Replay this row from its original and follow-up measurement banks."""\nimport subprocess\nimport sys\nfrom pathlib import Path\n\nroot = Path(__file__).resolve().parent\n'
    scripts = ["previous/headline.py"] + [
        "model/candidate_laws/mamenas_visser/openwave/" + path + "/headline.py"
        for path in info["studies"]
    ]
    script += (
        "for name in "
        + repr(scripts)
        + ":\n    path = root / name\n    subprocess.run([sys.executable, '-I', '-B', str(path)], cwd=path.parent, check=True, timeout=55)\n"
    )
    doc["headline.py"] = script.encode()
    return doc


def payload(config):
    science = sha((HERE / "SCIENCE.zip").read_bytes())
    with ZipFile(HERE / "SCIENCE.zip") as z:
        if z.read("INDEX.json") != (HERE / "SCIENCE.json").read_bytes():
            raise ValueError(
                "Scientific source index disagrees with the acquisition kit"
            )
    inventory = rd(HERE / "SCIENCE.json")["files_sha256"]
    banks, row_data = {}, {}
    for row, info in config["rows"].items():
        files = originals(row)
        docs = dossier(row, info, science, files)
        files.update(docs)
        for name in (
            "docs/OPENWAVE_SUBMISSION_GUIDELINES.md",
            "model/evaluation/openwave_criteria.json",
            "model/candidate_laws/mamenas_visser/SPEC.md",
            "model/candidate_laws/mamenas_visser/candidate.py",
        ):
            data = (RER / name).read_bytes()
            if sha(data) != inventory[name]:
                raise ValueError(f"Common source changed: {name}")
            files[name] = data
        for study in info["studies"]:
            folder = OW / study
            if not (folder / "headline.py").is_file():
                raise ValueError(f"Missing bounded headline for {study}")
            for name, digest in inventory.items():
                if not Path(name).is_relative_to(folder.relative_to(RER)):
                    continue
                file = RER / name
                data = file.read_bytes()
                if sha(data) != digest:
                    raise ValueError(f"Input changed since scientific freeze: {name}")
                files[
                    "model/candidate_laws/mamenas_visser/openwave/"
                    + file.relative_to(OW).as_posix()
                ] = data
        banks[row] = files
        row_data[row] = {
            "sha256": sha(encoded({n: sha(b) for n, b in sorted(files.items())})),
            "documents_sha256": {n: sha(b) for n, b in sorted(docs.items())},
            "grade": info["grade"],
        }
    shared = {
        n: sha((HERE / n).read_bytes())
        for n in ("ROWS.json", "SCIENCE.json", "science.py", "assemble.py", "COVER.md")
    }
    return {
        "scientific_zip_sha256": science,
        "previous_delivery_sha256": sha((BASE / "DELIVERY.json").read_bytes()),
        "guidelines_sha256": sha(RULES.read_bytes()),
        "shared": shared,
        "rows": row_data,
    }, banks


def check_zip(path, row):
    with tempfile.TemporaryDirectory() as tmp, ZipFile(path) as z:
        if len(z.namelist()) != len(set(z.namelist())) or any(
            not n.startswith(row + "/") or ".." in Path(n).parts for n in z.namelist()
        ):
            raise ValueError("Invalid member paths")
        z.extractall(tmp)
        folder = Path(tmp) / row
        manifest = (folder / "MANIFEST.sha256").read_text().splitlines()
        expected = {line.split("  ", 1)[1]: line.split("  ", 1)[0] for line in manifest}
        if expected != {
            p.relative_to(folder).as_posix(): sha(p.read_bytes())
            for p in folder.rglob("*")
            if p.is_file() and p != folder / "MANIFEST.sha256"
        }:
            raise ValueError(f"{row} archive manifest changed")
        subprocess.run(
            [sys.executable, "-I", "-B", "headline.py"],
            cwd=folder,
            timeout=60,
            check=True,
            stdout=subprocess.DEVNULL,
        )


def emit(path, data, write):
    if write:
        save(path, data)
    elif path.read_bytes() != data:
        raise ValueError(f"Artifact differs from its sealed value: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--bind", action="store_true")
    mode.add_argument("--build", action="store_true")
    mode.add_argument(
        "--preview",
        type=Path,
        help="extract the input dossiers to a new directory for review",
    )
    args = parser.parse_args()
    config = rd(HERE / "ROWS.json")
    sealed, banks = payload(config)
    binding = encoded(sealed)
    emit(HERE / "PAYLOAD.json", binding, args.bind)
    if args.preview:
        args.preview.mkdir(parents=True, exist_ok=False)
        for row, files in banks.items():
            for name, data in files.items():
                save(args.preview / row / name, data)
        return
    if args.bind:
        print("Bound seven row-specific packets:", sha(binding))
        return
    review = rd(HERE / "REVIEW.json")
    if review["payload_sha256"] != sha(binding) or set(review["rows"]) != set(banks):
        raise ValueError("Review does not cover the current package")
    if review["report_sha256"] != sha((HERE / "REVIEW.md").read_bytes()):
        raise ValueError("The shared decision text changed")
    delivered = {}
    for row, files in banks.items():
        assessment = review["rows"][row]
        if (
            assessment["verdict"] != "HOLD"
            or assessment["payload_sha256"] != sealed["rows"][row]["sha256"]
        ):
            raise ValueError(f"{row} disposition is unbound")
        identity = rd(HERE / "ROWS.json")["rows"][row]["grade"]
        if (
            identity != assessment["grade"]
            or rd(OW / "assessments.json")[row]["status"] != identity
        ):
            raise ValueError(f"{row} grade changed")
        for note in assessment["reports"]:
            file = HERE / note
            if (
                not file.resolve().is_relative_to(HERE / "reviews")
                or sha(file.read_bytes()) != review["review_files_sha256"][note]
            ):
                raise ValueError("Independent review changed")
            files[note] = file.read_bytes()
        links = " · ".join(
            "[" + note.split("/")[-1] + "](" + note + ")"
            for note in assessment["reports"]
        )
        files["G6.md"] = fmt(
            f"# {row} independent decision\n\n**{assessment['grade'].capitalize()} locally. Full-credit filing HOLD.** {config['rows'][row]['implication']}\n\n{config['rows'][row]['remaining']}\n\nThe reviewers bound the source study and the complete input packet. This dossier has SHA-256 `{assessment['payload_sha256']}` before adding the independent review. The common decision and all input identities are in the [signed machine record](REVIEW.json). The independent scientific and filing reviews are included here. {links} · [Complete official checklist](CHECKLIST.md)."
        )
        files["REVIEW.json"] = (HERE / "REVIEW.json").read_bytes()
        cover = (HERE / "COVER.md").read_text()
        for original, bundled in {
            "../electron_submission/PIN.md": "PIN.md",
            "../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md": "docs/OPENWAVE_SUBMISSION_GUIDELINES.md",
            "../electron_submission/REVIEW.md": "previous/model/candidate_laws/mamenas_visser/openwave/electron_submission/REVIEW.md",
        }.items():
            cover = cover.replace("(" + original + ")", "(" + bundled + ")")
        files["COVER.md"] = cover.encode()
        files["MANIFEST.sha256"] = "".join(
            f"{sha(b)}  {n}\n" for n, b in sorted(files.items())
        ).encode()
        out = STAGE / ("row_" + row[-2:]) / "followup_01" / (row + ".zip")
        archive = archive_bytes(
            {row + "/" + name: data for name, data in files.items()}
        )
        emit(out, archive, args.build)
        summary = f"# {row} Mamenas–Visser review\n\n{config['rows'][row]['cell']}\n\nLocal grade **{identity}** and full filing **HOLD**. Download and extract the [offline packet]({row}.zip), then run `python3 -I -B headline.py` inside `{row}`. [Local observer Atlas](http://127.0.0.1:8765/#particles/e) · [Scientific and filing review](../../../../model/candidate_laws/mamenas_visser/openwave/electron_followup/README.md)\n"
        emit(out.parent / "README.md", summary.encode(), args.build)
        check_zip(out, row)
        delivered[row] = {
            "archive": out.relative_to(RER).as_posix(),
            "sha256": sha(archive),
            "bytes": len(archive),
            "packet_sha256": assessment["payload_sha256"],
        }
        print(row, "verified isolated archive", flush=True)
    emit(
        HERE / "DELIVERY.json",
        encoded(
            {
                "rows": delivered,
                "payload_sha256": sha(binding),
                "scientific_zip_sha256": sealed["scientific_zip_sha256"],
                "review_sha256": sha((HERE / "REVIEW.json").read_bytes()),
            }
        ),
        args.build,
    )


if __name__ == "__main__":
    main()
