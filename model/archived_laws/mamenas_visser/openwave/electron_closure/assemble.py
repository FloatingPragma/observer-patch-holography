"""Bind the new scientific inputs and build locally reviewable OpenWave HOLD packets."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from zipfile import ZipFile

from model.candidate_laws.mamenas_visser.openwave.electron_followup import (
    assemble as old,
)
from model.candidate_laws.mamenas_visser.openwave.electron_followup import science


HERE = Path(__file__).resolve().parent
OW = HERE.parent
RER = HERE.parents[4]
PREFIX = OW.relative_to(RER).as_posix()
PRIOR = OW / "electron_followup"
MASTER = RER / "docs/OPENWAVE_SUBMISSION_GUIDELINES.md"
STAGE = RER / "openwave/mamenas_visser"
ROWS = tuple(f"OW-{i:02d}" for i in range(1, 8))


def load(path):
    return json.loads(path.read_bytes())


def sha(data):
    return sha256(data).hexdigest()


def lines(text):
    return (text.strip() + "\n").encode()


def frozen_science(studies):
    # The previous audited builder already traces scientific reads and supplies a clean Git recovery.
    # Its historical BASE stays fixed. Redirect only the output to this new immutable version.
    science.HERE = HERE
    science.bind({"studies": studies}, sys.executable)


def inherit(row, delivery):
    info = delivery["rows"][row]
    archive = RER / info["archive"]
    if sha(archive.read_bytes()) != info["sha256"]:
        raise ValueError(f"{row} preceding archive changed")
    prefix = row + "/"
    with ZipFile(archive) as z:
        items = {}
        for member in z.namelist():
            if not member.startswith(prefix) or ".." in Path(member).parts:
                raise ValueError(f"{row} invalid preceding path")
            items["previous/" + member[len(prefix) :]] = z.read(member)
        return items


def checklist(previous, entry):
    master = (
        MASTER.read_text()
        .split("## 10. Mandatory submission checklist", 1)[1]
        .split("## 11.", 1)[0]
    )
    definitions = master[master.index("- [ ] **A1.") :].strip()
    definitions = re.sub(r"^- \[ \] ", "- ", definitions, flags=re.M)
    result = []
    for item, title in old.codes():
        key = "| " + item + " · "
        row = next(
            line for line in previous.decode().splitlines() if line.startswith(key)
        )
        status = row.split("|")[2].strip()
        reason = "See the item-specific disposition in the [preceding checklist](previous/CHECKLIST.md)."
        if item in {"A2", "A3", "A4", "B4", "C1"}:
            reason = "Current measurement, controls and remaining premise appear in [the new assessment](CLAUSES.md)."
        if item == "A6":
            reason = entry["choice"]
        if item in {"D3", "F2", "F3", "F4"}:
            status = "OPEN"
            reason = {
                "D3": "Development data and a local prospective design. No public registration of these runs preceded acquisition.",
                "F2": "No outgoing platform change is proposed at the current scientific grade.",
                "F3": "The local review supports HOLD. A cleared full-credit outgoing claim is still open.",
                "F4": "The owner authorized local preparation and requested no PR.",
            }[item]
        result.append(f"| {item} · {title} | {status} | {reason} |")
    return lines(
        "# Full-credit checklist\n\nThe 36 individual dispositions apply to this local HOLD and its archived predecessor. See [the filing gates](GATES.md) and [the full historical rationales](previous/CHECKLIST.md).\n\n| Item | Status | Evidence |\n| --- | --- | --- |\n"
        + "\n".join(result)
        + "\n\n## Published definitions\n\n"
        + definitions.replace(
            "(../model/evaluation/openwave_criteria.json)",
            "(previous/model/evaluation/openwave_criteria.json)",
        )
    )


def make_payload(config):
    shape = load(HERE / "SCIENCE.json")
    kit_hash = sha((HERE / "SCIENCE.zip").read_bytes())
    with ZipFile(HERE / "SCIENCE.zip") as z:
        if z.read("INDEX.json") != (HERE / "SCIENCE.json").read_bytes():
            raise ValueError("Scientific inventory differs from the recovery kit")
    prev = load(PRIOR / "DELIVERY.json")
    official = old.OFFICIAL
    bank, ids = {}, {}
    for row in ROWS:
        spec = config["rows"][row]
        if len(spec["cell"].split()) > 65:
            raise ValueError(f"{row} cell too long")
        study = spec["study"]
        name = PREFIX + "/" + study
        files = inherit(row, prev)
        for path, digest in shape["files_sha256"].items():
            if path.startswith(name + "/"):
                data = (RER / path).read_bytes()
                if sha(data) != digest:
                    raise ValueError(f"Source changed since acquisition freeze: {path}")
                files[path] = data
        if name + "/headline.py" not in files or name + "/README.md" not in files:
            raise ValueError(f"{row} needs a bounded replay and scientific method")
        source = f"[Study, equations and instrument]({name}/README.md)"
        criterion = official["rows"][row]["simplest_test"]
        link = (
            official["upstream_sources"]["MODELS.md"]["url"]
            + "#L"
            + str(official["rows"][row]["criterion_line"])
        )
        files["CELL.md"] = lines(spec["cell"])
        files["CLAUSES.md"] = lines(
            f"# {row} criterion and evidence\n\n**{criterion}.** [Published row]({link})\n\n{spec['measured']}\n\n{spec['remaining']}\n\n{spec['choice']}\n\n{source} · [Earlier clause ledger](previous/CLAUSES.md)"
        )
        files["METHOD_NOTE.md"] = lines(
            f"# What the two observers compare\n\n$$\n{spec['equation']}\n$$\n\n{spec['measured']}\n\n{spec['control']}\n\n{spec['remaining']}\n\n{source} · [Original bank and operational map](previous/METHOD_NOTE.md)"
        )
        files["CONTROLS.md"] = lines(
            f"# Interventions and alternatives\n\n{spec['control']}\n\n{spec['choice']}\n\n{source} · [Preceding controls](previous/CONTROLS.md)"
        )
        files["CHECKLIST.md"] = checklist(files["previous/CHECKLIST.md"], spec)
        files["READOUTS.md"] = (HERE / "READOUTS.md").read_bytes()
        files["RECOVER.md"] = (HERE / "RECOVER.md").read_bytes()
        files["GATES.md"] = (HERE / "GATES.md").read_bytes()
        files["PIN.md"] = lines(
            f"# Mamenas–Visser nomination\n\nThe earlier pin declaration is included [in full](previous/PIN.md). The pinned candidate implementation is Git blob `{shape['law_git_blob']}`. This supplement is bound to shared scientific kit `{kit_hash}`. The published M10 entry concerns Interval Echo on `{official['published_m10_pin']}`.\n\n[Recovery](RECOVER.md)"
        )
        files["PREREG.json"] = science.encoded(
            {
                "row": row,
                "scope": "retrospective and development",
                "held_inputs_used": False,
                "public_preregistration_before_new_acquisition": False,
                "source": name + "/DESIGN.md",
            }
        )
        files["RECEIPT.json"] = science.encoded(
            {
                "row": row,
                "official_criterion": criterion,
                "local_grade": spec["grade"],
                "full_credit": "HOLD",
                "scientific_zip_sha256": kit_hash,
                "previous_zip_sha256": prev["rows"][row]["sha256"],
                "measured": spec["cell"],
                "remaining": spec["remaining"],
            }
        )
        files["README.md"] = lines(
            f"# {row} · {official['rows'][row]['title']}\n\n**{spec['grade'].capitalize()} locally. Full-credit filing HOLD.**\n\n{spec['cell']}\n\nExtract this archive and run `python3 -I -B headline.py` from its {row} folder. It runs the earlier checks and the current count or effect check with standard-library Python.\n\n{source} · [Clauses](CLAUSES.md) · [Method](METHOD_NOTE.md) · [Controls](CONTROLS.md) · [Decisions](CHECKLIST.md) · [Scientific review](REVIEW.md) · [Historical packet](previous/README.md)"
        )
        files["headline.py"] = lines(
            '"""Replay both archived evidence banks using standard-library Python."""\nimport subprocess\nimport sys\nfrom pathlib import Path\n\nroot = Path(__file__).resolve().parent\nfor script in '
            + repr(
                [
                    "previous/headline.py",
                    *[
                        name + "/" + f
                        for f in config["studies"][study].get(
                            "replays", ["headline.py"]
                        )
                    ],
                ]
            )
            + ':\n    path = root / script\n    subprocess.run([sys.executable, "-I", "-B", str(path)], cwd=path.parent, timeout=55, check=True)'
        )
        bank[row] = files
        ids[row] = sha(science.encoded({n: sha(b) for n, b in sorted(files.items())}))
    return {
        "rows": ids,
        "scientific_zip_sha256": kit_hash,
        "previous_delivery_sha256": sha((PRIOR / "DELIVERY.json").read_bytes()),
        "shared_sha256": {
            n: sha((HERE / n).read_bytes())
            for n in (
                "ROWS.json",
                "READOUTS.md",
                "RECOVER.md",
                "GATES.md",
                "assemble.py",
            )
        },
    }, bank


def record(path, data, write):
    if write:
        science.save(path, data)
    elif path.read_bytes() != data:
        raise ValueError(f"Frozen file differs: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--science", action="store_true")
    mode.add_argument("--bind", action="store_true")
    mode.add_argument("--build", action="store_true")
    args = parser.parse_args()
    config = load(HERE / "ROWS.json")
    if args.science:
        frozen_science(config["studies"])
        return
    payload, bank = make_payload(config)
    binding = science.encoded(payload)
    record(HERE / "PAYLOAD.json", binding, args.bind)
    if args.bind:
        return
    reviews = load(HERE / "REVIEW.json")
    if reviews["payload_sha256"] != sha(binding):
        raise ValueError("Independent decision is for different packet inputs")
    index = {}
    for row, files in bank.items():
        spec = config["rows"][row]
        decision = reviews["rows"][row]
        if (
            decision["packet_sha256"] != payload["rows"][row]
            or decision["verdict"] != "HOLD"
        ):
            raise ValueError(f"Unbound verdict for {row}")
        if load(OW / "assessments.json")[row]["status"] != spec["grade"]:
            raise ValueError(f"Local scorecard differs for {row}")
        for path in decision["reports"]:
            data = (HERE / path).read_bytes()
            if (
                sha(data) != reviews["report_sha256"][path]
                or not Path(path).is_relative_to("reviews")
                or ".." in Path(path).parts
            ):
                raise ValueError(f"Review changed: {path}")
            files[path] = data
        links = " · ".join(
            f"[{Path(p).stem.replace('_', ' ')}]({p})" for p in decision["reports"]
        )
        files["REVIEW.md"] = lines(
            f"# {row} local decision\n\n{decision['finding']}\n\nThe reviewed pre-verdict packet has SHA-256 `{decision['packet_sha256']}`. The outgoing full-credit verdict remains HOLD.\n\n{links} · [Binding](REVIEW.json)"
        )
        files["REVIEW.json"] = (HERE / "REVIEW.json").read_bytes()
        files["MANIFEST.sha256"] = "".join(
            f"{sha(b)}  {n}\n" for n, b in sorted(files.items())
        ).encode()
        archive = science.archive_bytes({row + "/" + n: b for n, b in files.items()})
        folder = STAGE / ("row_" + row[-2:]) / "closure_01"
        output = folder / (row + ".zip")
        record(output, archive, args.build)
        old.check_zip(output, row)
        intro = f"# {row} · Mamenas–Visser\n\n{spec['cell']}\n\nLocal grade **{spec['grade']}**. Full-credit filing **HOLD**. [Download the packet]({row}.zip) · [Study and decisions](../../../../{PREFIX}/electron_closure/README.md)\n"
        record(folder / "README.md", intro.encode(), args.build)
        index[row] = {
            "archive": output.relative_to(RER).as_posix(),
            "sha256": sha(archive),
            "bytes": len(archive),
            "packet_sha256": payload["rows"][row],
        }
        print(row, "passed extracted replay", flush=True)
    record(
        HERE / "DELIVERY.json",
        science.encoded(
            {
                "rows": index,
                "payload_sha256": sha(binding),
                "scientific_zip_sha256": payload["scientific_zip_sha256"],
                "review_sha256": sha((HERE / "REVIEW.json").read_bytes()),
            }
        ),
        args.build,
    )


if __name__ == "__main__":
    main()
