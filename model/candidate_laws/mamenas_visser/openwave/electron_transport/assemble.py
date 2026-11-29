"""Stage the seven local OpenWave packets from the reviewed transport experiments."""

import argparse
import json
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.electron_observations import (
    assemble as previous,
)

form = previous.form
science = previous.science
HERE = Path(__file__).resolve().parent
OW = HERE.parent
EDITION = "transport_01"


def prepare(settings):
    # Use the preceding packet schema and preserve every byte of its reviewed archive.
    previous.HERE = HERE
    previous.FORMER = OW / "electron_observations"
    previous.CODES = {n: s["terms"] for n, s in settings["studies"].items()}
    payload, bank = previous.payload_and_rows(settings)
    for row, files in bank.items():
        spec = settings["rows"][row]
        prereg = json.loads(files["PREREG.json"])
        prereg["designs"] = [
            f"{form.PREFIX}/{name}/{design}"
            for name in [spec["study"], *spec["support"]]
            for design in settings["studies"][name]["designs"]
        ]
        if any(n not in files for n in prereg["designs"]):
            raise ValueError(f"Missing acquisition design in {row}")
        files["PREREG.json"] = science.encoded(prereg)
        payload["rows"][row] = form.sha(
            science.encoded({k: form.sha(v) for k, v in sorted(files.items())})
        )
    return payload, bank


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    for name in ("science", "bind", "build", "check"):
        mode.add_argument("--" + name, action="store_true")
    args = parser.parse_args()
    settings = form.load(HERE / "ROWS.json")
    if args.science:
        form.HERE = HERE
        form.frozen_science(settings["studies"])
        return
    payload, bank = prepare(settings)
    binding = science.encoded(payload)
    form.record(HERE / "PAYLOAD.json", binding, args.bind)
    if args.bind:
        return

    review_path = HERE / "REVIEW.json"
    reviews = form.load(review_path)
    if reviews["payload_sha256"] != form.sha(binding):
        raise ValueError("The independent verdict applies to a different packet")
    grades = form.load(OW / "assessments.json")
    index = {}
    for row, files in bank.items():
        decision, spec = reviews["rows"][row], settings["rows"][row]
        if (
            decision["packet_sha256"] != payload["rows"][row]
            or decision["grade"] != spec["grade"]
            or decision["grade"] != grades[row]["status"]
            or decision["verdict"] != "HOLD"
        ):
            raise ValueError(f"Inconsistent reviewed decision on {row}")
        for name in decision["reports"]:
            if not Path(name).is_relative_to("reviews") or ".." in Path(name).parts:
                raise ValueError(f"Invalid review path {name}")
            data = (HERE / name).read_bytes()
            if form.sha(data) != reviews["report_sha256"][name]:
                raise ValueError(f"Independent review changed after verdict {name}")
            files[name] = data
        links = " · ".join(
            f"[{Path(n).stem.replace('_', ' ')}]({n})" for n in decision["reports"]
        )
        files["REVIEW.md"] = form.lines(
            f"# {row} independent local decision\n\n{decision['finding']}\n\n"
            f"The assessed packet has SHA-256 {decision['packet_sha256']}. "
            f"The full-credit filing decision is HOLD.\n\n{links} · [Bound decision](REVIEW.json)"
        )
        files["REVIEW.json"] = review_path.read_bytes()
        files["MANIFEST.sha256"] = "".join(
            f"{form.sha(b)}  {n}\n" for n, b in sorted(files.items())
        ).encode()
        archive = science.archive_bytes({row + "/" + n: b for n, b in files.items()})
        directory = form.STAGE / ("row_" + row[-2:]) / EDITION
        path = directory / (row + ".zip")
        form.record(path, archive, args.build)
        form.old.check_zip(path, row)
        intro = form.lines(
            f"# {row} Mamenas–Visser review\n\n{spec['cell']}\n\n"
            f"Local grade **{spec['grade']}**. Full-credit filing **HOLD**. "
            f"[Download row packet]({row}.zip) · [Evidence and reviews](../../../../{form.PREFIX}/electron_transport/README.md)"
        )
        form.record(directory / "README.md", intro, args.build)
        index[row] = {
            "archive": path.relative_to(form.RER).as_posix(),
            "sha256": form.sha(archive),
            "bytes": len(archive),
            "packet_sha256": payload["rows"][row],
        }
        print(row, "passed extracted replay", flush=True)
    form.record(
        HERE / "DELIVERY.json",
        science.encoded(
            dict(
                rows=index,
                payload_sha256=form.sha(binding),
                scientific_zip_sha256=payload["scientific_zip_sha256"],
                review_sha256=form.sha(review_path.read_bytes()),
            )
        ),
        args.build,
    )


if __name__ == "__main__":
    main()
