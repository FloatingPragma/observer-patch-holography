"""Independently check all seven local HOLD archives against the scientific and historical inputs."""

import argparse
import json
from hashlib import sha256
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
OW = ROOT.parent
RER = OW.parents[3]
CODES = {
    f"{group}{number}"
    for group, n in zip("ABCDEF", (7, 6, 7, 6, 6, 4))
    for number in range(1, n + 1)
}
STUDIES = (
    "row_01/charge_closure",
    "row_02/rest_clock_closure",
    "row_02/rest_clock_closure",
    "row_04/number_closure",
    *("row_06/field_readout_closure",) * 3,
)
GRADES = ("partial", "partial", "partial", "demonstrated", "open", "open", "open")


def check(ok, what):
    if not ok:
        raise ValueError(what)


def digest(data):
    return sha256(data).hexdigest()


def contents(path):
    return json.loads(path.read_bytes())


def archive_contents(path):
    with ZipFile(path) as z:
        names = z.namelist()
        check(
            len(names) == len(set(names))
            and all(
                not PurePosixPath(n).is_absolute()
                and ".." not in PurePosixPath(n).parts
                and not n.endswith("/")
                for n in names
            ),
            str(path),
        )
        return {n: z.read(n) for n in names}


def science(config, payload):
    index = contents(ROOT / "SCIENCE.json")
    kit = archive_contents(ROOT / "SCIENCE.zip")
    kit_hash = digest((ROOT / "SCIENCE.zip").read_bytes())
    check(kit_hash == payload["scientific_zip_sha256"], "scientific archive digest")
    check(kit["INDEX.json"] == (ROOT / "SCIENCE.json").read_bytes(), "scientific index")
    check(
        digest(kit["BASELINE.json"]) == index["baseline_inventory_sha256"]
        and digest(kit["SCIENCE.bundle"]) == index["baseline_bundle_sha256"],
        "archived baseline components",
    )
    check(
        set(index["studies"]) == set(STUDIES) == set(config["studies"]),
        "study definitions",
    )
    for name in index["overlay"]:
        data = kit["overlay/" + name]
        check(
            digest(data) == index["files_sha256"][name]
            and data == (RER / name).read_bytes(),
            name,
        )
    check(
        index["law_git_blob"] == "431b490713c40f873d7d3041a211ae3030c5b2e7", "law blob"
    )
    for name, c in payload["shared_sha256"].items():
        check(digest((ROOT / name).read_bytes()) == c, name)
    return kit_hash


def inspect(row, config, packet, prior, official, payload, reviews):
    entry = config["rows"][row]
    check(all(n.startswith(row + "/") for n in packet), row + " archive root")
    files = {n[len(row) + 1 :]: b for n, b in packet.items()}
    previous = {
        n[len("previous/") :]: b for n, b in files.items() if n.startswith("previous/")
    }
    check(
        {row + "/" + n: b for n, b in previous.items()} == prior,
        row + " previous bytes",
    )
    manifest = {
        n: h
        for h, n in (
            line.split("  ", 1)
            for line in files["MANIFEST.sha256"].decode().splitlines()
        )
    }
    check(
        manifest == {n: digest(b) for n, b in files.items() if n != "MANIFEST.sha256"},
        row + " file coverage",
    )
    exclusions = {
        "REVIEW.md",
        "REVIEW.json",
        "MANIFEST.sha256",
        *reviews["rows"][row]["reports"],
    }
    bound = {n: digest(b) for n, b in files.items() if n not in exclusions}
    source = (
        json.dumps(bound, ensure_ascii=False, sort_keys=True, indent=2) + "\n"
    ).encode()
    check(
        digest(source) == payload["rows"][row] == reviews["rows"][row]["packet_sha256"],
        row + " input signature",
    )
    receipt = json.loads(files["RECEIPT.json"])
    check(
        receipt["official_criterion"] == official["rows"][row]["simplest_test"],
        row + " official text",
    )
    check(
        receipt["local_grade"] == entry["grade"]
        and receipt["full_credit"] == "HOLD"
        and reviews["rows"][row]["verdict"] == "HOLD",
        row + " decisions",
    )
    check(
        files["CELL.md"].decode().strip() == entry["cell"]
        and len(entry["cell"].split()) <= 65,
        row + " cell",
    )
    code_status = dict(
        re.findall(
            r"^\| ([A-F]\d) · [^|]+\| ([A-Z/]+) \|",
            files["CHECKLIST.md"].decode(),
            re.M,
        )
    )
    check(
        set(code_status) == CODES
        and code_status["A6"] in {"OPEN", "FAIL"}
        and all(code_status[c] == "OPEN" for c in ("D3", "F2", "F3", "F4")),
        row + " whole checklist or filing gates",
    )
    flags = json.loads(files["PREREG.json"])
    check(
        flags["held_inputs_used"] is False
        and flags["public_preregistration_before_new_acquisition"] is False,
        row + " timing",
    )
    root_rel = (OW / entry["study"]).relative_to(RER)
    check(
        all(
            files[str(root_rel / p.name)] == p.read_bytes()
            for p in (OW / entry["study"]).iterdir()
            if p.is_file()
        ),
        row + " scientific evidence binding",
    )
    check(
        "Interval Echo" in files["PIN.md"].decode()
        and official["published_m10_pin"] in files["PIN.md"].decode(),
        row + " pin separation",
    )
    current = files["README.md"].decode()
    targets = re.findall(r"\[[^\]]+\]\(([^)]+)\)", current)
    check(
        all(t in files for t in targets if not t.startswith("https://")),
        row + " entrypoint links",
    )
    for path in reviews["rows"][row]["reports"]:
        check(
            digest(files[path]) == reviews["report_sha256"][path]
            and files[path] == (ROOT / path).read_bytes(),
            row + " review " + path,
        )
    return files


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--preflight", action="store_true")
    p.add_argument(
        "--replay",
        action="store_true",
        help="Extract each final packet and run its complete offline headline.",
    )
    args = p.parse_args()
    config, payload = contents(ROOT / "ROWS.json"), contents(ROOT / "PAYLOAD.json")
    official = contents(OW / "electron_submission/UPSTREAM.json")
    old = contents(OW / "electron_followup/DELIVERY.json")
    kit_hash = science(config, payload)
    rows = tuple(f"OW-{k:02d}" for k in range(1, 8))
    check(set(config["rows"]) == set(rows), "seven electron rows")
    for k, row in enumerate(rows):
        v = config["rows"][row]
        check(
            (v["grade"], v["study"]) == (GRADES[k], STUDIES[k])
            and len(v["cell"].split()) <= 65,
            row,
        )
    print(
        "Bound scientific archive, seven source-specific criteria, grades and candidate",
        kit_hash,
    )
    if args.preflight:
        return
    release, reviews = contents(ROOT / "DELIVERY.json"), contents(ROOT / "REVIEW.json")
    check(
        release["scientific_zip_sha256"] == kit_hash
        and release["payload_sha256"]
        == digest((ROOT / "PAYLOAD.json").read_bytes())
        == reviews["payload_sha256"]
        and release["review_sha256"] == digest((ROOT / "REVIEW.json").read_bytes()),
        "release signature",
    )
    check(
        set(release["rows"]) == set(rows) and set(reviews["rows"]) == set(rows),
        "release scope",
    )
    for row in rows:
        entry, old_entry = release["rows"][row], old["rows"][row]
        path, preceding = (RER / d["archive"] for d in (entry, old_entry))
        check(
            digest(path.read_bytes()) == entry["sha256"]
            and digest(preceding.read_bytes()) == old_entry["sha256"],
            row + " stored zip digest",
        )
        check(
            path.relative_to(RER).parts[:2] == ("openwave", "mamenas_visser")
            and path.stat().st_size == entry["bytes"],
            row + " delivery path and length",
        )
        packet = inspect(
            row,
            config,
            archive_contents(path),
            archive_contents(preceding),
            official,
            payload,
            reviews,
        )
        elapsed = 0.0
        if args.replay:
            with TemporaryDirectory() as tmp:
                root = Path(tmp) / row
                for name, b in packet.items():
                    dest = root / name
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_bytes(b)
                start = monotonic()
                subprocess.run(
                    [sys.executable, "-I", "-B", "headline.py"],
                    cwd=root,
                    capture_output=True,
                    timeout=60,
                    check=True,
                )
                elapsed = monotonic() - start
        print(
            f"{row} SHA-256 {entry['sha256']}, {len(packet)} members, replay {elapsed:.2f}s"
        )


if __name__ == "__main__":
    main()
