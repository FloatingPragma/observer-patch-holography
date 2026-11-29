"""Check the new seven local electron packets and their complete preceding release."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import log, sqrt
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parents[1]
OW = HERE.parent
RER = OW.parents[3]
ROWS = tuple(f"OW-{n:02d}" for n in range(1, 8))
SOURCES = (
    "row_01/conserved_transport",
    "row_02/rest_reference",
    "row_02/rest_reference",
    "row_04/sphere_coincidence",
    *("row_06/dark_shell",) * 3,
)
CHARGED = "row_06/charged_singleton"
SUPPORT = {
    "OW-01": ["row_04/sphere_coincidence", CHARGED],
    "OW-03": ["row_04/sphere_coincidence", CHARGED],
    "OW-04": ["row_06/dark_shell", CHARGED],
    "OW-05": ["row_01/conserved_transport"],
    "OW-06": ["row_01/conserved_transport", CHARGED],
    "OW-07": ["row_01/conserved_transport"],
}
GRADES = ("partial", "partial", "partial", "demonstrated", "open", "open", "open")
DRAFT_MARKS = ("⚠️", "🚧", "🚧", "⚠️", "🚧", "🚧", "🚧")
CODES = {
    f"{c}{k}"
    for c, n in zip("ABCDEF", (7, 6, 7, 6, 6, 4), strict=True)
    for k in range(1, n + 1)
}


def check(flag, reason):
    if not flag:
        raise ValueError(reason)


def sha(b):
    return sha256(b).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def unpack(p):
    with ZipFile(p) as zipfile:
        names = zipfile.namelist()
        check(
            len(set(names)) == len(names)
            and all(
                not PurePosixPath(n).is_absolute()
                and ".." not in PurePosixPath(n).parts
                and not n.endswith("/")
                for n in names
            ),
            str(p),
        )
        return {n: zipfile.read(n) for n in names}


def bound(ds):
    return sha(
        (json.dumps(ds, sort_keys=True, ensure_ascii=False, indent=2) + "\n").encode()
    )


def deposited_previous(row, member):
    """Recover the individually deposited preceding row ZIP from its nested member bytes."""
    prefix = row + "/previous/"
    members = {
        row + "/" + n.removeprefix(prefix): b
        for n, b in member.items()
        if n.startswith(prefix)
    }
    archive = BytesIO()
    with ZipFile(archive, "w") as out:
        for name, content in sorted(members.items()):
            info = ZipInfo(name, (2026, 11, 29, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            out.writestr(info, content, compress_type=ZIP_DEFLATED, compresslevel=7)
    return members, sha(archive.getvalue())


def repeat_crossed_with_sector_receipt():
    """A comparison of two distinct launch subjects, using an exact address-basis density."""
    size = 12
    transposition = [1, 0, *range(2, size)]
    initial = [[Fraction(1, size) for _ in range(size)] for _ in range(size)]
    for has_electric_unit, expected in ((False, Fraction(0)), (True, Fraction(1, 12))):
        flags = [
            (has_electric_unit and i == 0, has_electric_unit and i == 1)
            for i in range(size)
        ]
        # All sites in the actual angular sample have sector zero. In the changed preparation,
        # the sector read distinguishes a unit sitting on either addressed endpoint.
        exchange_mean = sum(
            initial[i][j] for i, j in enumerate(transposition) if flags[i] == flags[j]
        )
        check(
            (1 - exchange_mean) / 2 == expected,
            "marked versus unmarked dark-shell transfer",
        )
    return Fraction(1, 12)


def charged_timing():
    """Test the second mixed-contact comparison against independently acquired sphere records."""

    def records(study):
        with gzip.open(OW / study / "counts.json.gz", "rt") as counts:
            return json.load(counts)

    sphere, mixed = records("row_04/sphere_coincidence"), records(CHARGED)
    names = sorted(mixed["sources"])
    common = sorted(set(sphere["stops"]) & set(mixed["exposures"]))
    failures = {"matched": 0, "cyclic": 0, "idle": 0}
    pairs = len(names) * len(common) * 2
    n, m = mixed["starts"], sphere["shots"]
    comparisons = pairs * len(failures)
    # Two-sample Hoeffding and union bound; cases may share a station/reused source bank.
    radius = sqrt((1 / n + 1 / m) * log(2 * comparisons / 0.01) / 2)
    widest = 0
    for i, source in enumerate(names):
        wrong_donor = names[(i + 1) % len(names)]
        for t in common:
            arm = f"native/{t}"
            for k, lab in enumerate(mixed["sources"][source]["readings"][arm]):
                bins = lab["pair"]
                observed = sum(v for j, v in enumerate(bins) if (j // 4) % 2) / n
                centers = {
                    kind: sum(sphere["panels"][donor][arm][1 - k][9:18]) / m
                    for kind, donor in (("matched", source), ("cyclic", wrong_donor))
                }
                centers["idle"] = 0.0
                widest = max(widest, abs(observed - centers["matched"]))
                for label, center in centers.items():
                    failures[label] += abs(observed - center) > radius
    check(
        pairs == 220 and failures == {"matched": 0, "cyclic": 130, "idle": 132},
        "independent transport of timing to a one-charge mixed-contact source",
    )
    print(
        f"Independent charged timing: {pairs} crossed-station comparisons, "
        f"largest difference {widest:.9f} and simultaneous radius {radius:.9f}."
    )


def preflight():
    repeat_crossed_with_sector_receipt()
    charged_timing()
    payload = read(HERE / "PAYLOAD.json")
    study = read(HERE / "SCIENCE.json")
    source = unpack(HERE / "SCIENCE.zip")
    check(
        sha((HERE / "SCIENCE.zip").read_bytes()) == payload["scientific_zip_sha256"],
        "scientific ZIP",
    )
    check(
        source["INDEX.json"] == (HERE / "SCIENCE.json").read_bytes(),
        "scientific inventory bytes",
    )
    check(
        sha(source["SCIENCE.bundle"]) == study["baseline_bundle_sha256"]
        and sha(source["BASELINE.json"]) == study["baseline_inventory_sha256"],
        "historical scientific custody",
    )
    for name in study["overlay"]:
        native_file = RER / name
        check(
            sha(source["overlay/" + name]) == study["files_sha256"][name]
            and (
                not native_file.exists()
                or source["overlay/" + name] == native_file.read_bytes()
            ),
            name,
        )
    check(
        study["law_git_blob"] == "431b490713c40f873d7d3041a211ae3030c5b2e7", "candidate"
    )
    for n, h in payload["shared_sha256"].items():
        check(sha((HERE / n).read_bytes()) == h, n)
    config = read(HERE / "ROWS.json")
    official = read(OW / "electron_submission/UPSTREAM.json")
    check(
        set(config["rows"]) == set(ROWS)
        and set(study["studies"]) == {*SOURCES, CHARGED},
        "seven rows, five studies",
    )
    for i, row in enumerate(ROWS):
        v = config["rows"][row]
        check(
            (v["grade"], v["study"], v.get("support", []))
            == (GRADES[i], SOURCES[i], SUPPORT.get(row, []))
            and v["draft_mark"] == DRAFT_MARKS[i]
            and len(v["cell"].split()) <= 65,
            row + " scope",
        )
        expected = "⚠️" if row == "OW-04" else "🚧"
        check(
            official["rows"][row]["official_cell"].startswith(expected),
            row + " public M10 mark",
        )
    print(
        "Registered candidate and seven pre-review packets",
        sha((HERE / "PAYLOAD.json").read_bytes()),
    )
    return config, payload, official


def row_check(row, member, old, config, old_digest, official, payload, review):
    check(all(n.startswith(row + "/") for n in member), row + " path")
    f = {n[len(row) + 1 :]: b for n, b in member.items()}
    earlier = {
        row + "/" + n.removeprefix("previous/"): b
        for n, b in f.items()
        if n.startswith("previous/")
    }
    check(earlier == old, row + " exact previous packet")
    manifest = {
        n: h
        for h, n in (
            line.split("  ", 1) for line in f["MANIFEST.sha256"].decode().splitlines()
        )
    }
    check(
        manifest == {n: sha(b) for n, b in f.items() if n != "MANIFEST.sha256"},
        row + " all members",
    )
    decision = review["rows"][row]
    excluded = {"MANIFEST.sha256", "REVIEW.md", "REVIEW.json", *decision["reports"]}
    check(
        bound({n: sha(b) for n, b in f.items() if n not in excluded})
        == payload["rows"][row]
        == decision["packet_sha256"],
        row + " pre-review binding",
    )
    check(
        f["REVIEW.json"] == (HERE / "REVIEW.json").read_bytes()
        and decision["verdict"] == "HOLD",
        row + " review",
    )
    for n in decision["reports"]:
        check(
            f[n] == (HERE / n).read_bytes() and sha(f[n]) == review["report_sha256"][n],
            n,
        )
    r = json.loads(f["RECEIPT.json"])
    check(
        r["official_criterion"] == official["rows"][row]["simplest_test"]
        and r["full_credit"] == "HOLD"
        and r["local_grade"] == config["grade"]
        and r["suggested_mark_if_assessed"] == DRAFT_MARKS[ROWS.index(row)]
        and r["current_studies"] == [config["study"], *config.get("support", [])]
        and r["previous_zip_sha256"] == old_digest,
        row + " official criterion and scoped decision",
    )
    flags = json.loads(f["PREREG.json"])
    check(
        flags["held_inputs_used"] is False
        and flags["public_preregistration_before_new_acquisition"] is False,
        row + " development chronology",
    )
    attached = [config["study"], *config.get("support", [])]
    for d in attached:
        for p in (OW / d).iterdir():
            if p.is_file():
                check(
                    f[p.relative_to(RER).as_posix()] == p.read_bytes(),
                    row + " attached research " + p.name,
                )
    method = f["METHOD_NOTE.md"].decode()
    paragraphs = method.split("\n\n")
    check(
        paragraphs[1].startswith("$$\n" + config["equation"] + "\n$$")
        and any(para.startswith("**Scope**:") for para in paragraphs)
        and config["remaining"] in paragraphs,
        row + " G5 equation and scope",
    )
    mapping = re.findall(r"^\| \[([^]]+)\]\(([^)]+)\) \| ([^|]+) \|$", method, re.M)
    mapped = set()
    for name, path, meaning in mapping:
        check(
            path in f and f"def {name}(".encode() in f[path] and meaning.strip(),
            row + " G5 registered source mapping " + name,
        )
        mapped.add(str(Path(path).parent))
    check(
        mapped == {(OW / d).relative_to(RER).as_posix() for d in attached},
        row + " primary and supporting method maps",
    )
    cell = f["CELL.md"].decode().strip().splitlines()
    check(
        cell[0] == DRAFT_MARKS[ROWS.index(row)] + " " + config["cell"],
        row + " draft cell",
    )
    cell_targets = re.findall(r"\]\(([^)]+)\)", "\n".join(cell[1:]))
    check(
        set(cell_targets)
        == {(OW / d / "README.md").relative_to(RER).as_posix() for d in attached}
        and all(n in f for n in cell_targets),
        row + " cell evidence links",
    )
    checklist = f["CHECKLIST.md"].decode()
    codes = dict(re.findall(r"^\| ([A-F]\d) · [^|]+\| ([A-Z/]+) \|", checklist, re.M))
    check(
        set(codes) == CODES
        and codes["A6"] in ("OPEN", "FAIL")
        and all(codes[k] == "OPEN" for k in ("D3", "F2", "F3", "F4")),
        row + " filing checklist",
    )
    check(
        "Interval Echo" in f["PIN.md"].decode()
        and official["published_m10_pin"] in f["PIN.md"].decode(),
        row + " published pin belongs to competing law",
    )
    return f


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preflight", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    config, payload, official = preflight()
    if args.preflight:
        return
    bundle, review = read(HERE / "DELIVERY.json"), read(HERE / "REVIEW.json")
    prev = read(OW / "electron_closure/DELIVERY.json")
    check(
        set(bundle["rows"]) == set(ROWS) == set(review["rows"]),
        "scope of final decisions",
    )
    check(
        bundle["review_sha256"] == sha((HERE / "REVIEW.json").read_bytes())
        and bundle["payload_sha256"]
        == sha((HERE / "PAYLOAD.json").read_bytes())
        == review["payload_sha256"]
        and bundle["scientific_zip_sha256"] == payload["scientific_zip_sha256"],
        "final release binding",
    )
    for row in ROWS:
        a, b = bundle["rows"][row], prev["rows"][row]
        current, previous = (RER / e["archive"] for e in (a, b))
        members = unpack(current)
        old_files, deposited_hash = deposited_previous(row, members)
        check(
            sha(current.read_bytes()) == a["sha256"]
            and deposited_hash == b["sha256"]
            and (not previous.exists() or sha(previous.read_bytes()) == b["sha256"])
            and a["packet_sha256"] == payload["rows"][row]
            and a["bytes"] == current.stat().st_size,
            row + " archive bytes",
        )
        f = row_check(
            row,
            members,
            old_files,
            config["rows"][row],
            b["sha256"],
            official,
            payload,
            review,
        )
        seconds = 0
        if args.replay:
            with TemporaryDirectory() as tmp:
                root = Path(tmp) / row
                for name, data in f.items():
                    p = root / name
                    p.parent.mkdir(exist_ok=True, parents=True)
                    p.write_bytes(data)
                start = monotonic()
                subprocess.run(
                    [sys.executable, "-I", "-B", "headline.py"],
                    cwd=root,
                    timeout=60,
                    capture_output=True,
                    check=True,
                )
                seconds = monotonic() - start
        print(row, a["sha256"], len(f), f"{seconds:.2f}s")


if __name__ == "__main__":
    main()
