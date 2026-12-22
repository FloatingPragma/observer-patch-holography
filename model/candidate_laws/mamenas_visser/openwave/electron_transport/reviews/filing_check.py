"""Independent reader for the local seven-row electron transport release. Standard library only."""

import argparse
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import log, sqrt
from pathlib import Path, PurePosixPath
import re
import runpy
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parents[1]
OW = HERE.parent
ROOT = OW.parents[3]
PREVIOUS = OW / "electron_observations"
ROWS = tuple(f"OW-{n:02d}" for n in range(1, 8))
LEVEL = ("partial", "partial", "partial", "demonstrated", "open", "open", "open")
ICONS = ("⚠️", "🚧", "🚧", "⚠️", "🚧", "🚧", "🚧")
FLUX = "row_01/gauge_flux"
RECOIL = "row_02/charged_recoil"
CLOCK = "row_03/free_carried_clock"
STABILITY = "row_04/retained_parity"
RECEIVER = "row_05/charged_receiver"
EXCHANGE = "row_07/charged_exchange"
STUDIES = {FLUX, RECOIL, CLOCK, STABILITY, RECEIVER, EXCHANGE}
DESIGNS = {
    RECOIL: ("DESIGN.md", "STRUCTURE.md"),
    STABILITY: ("DESIGN.md", "PURITY_DESIGN.md", "ENVIRONMENT_DESIGN.md"),
    EXCHANGE: ("DESIGN.md", "ROUTE_DESIGN.md"),
}
ROW_STUDIES = (
    (FLUX,),
    (RECOIL,),
    (CLOCK, RECOIL),
    (STABILITY,),
    (RECEIVER,),
    (EXCHANGE, RECEIVER),
    (EXCHANGE,),
)
PREFIX = OW.relative_to(ROOT).as_posix() + "/"
OFFICIAL = "88bc21747808ac6acca23d35e8f2c2372a4906e5"
NATIVE = "431b490713c40f873d7d3041a211ae3030c5b2e7"
CODES = {
    f"{c}{i}" for c, n in zip("ABCDEF", (7, 6, 7, 6, 6, 4)) for i in range(1, n + 1)
}


def expect(condition, what):
    if not condition:
        raise ValueError(what)


def digest(value):
    return sha256(value).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def canonical(d):
    return (json.dumps(d, indent=2, ensure_ascii=False, sort_keys=True) + "\n").encode()


def negative_witness():
    with gzip.open(OW / EXCHANGE / "route_counts.json.gz", "rt") as f:
        raw = json.load(f)
    for frame, gate in (("fixed", 0.2494), ("transported", 0.3115)):
        lower = []
        for case in raw["sources"].values():
            for lab in case["tests"]["same_filled"]["panels"]:
                for direction in ("forward", "reverse"):
                    branches = lab["motion"][direction][frame][2]
                    negative = sum(count[1] for count in branches.values())
                    admitted = sum(sum(count) for count in branches.values())
                    eps = sqrt(log(2 * 176 / 0.01) / (2 * admitted))
                    lower.append((2 * (negative / admitted - eps) - 1) / 3)
        expect(
            len(lower) == 88 and min(lower) > gate, frame + " qutrit negativity witness"
        )
        print("Independent minimum certified negativity", frame, min(lower))


def imaginary_clock():
    """A separate calculation on the rank-three imaginary antisymmetric orbital block."""
    g = runpy.run_path(str(HERE / "reviews/flux_check.py"))
    size = 36

    def zeros():
        return [[0.0] * size for _ in range(size)]

    def prod(a, b):
        columns = list(zip(*b))
        return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]

    passive, active = zeros(), zeros()
    for edge in g["EDGES"]:
        for port in edge:
            for booking in (edge, edge[::-1]):
                for k in range(3):
                    axis = tuple(float(i == k) for i in range(3))
                    vector = g["vector"](g["turn"](*booking), axis)
                    for dest in edge:
                        passive[3 * dest + k][3 * port + k] += 1 / 20
                        for i, x in enumerate(vector):
                            active[3 * dest + i][3 * port + k] += x / 20
    encounter = [[(x + y) / 2 for x, y in zip(a, b)] for a, b in zip(active, passive)]
    negative = zeros()
    scaled = [[x / 2 for x in row] for row in active]
    for _ in range(46):
        negative = [[v + x for v, x in zip(a, b)] for a, b in zip(negative, scaled)]
        scaled = [[x / 2 for x in row] for row in prod(scaled, passive)]
    # The omitted geometric tail in infinity norm is at most sqrt(3) 2^-46.
    for name, t in (("encounter", encounter), ("negative", negative)):
        for _ in range(3):
            t = prod(t, t)
        norm = max(sum(abs(y) for y in x) for x in t)
        expect(norm < 0.97, name + " polarized orbital contraction")
        print("Independent eighth-step polarized norm", name, norm)


def members(path):
    with ZipFile(path) as arc:
        names = arc.namelist()
        expect(
            len(names) == len(set(names))
            and all(
                not PurePosixPath(x).is_absolute()
                and ".." not in PurePosixPath(x).parts
                and not x.endswith("/")
                for x in names
            ),
            str(path),
        )
        return {name: arc.read(name) for name in names}


def previous_zip(bank, row):
    buf = BytesIO()
    with ZipFile(buf, "w") as archive:
        for key, val in sorted(bank.items()):
            if key.startswith("previous/"):
                name = row + "/" + key.removeprefix("previous/")
                zi = ZipInfo(name, (2026, 11, 29, 0, 0, 0))
                zi.external_attr = 0o100644 << 16
                zi.create_system = 3
                archive.writestr(zi, val, compress_type=ZIP_DEFLATED, compresslevel=7)
    return buf.getvalue()


def manifest(files):
    for name in files:
        parts = PurePosixPath(name).parts
        if parts[-1] != "MANIFEST.sha256" or any(x != "previous" for x in parts[:-1]):
            continue
        base = name.removesuffix("MANIFEST.sha256")
        listed = {
            key: val
            for val, key in (
                line.split("  ", 1) for line in files[name].decode().splitlines()
            )
        }
        actual = {
            n[len(base) :]: digest(content)
            for n, content in files.items()
            if n.startswith(base) and n != name
        }
        expect(actual == listed, "nested package manifest " + base)


def preflight():
    negative_witness()
    imaginary_clock()
    conf = read(HERE / "ROWS.json")
    snapshot = read(HERE / "SCIENCE.json")
    payload = read(HERE / "PAYLOAD.json")
    public = read(OW / "electron_submission/UPSTREAM.json")
    before = read(PREVIOUS / "DELIVERY.json")
    expect(
        OFFICIAL in public["upstream_sources"]["MODELS.md"]["url"]
        and public["published_m10_pin"] == "09f062f77f7f540f2783f128ae6314c5d8b818ea"
        and public["published_m10_pin"] != NATIVE,
        "public criteria and distinct published candidate",
    )
    kit = members(HERE / "SCIENCE.zip")
    expect(
        kit["INDEX.json"] == (HERE / "SCIENCE.json").read_bytes()
        and digest((HERE / "SCIENCE.zip").read_bytes())
        == payload["scientific_zip_sha256"],
        "source-kit inventory",
    )
    expect(
        digest(kit["SCIENCE.bundle"]) == snapshot["baseline_bundle_sha256"]
        and digest(kit["BASELINE.json"]) == snapshot["baseline_inventory_sha256"]
        and snapshot["law_git_blob"] == NATIVE,
        "historical law and science",
    )
    for name in snapshot["overlay"]:
        value = kit["overlay/" + name]
        p = ROOT / name
        expect(
            digest(value) == snapshot["files_sha256"][name]
            and (not p.is_file() or value == p.read_bytes()),
            name,
        )
    expect(
        set(conf["studies"]) == set(snapshot["studies"]) == STUDIES
        and set(conf["rows"]) == set(payload["rows"]) == set(ROWS),
        "study scope",
    )
    for name, expected in payload["shared_sha256"].items():
        expect(digest((HERE / name).read_bytes()) == expected, name)
    expect(
        digest((PREVIOUS / "DELIVERY.json").read_bytes())
        == payload["previous_delivery_sha256"],
        "preceding delivery",
    )
    for i, row in enumerate(ROWS):
        v = conf["rows"][row]
        expect(
            v["grade"] == LEVEL[i]
            and v["draft_mark"] == ICONS[i]
            and len(v["cell"].split()) <= 65,
            row + " assessment",
        )
        active = [v["study"], *v.get("support", [])]
        expect(
            tuple(active) == ROW_STUDIES[i],
            row + " scientific sources",
        )
        expect(
            public["rows"][row]["official_cell"].startswith("⚠️" if i == 3 else "🚧"),
            row + " public grade",
        )
    print(
        "Scientific kit",
        payload["scientific_zip_sha256"],
        "inputs",
        len(snapshot["files_sha256"]),
        "overlay",
        len(snapshot["overlay"]),
    )
    print("Pre-verdict binding", digest((HERE / "PAYLOAD.json").read_bytes()))
    return conf, payload, public, before, snapshot


def verify_row(row, files, v, previous, official, binding, rj, science):
    manifest(files)
    hist = previous_zip(files, row)
    expect(digest(hist) == previous["sha256"], row + " exact whole inherited ZIP")
    prior = ROOT / previous["archive"]
    expect(not prior.exists() or prior.read_bytes() == hist, row + " local prior copy")
    rd = rj["rows"][row]
    expect(
        files["REVIEW.json"] == (HERE / "REVIEW.json").read_bytes()
        and rd["verdict"] == "HOLD"
        and rd["grade"] == v["grade"],
        row + " G6",
    )
    for report in rd["reports"]:
        expect(
            digest(files[report]) == rj["report_sha256"][report]
            and files[report] == (HERE / report).read_bytes(),
            report,
        )
    omitted = {"MANIFEST.sha256", "REVIEW.md", "REVIEW.json", *rd["reports"]}
    material = {k: digest(b) for k, b in files.items() if k not in omitted}
    expect(
        digest(canonical(material)) == rd["packet_sha256"] == binding,
        row + " original reviewed exact bytes",
    )
    receipt = json.loads(files["RECEIPT.json"])
    method = files["METHOD_NOTE.md"].decode()
    included = [v["study"], *v.get("support", [])]
    expect(
        receipt["official_criterion"] == official["rows"][row]["simplest_test"]
        and receipt["full_credit"] == "HOLD"
        and receipt["local_grade"] == v["grade"]
        and receipt["previous_zip_sha256"] == previous["sha256"]
        and receipt["current_studies"] == included
        and receipt["suggested_mark_if_assessed"] == v["draft_mark"],
        row + " criterion and receipt",
    )
    cell = files["CELL.md"].decode().strip().splitlines()
    expect(
        cell[0] == v["draft_mark"] + " " + v["cell"],
        row + " suggested mark and wording",
    )
    links = re.findall(r"\]\(([^)]+)\)", "\n".join(cell[1:]))
    expect(
        set(links) == {PREFIX + t + "/README.md" for t in included}
        and all(target in files for target in links),
        row + " source links",
    )
    paras = method.split("\n\n")
    expect(
        paras[1].strip() == "$$\n" + v["equation"] + "\n$$"
        and any(s.startswith("**Scope**:") for s in paras)
        and v["remaining"] in paras,
        row + " G5 terms and bounds",
    )
    table = re.findall(r"^\| \[([^]]+)\]\(([^)]+)\) \| ([^|]+) \|$", method, re.M)
    mapped = set()
    for symbol, code, quantity in table:
        expect(
            code in files
            and ("def " + symbol + "(").encode() in files[code]
            and quantity.strip(),
            symbol,
        )
        mapped.add(str(PurePosixPath(code).parent))
    expect(mapped == {PREFIX + t for t in included}, row + " all study symbols")
    designs = json.loads(files["PREREG.json"])
    expect(
        not designs["held_inputs_used"]
        and not designs["public_preregistration_before_new_acquisition"],
        row + " chronology",
    )
    for study in included:
        pre = PREFIX + study + "/"
        for name, h in science["files_sha256"].items():
            if name.startswith(pre):
                expect(name in files and digest(files[name]) == h, name)
    registered = {
        PREFIX + study + "/" + source
        for study in included
        for source in DESIGNS.get(study, ("DESIGN.md",))
    }
    expect(
        registered == set(designs["designs"]) and registered.issubset(files),
        row + " designs for every acquisition",
    )
    if EXCHANGE in included:
        expect(
            (PREFIX + EXCHANGE + "/route_headline.py").encode() in files["headline.py"],
            "second exchange replay",
        )
    codes = dict(
        re.findall(
            r"^\| ([A-F]\d) · [^|]+\| ([A-Z/]+) \|",
            files["CHECKLIST.md"].decode(),
            re.M,
        )
    )
    expect(
        set(codes) == CODES
        and codes["A6"] in ("FAIL", "OPEN")
        and all(codes[k] == "OPEN" for k in ("D3", "F2", "F3", "F4")),
        row + " checklist",
    )
    pin = files["PIN.md"].decode()
    expect(
        NATIVE in pin
        and "Interval Echo" in pin
        and official["published_m10_pin"] in pin,
        row + " G7 separate candidates",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preflight", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    config, binding, public, previous, science = preflight()
    if args.preflight:
        return
    delivered = read(HERE / "DELIVERY.json")
    review = read(HERE / "REVIEW.json")
    expect(
        set(delivered["rows"]) == set(review["rows"]) == set(ROWS),
        "all seven files present",
    )
    expect(
        delivered["review_sha256"] == digest((HERE / "REVIEW.json").read_bytes())
        and delivered["payload_sha256"]
        == review["payload_sha256"]
        == digest((HERE / "PAYLOAD.json").read_bytes())
        and delivered["scientific_zip_sha256"] == binding["scientific_zip_sha256"],
        "final decision binding",
    )
    for row in ROWS:
        item = delivered["rows"][row]
        path = ROOT / item["archive"]
        expect(
            path.parent.name == "transport_01"
            and path.stat().st_size == item["bytes"]
            and digest(path.read_bytes()) == item["sha256"]
            and item["packet_sha256"] == binding["rows"][row],
            row + " delivered ZIP",
        )
        raw = members(path)
        expect(all(n.startswith(row + "/") for n in raw), row + " archive root")
        files = {n[len(row) + 1 :]: v for n, v in raw.items()}
        verify_row(
            row,
            files,
            config["rows"][row],
            previous["rows"][row],
            public,
            binding["rows"][row],
            review,
            science,
        )
        duration = 0.0
        if args.replay:
            with TemporaryDirectory() as tmp:
                place = Path(tmp) / row
                for name, content in files.items():
                    dest = place / name
                    dest.parent.mkdir(exist_ok=True, parents=True)
                    dest.write_bytes(content)
                start = monotonic()
                run(
                    [sys.executable, "-I", "-B", "headline.py"],
                    cwd=place,
                    timeout=60,
                    capture_output=True,
                    check=True,
                )
                duration = monotonic() - start
        print(row, len(files), item["sha256"], f"{duration:.2f}s", flush=True)


if __name__ == "__main__":
    main()
