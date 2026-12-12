"""Compare the named Level 202 readings with a conventional target list."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from replay import ARCHIVE, PIN, RELEASE, RUN, digest, record, require  # noqa: E402

RANKING = "806eacc4a03c9c1533c3413ae2d357cde93d6559b61b002f9090b6df1c6efa4e"
KEY = "c9f7d5fb871e0321a733c506cce96db2e141b76dc46e6e98a62dd48b0c8ccd0c"


def normal(name):
    if name in ("W+ boson", "W− boson", "$W^+$", "$W^-$"):
        return "W"
    if name in ("Higgs", "Higgs boson"):
        return "Higgs"
    if name in ("Z boson", "$Z$"):
        return "Z"
    if name == "Gluons":
        return "gluon"
    return name.lower().replace("positron", "electron").replace("anti", "")


def coverage(row, removed=None):
    # Exhaust all assignments of designs to questions, including abstention.
    choices = [
        {p["design"] for p in methods if p["design"] != removed} | {None}
        for methods in row["measured"].values()
    ]
    return max(len(set(x) - {None}) for x in product(*choices))


def rescore(rank):
    leads = rank["leads"]
    fields = list(rank["questions"])
    rows = []
    for omitted in [None, *rank["designs"]]:
        scores = {k: coverage(r, omitted) for k, r in leads.items()}
        table = leads if omitted is None else rank["leave_one_design_out"][omitted]
        for k, s in scores.items():
            require(
                s == table[k]["score"]
                and table[k]["rank"] == 1 + len({t for t in scores.values() if t > s}),
                "Design or rank",
            )
    for k, r in leads.items():
        used = r["credited"]
        require(
            len({e["design"] for e in used.values()}) == len(used) == r["score"],
            "Duplicate credit",
        )
        for question, proofs in r["measured"].items():
            require(question in fields, "Question")
            for proof in proofs:
                require(
                    proof["design"] in rank["designs"]
                    and proof["receipt"] in rank["input_sha256"],
                    "Design source",
                )
        for q, proof in used.items():
            require(
                any(proof.items() <= p.items() for p in r["measured"][q]),
                "Absent evidence",
            )
        rows.append(
            dict(
                id=k,
                targets=r["targets"],
                canonical=list(dict.fromkeys(map(normal, r["targets"]))),
                score=r["score"],
                credited=list(used),
                measured=list(r["measured"]),
                designs={q: p["design"] for q, p in used.items()},
                alternative=r["alternative"],
            )
        )
    return rows


def read(p):
    return json.loads(p.read_bytes())


def panels(root, rank):
    def match(panel, options):
        expected = {
            r["label"]: (r["matched"], r["comparisons"]) for r in panel["scores"]
        }
        require(
            expected == {name: (sum(v), len(v)) for name, v in options.items()},
            "Panel comparison",
        )

    hop, rim, wave = rank["panels"]
    h, r, w = [read(root / p["receipt"]) for p in (hop, rim, wave)]
    routed = []
    empty = []
    for arm, steps in h["arms"].items():
        stop = next((j for j, step in enumerate(steps) if step != "exchange"), 2)
        replies = {
            tuple(v[arm]["strict_probe_probability"]) for v in h["panels"].values()
        }
        routed.append(replies == {tuple(str(int(j != stop)) for j in (1, 2))})
        empty.append(replies == {("1", "1")})
    match(
        hop,
        {"Routed occupied stock": routed, "Vacant sites receiving reports only": empty},
    )
    charges = read(root / (RUN + "-quark-rims.json"))["representative"]["paths"]
    require(
        [charges[k]["charges_thirds"] for k in ("lower", "upper")]
        == [[-3, 1, 1], [0, 1, 1]],
        "Constituent readings",
    )
    x = r["commissioned"]
    names = {
        "independent_local_exchange": "Separately routed stocks",
        "compulsory_joint_arrival_at_the_two_receivers": "Mandatory joint arrival",
        "stationary_on_all_four_arms": "Stationary under every gate setting",
        "joint_threshold_at_these_receivers": "Both gates required",
    }
    match(
        rim,
        {
            names[k]: [
                all(
                    row["arms"][i]["outcome"] == prediction
                    for row in x["chambers"].values()
                )
                for i, prediction in enumerate(v)
            ]
            for k, v in x["predictions"].items()
        },
    )
    readings = [
        r["readings_thirds"]
        for aperture in w["apertures"]
        for r in aperture["settings"]
    ]
    match(
        wave,
        {
            name.capitalize(): [v["observed"] == v[name] for v in readings]
            for name in ("diffusion", "static", "reversible")
        },
    )


def audit(archive, collider):
    catalog = archive / "audits" / (RUN + "-defect-catalogue")
    raw = (catalog / "discovery.json").read_bytes()
    Ed25519PublicKey.from_public_bytes(bytes.fromhex(KEY)).verify(
        (catalog / "discovery.ed25519").read_bytes(), raw
    )
    cert = json.loads(raw)
    require(
        digest(archive / cert["native_manifest"])
        == cert["native_manifest_sha256"]
        == PIN,
        "Run",
    )
    require(cert["release"] == RELEASE and cert["run"] == RUN, "Scope")
    cat = cert["scientific_acquisition_catalogue_sha256"]
    require(digest(archive / cert["products"]["catalogue"]["path"]) == cat, "Catalogue")
    root = collider / "docs/LSS/data/excitations"
    roster = read(collider / "docs/data/top-candidates.json")["runs"][RUN]
    path = root / (RUN + "-lead-ranking.json")
    require(
        digest(path) == RANKING == roster["lead_ranking_sha256"], "Ranking revision"
    )
    rank = read(path)
    require(
        rank["catalogue_sha256"] == roster["catalogue_sha256"] == cat
        and rank["native_manifest_sha256"] == PIN,
        "Acquisition",
    )
    for f, h in rank["input_sha256"].items():
        require(digest(root / f) == h, "Panel " + f)
        d = read(root / f)
        require(
            d.get("native_manifest_sha256", PIN) == PIN
            and d.get("catalogue_sha256", cat) == cat,
            "Panel scope",
        )
    measured = read(root / (RUN + ".json"))
    require(
        measured["discovery_sha256"] == sha256(raw).hexdigest()
        and roster["measurement_sha256"] == digest(root / (RUN + ".json")),
        "Discovery",
    )
    require(measured["totals"].items() <= cert["counts"].items(), "Counts")
    shapes = read(HERE.parent / "shape_information/summary.json")
    info = read(HERE.parent / "information/readings.json")
    field = read(HERE.parent / "free_field/spectrum.json")
    require(
        info["manifest_sha256"]
        == shapes["native_manifest_sha256"]
        == field["manifest_sha256"]
        == PIN,
        "Other cut",
    )
    sizes = Counter()
    for *_, label, count in shapes["cells"]:
        sizes[label] += count
    require(
        sizes == {c["class_id"]: c["footprints"] for c in measured["classes"]},
        "Class counts",
    )
    prepared = next(t for t in info["comparisons"] if t["id"] == "initial_charge")
    raw_charge = [[0] * len(prepared["y_labels"]) for _ in prepared["x_labels"]]
    for v in measured["native_stocks"]:
        raw_charge[v["initial_load"]][
            prepared["y_labels"].index(str(v["initial_charge_thirds"]))
        ] += v["owners"]
    require(
        raw_charge == prepared["counts"]
        and sum(map(sum, raw_charge)) == cert["reporting_owners"],
        "Initial charge table",
    )
    panels(root, rank)
    rows = rescore(rank)
    text = (HERE.parents[1] / "standard_model/README.md").read_text()
    roster_table = (
        text.split("| Particle | Best-supported candidate or tie |")[1]
        .split("\n\n")[0]
        .splitlines()[2:]
    )
    labels = [line.split("|")[1].strip() for line in roster_table]
    targets = {normal(x) for x in labels}
    require(
        targets == {t for row in rows for t in row["canonical"]}
        and len(targets) == 17
        and len(rows) == 13,
        "Target coverage",
    )
    criteria = {q: sum(q in r["credited"] for r in rows) for q in rank["questions"]}
    eligible = {q: sum(q in r["measured"] for r in rows) for q in rank["questions"]}
    require(not eligible["species"], "Update assignment audit")
    return dict(
        schema="oph.observer-census.species.v1",
        release=RELEASE,
        run=RUN,
        manifest_sha256=PIN,
        catalogue_sha256=cat,
        discovery_sha256=measured["discovery_sha256"],
        ranking_sha256=RANKING,
        roster_labels=labels,
        conventional_targets=len(targets),
        groups=len(rows),
        identified=0,
        criteria=criteria,
        eligible=eligible,
        scores=dict(Counter(str(r["score"]) for r in rows)),
        rows=rows,
        signed_classes=len(sizes),
        footprints=sum(sizes.values()),
        initial_charge_thirds=prepared["y_labels"],
        initial_charge_by_load=raw_charge,
        weak_deliveries={
            k: v["deliveries"] for k, v in measured["weak_branches"].items()
        },
        paired_rates=len(field["frequencies"]),
        paired_directions=sum(
            row["directions"] for row in field["frequencies"].values()
        ),
        panels=rank["panels"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument(
        "--collider", type=Path, default=HERE.parents[6] / "large-defect-collider"
    )
    cli.add_argument("--verify", action="store_true")
    opts = cli.parse_args()
    result = audit(opts.archive, opts.collider)
    record(HERE / "readings.json", result, opts.verify)
    print(result["criteria"], result["eligible"], result["scores"])
