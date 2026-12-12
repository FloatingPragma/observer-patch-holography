"""Static price and sharp, no-postselection breakup controls on Level 1."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys

import networkx as nx

from ..released_field.complete_sphere import MANIFESTS, Meter, enrollment, require
from ..weak_partner_binding.measure import Calendar
from .branches import histories, kernel
from .cycle import ALLOWANCE, closed_cycle
from .trimers import price_triples
from .waiting import witnesses

HERE = Path(__file__).resolve().parent
ARCHIVE = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def measure(archive):
    g = enrollment(archive)
    require(len(g) == 80 and g.number_of_edges() == 105, "incomplete Level 1")
    m = Meter(g)
    c = Calendar(g, archive)
    files = [
        "uniform_release/readings.json",
        "uniform_release/feedback.json",
        "contrast_floor/readings.json",
    ]
    inputs = {name: digest(HERE.parent / name) for name in files}
    source, feedback, contrast = [
        json.loads((HERE.parent / n).read_bytes()) for n in files
    ]
    require(c.digest == source["sphere_sha256"] == contrast["sphere_sha256"], "sphere")
    require(feedback["source_sha256"] == inputs[files[0]], "control")
    require(
        contrast["closing_sha256"] == digest(HERE.parent / "uniform_release/word.json"),
        "programme",
    )
    for r in (source, feedback, contrast):
        require(
            r["level1_manifest_sha256"] == MANIFESTS["level1"]
            and r["release"] == "20261203-electric-seams-v1",
            "different release",
        )
    out = dict(
        release=source["release"],
        level1_manifest_sha256=MANIFESTS["level1"],
        sphere_sha256=c.digest,
        inputs=inputs,
        designs={n: digest(HERE / n) for n in ("DESIGN.md", "EXTENSION.md")},
        edges=sorted(g.edges),
        quiet_and_swap_columns=kernel(),
        allowance=str(ALLOWANCE),
    )
    for s, key in enumerate(("neutral", "positive")):
        record = source["outcomes"][3 * s]
        sites = record["layout"]
        r = F(record["uniform_residual_upper"])
        require(record["charge"] == s, "sector")
        data = histories(g, m, record, feedback[key], contrast[key])
        data["residual_radius"] = record["uniform_residual_upper"]
        data["local_moment_comparison"] = price_triples(g, m, s, sites[-1])
        # All copies receive the same prechosen exchange as a control,
        # without observing any charge. Transport the identities.
        a, b = 11, 8
        require(b not in sites and g.has_edge(a, b), "fixed move")
        fixed = [b if i == a else i for i in sites]
        require(
            not nx.is_connected(g.subgraph(fixed[:9])), "fixed control stays intact"
        )

        def price(q):
            return m.work(
                tuple(tuple(i for i, x in zip(fixed, q) if x == v) for v in (1, -3))
            )

        mean = sum(price(row["q"]) for row in data["rows"]) / 81
        require(mean > F(record["released_work"]), "fixed comparison")
        data["unread_swap"] = dict(edge=(a, b), gradient_lower=str(mean))
        require(
            set(data["static"]) == {"split", "joined"}
            and F(data["sharp_min"]) > F(1, 3),
            "threshold",
        )
        # Close the short search exceptions. Preserve its initial summary.
        data["before_delays"] = data.pop("summary")
        if not s:
            cycle = data["rows"][47]
            data["closed_pair"] = closed_cycle(g, m, sites, cycle["q"], c, r)
            for mode in ("pinned", "mobile"):
                require(cycle[mode]["fate"] == "cheaper_first", "cycle changed")
                cycle[mode]["fate"] = "reversal_only"
            wait = data["rows"][69]
            route = witnesses(
                g, m, r, sites, wait["q"], c, True, wait["pinned"]["first"]
            )
            require(
                wait["pinned"]["fate"] == "cheaper_first"
                and route
                and route["waits"] == [0, 4],
                "delayed route",
            )
            wait["pinned"].update(route, fate="wait_four")
        data["summary"] = {}
        for mode in ("pinned", "mobile"):
            counts = Counter()
            for row in data["rows"]:
                arm = row[mode]
                kind = arm["fate"]
                counts[kind] += 1
                if kind == "barrier":
                    require(F(arm["low"]) > ALLOWANCE, "barrier price")
                elif kind != "reversal_only":
                    require(
                        kind in ("wait_four", "zero", "no_overdraft")
                        and arm["steps"]
                        and all(F(u) <= 0 for u in arm.get("upper", [])),
                        "unresolved branch",
                    )
                    require(
                        mode != "pinned"
                        or all(sites[-1] not in pair for pair in arm["steps"]),
                        "probe moved",
                    )
            data["summary"][mode] = dict(
                counts=counts, blocked=counts["barrier"] + counts["reversal_only"]
            )
        out[key] = data
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("Keep upstream assertions enabled.")
    report = measure(args.archive)
    path = HERE / "receipt.json"
    if args.create:
        with path.open("x") as f:
            f.write(json.dumps(report, indent=2) + "\n")
    else:
        require(
            json.loads(path.read_bytes()) == json.loads(json.dumps(report)),
            "receipt mismatch",
        )
    for sector in ("neutral", "positive"):
        print(sector, report[sector]["summary"])
