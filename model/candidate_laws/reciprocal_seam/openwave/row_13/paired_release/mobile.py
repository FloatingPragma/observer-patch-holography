"""Can a single mobile outside weak stock remove the endpoint work obstruction?"""

import argparse
import json
from pathlib import Path

import networkx as nx

from ..recovered_constituents.measure import HERE as PARENT
from ..released_field.complete_sphere import Meter, enrollment, require
from .measure import HERE, prepare
from .timing import search


def run(archive):
    graph = enrollment(archive)
    meter = Meter(graph)
    inputs = json.loads((PARENT / "readings.json").read_bytes())
    forms = json.loads((HERE / "connected.json").read_bytes())
    prior = json.loads((HERE / "timing.json").read_bytes())
    answers = {}
    for name, record in prior["records"].items():
        if not record["exhausted_above"]:
            continue
        order, idx, arm = name.split("/")
        row = forms["orders"][order]["rows"][int(idx)]
        centres, missing, exterior = row[:3]
        pack = inputs["packings"][order]
        stock, pairs = prepare(graph, pack, centres, missing)
        core = set(centres) | {i for pair in pairs for i in pair}
        guards = {i for t in missing for i in graph[t] if not stock[i]} - set(exterior)
        vacant = {i for i in graph if not stock[i]} - guards - set(exterior)
        choices = []
        for site in set(missing) | guards:
            g = graph.subgraph(core | vacant | {site})
            for target, path in nx.single_source_shortest_path(g, site).items():
                if target in vacant:
                    charged = site in missing and arm[missing.index(site)] == "U"
                    choices.append((charged, len(path), site, target, path))
        results = {}
        for _, _, site, target, path in sorted(choices):
            if (
                site not in missing
                and "guard" in results
                or site in missing
                and "partner" in results
            ):
                continue
            outcome = search(graph, meter, pack, row, arm, move=(site, target))
            if outcome is not None and not outcome["exhausted_above"]:
                tag = "partner" if site in missing else "guard"
                results[tag] = {
                    "outside_path": path,
                    "stock_charge": -3
                    if site in missing and arm[missing.index(site)] == "U"
                    else 0,
                    **outcome,
                }
        require(
            any(entry["stock_charge"] == 0 for entry in results.values()),
            "Neutral exterior control",
        )
        answers[name] = results
    return {
        k: prior[k]
        for k in (
            "release",
            "level1_manifest_sha256",
            "work_change_denominator",
            "protocol_sha256",
        )
    } | {"answers": answers}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    dest = HERE / "mobile.json"
    if args.write:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(dest.read_bytes()), "Exterior controls changed")
    for case, entries in result["answers"].items():
        print(
            case,
            [
                (
                    k,
                    r["outside_path"],
                    round(int(r["change"]) / int(result["work_change_denominator"]), 6),
                )
                for k, r in entries.items()
            ],
        )
