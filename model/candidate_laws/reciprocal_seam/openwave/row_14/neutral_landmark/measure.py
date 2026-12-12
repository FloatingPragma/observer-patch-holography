"""Common endpoint standards on the two uniform weak-doublet preparations."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_13.uniform_source import measure as source
from .calibrate import Reference, check
from .detector import compare, controls

HERE = Path(__file__).resolve().parent
ROW13 = HERE.parents[1] / "row_13"
INDEX = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"


def read_words(station, delivered, sites, D, q, source_receipt):
    charges = []
    letters = []
    by_arm = {}
    for (x, d, _), amplitude in delivered.items():
        pos, sector, minority = source.reading(x, sites)
        check(source.norm(amplitude) == 3, "Equally weighted amplitudes")
        key = pos, sector, minority
        if key not in by_arm:
            # At release: later face currents are closed, so applying D is
            # independent of the displacement suppression programme.
            absolute = np.array(station.q + D @ np.array(d), dtype=int)
            check(list(absolute) == [q[v] for v in x] and sum(absolute) == 0,
                  "Vacancy-referenced opening and every delivered cut")
            by_arm[key] = (d, absolute)
        check(by_arm[key][0] == d, "Common current")
        charges.append(by_arm[key][1][list(sites)])
        letters.append([x[i] for i in sites])
    digest = sha256()
    for (pos, sector, i), (d, _) in sorted(by_arm.items()):
        digest.update(bytes([*pos, sector, i, *(v + 128 for v in d)]))
    check(digest.hexdigest() == source_receipt["charge_records_sha256"],
          "Match to the original delivered records")
    check(len(by_arm) == 162 and len(letters) == 7776,
          "Two complete sectors per observed collar")
    return np.array(letters), np.array(charges)


def run(archive=None, ldc=None):
    hashes = {}

    def take(file):
        value = file.read_bytes()
        hashes[str(file.relative_to(HERE.parents[2]))] = sha256(value).hexdigest()
        return value

    def get(file):
        return json.loads(take(file))

    graph = nx.Graph()
    graph.add_nodes_from(range(80))
    raw = get(HERE.parent / "partner_profile/readings.json")
    graph.add_edges_from(raw["surveys"]["level1"])
    src = get(ROW13 / "uniform_source/readings.json")
    released = get(ROW13 / "uniform_release/readings.json")
    runs = HERE.parents[2] / "runs"
    meta = get(runs / "manifest.json")
    check(hashes["runs/manifest.json"] == INDEX, "Run identity")
    row = next(i for i in meta["runs"] if i["level"] == 1)
    take(runs / row["archive"])
    data = source.twin.columns(ldc)
    for bank in (src, released):
        check(bank["release"] == raw["release"] == meta["release"] ==
              "20261203-electric-seams-v1" and
              bank["level1_manifest_sha256"] == raw["level1_manifest_sha256"] == MANIFEST,
              "Level and release")
        check(bank["sphere_sha256"] == hashes["runs/"+row["archive"]] ==
              row["archive_sha256"], "Complete sphere digest")
        for key in ("wasm_sha256", "reader_sha256"):
            check(bank[key] == data[key], "Collider identity")
    if archive:
        check(sorted(source.enrollment(archive).edges) == sorted(graph.edges),
              "Mounted enrolment")
    check(len(graph.edges) == 105 and nx.is_connected(graph) and
          max(dict(graph.degree()).values()) == 3, "Registered component")
    occupied = set(src["neutral"]["sites"])
    check(set(src["positive"]["sites"]) == occupied, "Matched support")
    q, overlap, instrument = controls(graph, occupied, data)
    meter = source.Meter(graph)
    reference = Reference(meter, data["exchange"])
    s = source.Direct(graph, meter, data, source.HOST, (0, 9))
    words = source.build(s)
    tree = source.spanning(s)
    check([list(e) for e in sorted(tuple(sorted(e)) for e in tree.edges)] == src["tree"],
          "Delivery tree")
    rows = []
    for j, name in enumerate(("neutral", "positive")):
        sites = src[name]["sites"]
        delivered = source.move(s, words, sites, tree)
        letters, charges = read_words(s, delivered, sites, reference.D, q, src[name])
        releases, detectors = [], []
        for sector in (0, 1):
            mask = letters[:, -1] == 4 + sector
            panel = charges[mask]
            counts = Counter(map(tuple, panel))
            check(len(counts) == 81 and set(counts.values()) == {48}, "Complete records")
            (rec,) = [r for r in released["outcomes"]
                      if r["layout"] == sites and r["charge"] == sector]
            x = np.array([list(map(int, k)) for k in counts], dtype=object)
            green = meter.exact[np.ix_(sites, sites)]
            work = F(int(((x @ green)*x).sum()), 18*meter.den*len(x))
            check(work == F(rec["minimum_gradient"]) <= F(rec["released_work"]),
                  "Same measured gradient and delivery")
            check(list(x.sum(axis=0)) == [27*sector]*9 + [-243*sector], "Mean signal")
            releases.append(rec)
            detectors.append(compare(graph, sites[:9], letters[mask, :-1],
                                     panel[:, :-1], overlap, sector, 14202600+2*j+sector))
        rows.append({"layout": sites, "energy": reference.compare(sites, *releases),
                     "neutral_then_positive": detectors})
    take(HERE / "DESIGN.md")
    return {"release": meta["release"], "level1_manifest_sha256": MANIFEST,
            "wasm_sha256": data["wasm_sha256"], "reader_sha256": data["reader_sha256"],
            "inputs": hashes, "apparatus": instrument, "comparisons": rows}


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--ldc", type=Path)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    result = run(args.archive, args.ldc)
    saved = HERE / "readings.json"
    payload = json.dumps(result, default=str, indent=2) + "\n"
    if args.create:
        with saved.open("x") as out:
            out.write(payload)
    check(payload == saved.read_text(), "Changed receipts")
    for row in result["comparisons"]:
        energy = row["energy"]
        print("probe", energy["probe"], "gap", float(energy["corrected_neutral_minus_positive"]),
              "first two rings", row["neutral_then_positive"][0]["exact_meter_e"][:3])
