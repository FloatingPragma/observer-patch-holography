"""Controls added after the original orientation and recoil readout."""

from hashlib import sha256
from itertools import pairwise
import json
import argparse
import networkx as nx
import numpy as np
from .measure import HERE, ROOT, PROBE, source, release, packet, chart, require
from .placements import census
from .motion import retain


def run():
    main = json.loads((HERE / "readings.json").read_text())

    def read(path):
        return sha256(path.read_bytes()).hexdigest()

    require(
        all(read(ROOT / key) == digest for key, digest in main["inputs"].items()), "Main inputs"
    )
    g, c, _ = chart(
        ROOT / "runs/level1-seed2026120113.npz",
        json.loads((HERE.parent / "paired_work/full.json").read_bytes())["chart"],
    )
    data = release.native_columns(None)
    require(all(main[k] == data[k] for k in ("reader_sha256", "wasm_sha256")), "Columns")
    s = source.Direct(g, source.Meter(g), data, source.HOST, (0, 9))
    words = source.build(s)
    tree = source.spanning(s)
    m = c.C / np.sqrt(c.area.astype(float))
    w, V = np.linalg.eigh(m.T @ m)
    D = (m @ V[:, 1:]) / np.sqrt(w[1:] * np.sqrt(w[1:] * (1 - w[1:] / 36)))
    K = D @ D.T
    paths = [
        p
        for a, L in nx.all_pairs_shortest_path_length(g, cutoff=9)
        for b, d in L.items()
        if d == 9
        for p in nx.all_shortest_paths(g, a, b)
        if PROBE not in p
    ]
    sweep = census(g, tree, paths, D, s)
    original = main["trials"][0]
    reference = [
        original["comparison"]["actual_herald"]["neutral_over_positive_inverse_slope"],
        original["preparations"][0]["actual_herald"]["profile"]["initial"][1],
    ]
    require(max(abs(np.array(reference) - sweep["first_placement"])) < 1e-12, "Path replication")
    report = []
    for row in main["trials"]:
        path = row["order"]
        moves, check = packet(s, words, tree, path, c)
        require(row["writes_sha256"] == check, "All vacancy histories")
        P = np.zeros((9, len(s.edges)))
        for t, (u, v) in enumerate(pairwise(path)):
            i, d = s.index(u, v)
            P[t, i] = d
        answers = []
        for sign in (0, 1):
            transfer = np.stack([moves[q] for q in sorted(moves) if q[-1] == -3 * sign])
            answers.append(retain(words, sign, transfer, P, K, row["preparations"][sign]))
        report.append({"path": path, "neutral_positive": answers})
    return {
        "readings_sha256": read(HERE / "readings.json"),
        "design_sha256": read(HERE / "FOLLOWUP.md"),
        "geometry": sweep,
        "motion": report,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--create", action="store_true")
    doc = run()
    payload = json.dumps(doc, indent=2) + "\n"
    path = HERE / "checks.json"
    if cli.parse_args().create:
        with path.open("x") as f:
            f.write(payload)
    require(path.read_text() == payload, "Control change")
    print(doc["geometry"])
