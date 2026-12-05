"""Compare method A with method B launch by launch, and recompute the deciding readings a third way.

From the RER root, after reunion_python.py and reunion_collider.mjs:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/compare_methods.py
    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/compare_methods.py --level 2

Third way: the launch owner holds the tagged stock, so the detector between owner u and the reference of the
launch owner s accepts with probability 1 at u = s and (probability that u holds load one)/25 elsewhere. The
settled loads of the tagged replica are the archived settled loads, plus the sign of the launch at the
recorded end owner when the tagged replica is the launch replica. No law code and no replay enters this check.

The script also compares the archive on which the row 30 record was acquired with the release archive, and
on Level 1 the 24 launches of the earlier record of the same detector (row_04/material_flight) with method A.
`--level 2` runs the third way and the archive comparison on the Level 2 replication, which has no method B.
Writes comparison.json (Level 1) or comparison-level2.json beside this file.
"""
import argparse
import io
import json
import os
import sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

from model.candidate_laws.reciprocal_seam_history.source import REVISION, archived_run_bytes  # noqa: E402

LAW = RER / "model/candidate_laws/reciprocal_seam"
SEED = 2026120113
ROUTES = LAW / "openwave/row_30/material-routes.json"
PRIOR = LAW / "openwave/row_04/material_flight/results.json"
COMPARED = (
    "kind", "tagged replica", "path", "end owner",
    "hops (from, to, dependency rank, replica with the strict write)",
    "settled load at the end owner (registered, launch)",
    "M at the launch owner", "M at the end owner", "L at the end owner",
    "load law at the end owner in the tagged replica",
    "C1 (the one value of all sixteen readings, or the table of the eight planted states)",
    "C2 route",
    "C2 (target, M at target, L at target, M at the launch owner, load law at target, M at the launch owner"
    " after the inverse)",
    "C3 (final holder, walk hops, M at the launch owner, M at final holder, L at final holder)",
    "agreement over the code assignments of the other singles",
)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def launches_of(result):
    """The launches of a result file as dictionaries from column name to cell, keyed by source and sign."""
    columns = result["launch_columns"]
    rows = [dict(zip(columns, row)) for row in result["launches"]]
    return {(row["source"], row["sign"]): row for row in rows}


def main(level=1):
    file_a = HERE / ("reunion-python.json" if level == 1 else f"reunion-python-level{level}.json")
    file_b = HERE / "reunion-collider.json"
    a = json.loads(file_a.read_text())
    by_a = launches_of(a)
    by_b = launches_of(json.loads(file_b.read_text())) if level == 1 else {}
    fields, mismatches = 0, []
    if level == 1:
        if set(by_a) != set(by_b):
            raise ValueError("The two methods list different launches")
        for tag, x in by_a.items():
            for name in COMPARED:
                fields += 1
                if x[name] != by_b[tag][name]:
                    mismatches.append({"launch": list(tag), "field": name, "python": x[name],
                                       "collider": by_b[tag][name]})

    # third way: archived settled loads and the recorded end owners only
    archive = LAW / f"runs/level{level}-seed{SEED}.npz"
    with np.load(archive, allow_pickle=False) as z:
        rows = np.array(z["primary_rows"])
    home, settled = rows[:, 0].astype(int), rows[:, 1].astype(int)
    record = next(s for s in json.loads(ROUTES.read_text())["surveys"] if s["level"] == level)
    third_bad = 0
    for item in record["all_launches"]:
        s, delta, t = item["source"], item["sign"], item["path"][-1]
        tagged_is_launch = home[s] + delta == 1
        loads = settled.copy()
        if tagged_is_launch:
            loads[t] += delta
        m_home = Fraction(1)
        m_end = Fraction(1) if t == s else Fraction(int(loads[t] == 1), 25)
        total = Fraction(1) + Fraction(int(sum(1 for u in range(len(loads)) if u != s and loads[u] == 1)), 25)
        x = by_a[(s, delta)]
        third_bad += (str(m_home), str(m_end), str(total)) != (
            x["M at the launch owner"], x["M at the end owner"], x["sum of M over all owners"])

    # the two archives: the one of the row 30 record, read from the pinned revision by the registered reader
    # (nothing is written), and the release one
    old_bytes = archived_run_bytes(archive.name)
    with np.load(io.BytesIO(old_bytes), allow_pickle=False) as z_old, np.load(archive, allow_pickle=False) as z_new:
        old_rows, new_rows = np.array(z_old["primary_rows"]), np.array(z_new["primary_rows"])
        archives = {
            "pinned_revision": REVISION,
            "archive_of_the_row_30_record_sha256": sha256(old_bytes).hexdigest(),
            "equals_the_digest_named_in_the_row_30_record": sha256(old_bytes).hexdigest() == record["archive_sha256"],
            "neighbors_reverse_mouths_equal": all(np.array_equal(z_old[k], z_new[k])
                                                  for k in ("neighbors", "reverse", "mouths")),
            "row_bytes_0_to_21_equal": bool(np.array_equal(old_rows[:, :22], new_rows[:, :22])),
            "row_byte_columns_that_differ": np.flatnonzero((old_rows != new_rows).any(axis=0)).tolist(),
        }

    # the earlier record of the same detector on the launches that make the launch owner a single (Level 1)
    prior = None
    if level == 1:
        deposited = json.loads(PRIOR.read_text())
        differing = sum(1 for c in deposited["cases"]
                        if (by_a[(c["source"], c["delta"])]["path"], by_a[(c["source"], c["delta"])]["M at the end owner"])
                        != (c["path"], c["destination_Bell_accept"]))
        prior = {"record": "openwave/row_04/material_flight/results.json", "sha256": digest(PRIOR),
                 "law_of_the_record": deposited["law"], "cases": len(deposited["cases"]),
                 "cases_with_another_path_or_end_reading_here": differing}

    inputs = {file_a.name: digest(file_a)}
    if level == 1:
        inputs[file_b.name] = digest(file_b)
        methods = {"launches_compared": len(by_b), "fields_compared_per_launch": len(COMPARED),
                   "fields_compared": fields, "mismatches": len(mismatches), "mismatch_list": mismatches}
    else:
        methods = "method B was not run on this level"
    inputs[f"runs/{archive.name}"] = digest(archive)
    inputs["openwave/row_30/material-routes.json"] = digest(ROUTES)
    result = {
        "test": "One body or a relay (row 02, Step 1): method A against method B, the third way and the archives",
        "release": a["release"], "seed": a["seed"], "level": level,
        "inputs_sha256": inputs,
        "method_A_against_method_B": methods,
        "third_way_launches": len(record["all_launches"]), "third_way_disagreements_with_method_A": third_bad,
        "archive_of_the_row_30_record_against_the_release_archive": archives,
        "earlier_record_of_the_detector": prior if level == 1 else "read on Level 1 only",
        "sector_sum_for_a_delivered_stock (3^2 + 1^2 + 1^2)/25": str(Fraction(3 * 3 + 1 + 1, 25)),
    }
    name = "comparison.json" if level == 1 else f"comparison-level{level}.json"
    text = json.dumps(result, indent=1) + "\n"
    (HERE / name).write_text(text)
    print(text, end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", type=int, choices=(1, 2), default=1)
    main(parser.parse_args().level)
