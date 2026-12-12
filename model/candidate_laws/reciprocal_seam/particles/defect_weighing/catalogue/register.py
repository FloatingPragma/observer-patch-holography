"""Read signed formation work and the availability of whole-defect mass measurements."""

import argparse
from collections import Counter, defaultdict
from contextlib import closing
from fractions import Fraction
import gzip
import hashlib
import json
import sqlite3

from check import HERE, metadata

RUNS = ("level202-r2582", "level202-r3000", "level202-r7904")
STATUS = {
    "whole_rest_mass": None,
    "active_gravitational_mass": None,
    "mass_status": "not determined by these formation records",
}
# Both endpoints report their charge before and after the strict repair. Obtain
# two independent energy tallies (charge differences and stored signed flux).
MEASURE = """
SELECT component_id, count(*) AS bonds,
       sum(first_primary_flux_thirds * first_primary_flux_thirds) AS squares,
       sum(CASE WHEN first_primary_flux_thirds IN (-3,0,3)
                 AND first_primary_flux_thirds = -second_primary_flux_thirds
                 AND first_primary_flux_thirds = first_settled_charge_thirds-first_initial_charge_thirds
                 AND second_primary_flux_thirds = second_settled_charge_thirds-second_initial_charge_thirds
                THEN 0 ELSE 1 END) AS disagreements
FROM seams {where}
GROUP BY component_id
"""


def database(directory, part):
    packed = (directory / part["file"]).read_bytes()
    assert hashlib.sha256(packed).hexdigest() == part["compressed_sha256"]
    raw = gzip.decompress(packed)
    assert hashlib.sha256(raw).hexdigest() == part["sha256"]
    db = sqlite3.connect(":memory:")
    db.deserialize(raw)
    return closing(db)


def census(run):
    source, cat, directory = metadata(run)
    histograms = defaultdict(Counter)
    bonds = 0
    for part in cat["parts"]:
        with database(directory, part) as db:
            records = db.execute(f"""
                SELECT f.class_id, m.squares, count(*), sum(m.bonds),
                       sum(CASE WHEN m.disagreements=0 AND m.bonds=f.edges
                            AND m.squares=9*f.moving_primary_seams THEN 0 ELSE 1 END)
                FROM footprints f JOIN ({MEASURE.format(where="")}) m USING(component_id)
                GROUP BY f.class_id, m.squares""").fetchall()
            assert sum(n for _, _, n, _, _ in records) == part["count"]
            assert (
                sum(row[3] for row in records)
                == db.execute("SELECT count(*) FROM seams").fetchone()[0]
            )
            for cls, squares, count, edges, errors in records:
                assert errors == 0
                histograms[cls][squares] += count
                bonds += edges
    index = json.loads((directory / "catalogue.json").read_bytes())
    assert "whole-footprint rest energy" in index["missing_measurements"]
    classes = {}
    total = Counter()
    for cls, hist in sorted(histograms.items()):
        total.update(hist)
        classes[cls] = {str(Fraction(v, 18)): n for v, n in sorted(hist.items())}
    return dict(
        run=run,
        run_manifest_sha256=source["manifest_sha256"],
        signed_catalogue_sha256=source["catalogue_sha256"],
        detail_shards=len(cat["parts"]),
        footprints=sum(total.values()),
        reciprocal_strict_links=bonds,
        footprints_by_strict_energy={
            str(Fraction(v, 18)): n for v, n in sorted(total.items())
        },
        classes_with_more_than_one_energy=sum(
            len(hist) > 1 for hist in histograms.values()
        ),
        by_class=classes,
        **STATUS,
    )


def lookup(run, cid):
    source, cat, directory = metadata(run)
    part = next((p for p in cat["parts"] if p["first"] <= cid <= p["last"]), None)
    if part is None:
        raise ValueError(
            f"Component {cid} is outside the complete catalogue for {run}."
        )
    with database(directory, part) as db:
        fp = db.execute(
            "SELECT class_id,edges,moving_primary_seams FROM footprints WHERE component_id=?",
            (cid,),
        ).fetchone()
        if fp is None:
            raise ValueError(f"No complete component {cid} in {run}.")
        bonds, squares, errors = db.execute(
            MEASURE.format(where="WHERE component_id=?"), (cid,)
        ).fetchone()[1:]
        assert not errors and bonds == fp[1] and squares == 9 * fp[2]
    return dict(
        run=run,
        component_id=cid,
        class_id=fp[0],
        compared_strict_links=bonds,
        primary_link_electric_energy=str(Fraction(squares, 18)),
        field_unit="sum of squared signed charge-thirds divided by 18, counted once per strict link",
        reference="energy of the change field relative to zero, absolute incoming flux unspecified",
        manifest_sha256=source["manifest_sha256"],
        detail_sha256=part["sha256"],
        **STATUS,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--lookup", metavar=("RUN", "COMPONENT"), nargs=2)
    modes.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.lookup:
        run, component = args.lookup
        if run not in RUNS:
            parser.error("Unknown run. Use one of " + ", ".join(RUNS))
        try:
            print(json.dumps(lookup(run, int(component)), indent=2))
        except ValueError as e:
            parser.error(str(e))
    else:
        result = json.dumps([census(run) for run in RUNS], indent=2) + "\n"
        path = HERE / "register.json"
        if args.verify:
            assert path.read_text() == result
        else:
            path.write_text(result)
        print(
            "Verified the two endpoint reports, field work and footprint counts on all three cuts."
        )
