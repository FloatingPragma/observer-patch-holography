"""Mine observer records in the read-only two-board Reciprocal Seam catalogue."""
import argparse
from contextlib import closing
from hashlib import sha256
import json
from math import log, log2
from pathlib import Path
import sqlite3


HERE = Path(__file__).resolve().parent
BOARDS = ("l13", "l202")


def rows(db, statement, board):
    return [dict(row) for row in db.execute(statement, (board,))]


def ratio(top, bottom, factor=1):
    return {"numerator": top, "denominator": bottom, "value": round(factor * top / bottom, 8)}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def board_metrics(db, board):
    stats, = rows(db, """
        SELECT count(*) footprints, sum(edges) seams, sum(third_receipts) third_receipts,
               sum(edges=1) dipoles, max(edges) largest_footprint_seams,
               sum(faces=edges+1) connected_tree_count, sum(curl_sum=0) zero_boundary,
               sum(site_work_gaps=edges) unit_site_work_per_mark, sum(site_work_gaps) site_work_gaps,
               sum(bond_work_half_gaps) bond_half_gaps, sum(positive_marked_seams between 1 and edges-1) mixed,
               sum(lower_z) lower_z, sum(upper_z) upper_z,
               sum(lower_z+upper_z>0) with_z, sum(lower_z>0 and upper_z>0) both_z,
               sum(empirical_signed_entropy_nats is null) missing_z,
               min(endpoint_load_entropy_change_nats) min_endpoint_nats,
               max(endpoint_load_entropy_change_nats) max_endpoint_nats
        FROM footprints WHERE board=?""", board)
    require(stats["unit_site_work_per_mark"] == stats["connected_tree_count"] ==
            stats["zero_boundary"] == stats["footprints"], "Footprint ledger identity differs")
    require(stats["missing_z"] + stats["with_z"] == stats["footprints"], "Z sampling differs")

    classes = rows(db, """SELECT class_id,native_shape,seams,footprints,information_bits
                          FROM class_counts JOIN classes USING(class_id)
                          WHERE board=? ORDER BY footprints DESC,class_id""", board)
    signed_class_bits = sum(x["footprints"] * log2(stats["footprints"] / x["footprints"]) for x in classes)
    quiet = rows(db, """SELECT bond_work_half_gaps half_gaps,
                            first_later_quiet_contacts+second_later_quiet_contacts later_endpoint_contacts,
                            count(*) seams, min(component_id) example
                        FROM seams WHERE board=? GROUP BY 1,2 ORDER BY 1,2""", board)
    require(sum(r["seams"] for r in quiet) == stats["seams"], "Quiet ledger coverage differs")
    require(sum(r["half_gaps"] * r["seams"] for r in quiet) == stats["bond_half_gaps"],
            "Bond ledger total differs")
    with_extra = [r for r in quiet if r["half_gaps"] > 1]
    extra_count = sum(r["seams"] for r in with_extra)
    violations = sum(r["seams"] for r in quiet if r["later_endpoint_contacts"] < r["half_gaps"] - 1)
    tight = sum(r["seams"] for r in quiet if r["later_endpoint_contacts"] == r["half_gaps"] - 1)
    zero_later = sum(r["seams"] for r in quiet if not r["later_endpoint_contacts"])
    later = sum(r["later_endpoint_contacts"] * r["seams"] for r in quiet)

    two = rows(db, """SELECT class_id, bond_work_half_gaps, count(*) footprints, min(component_id) example
                      FROM footprints WHERE board=? AND edges=2 GROUP BY 1,2 ORDER BY 1,2""", board)
    # In both measured families every pair of marks shares one central face.
    # Read its actual curl to assign the cancellation/reinforcement category.
    middle = rows(db, """SELECT f.class_id,abs(c.curl) central_magnitude,count(*) footprints
                     FROM footprints f JOIN faces c USING(board,component_id)
                     WHERE f.board=? AND f.edges=2 AND abs(c.curl)!=1 GROUP BY 1,2 ORDER BY 1""", board)
    class_for = {r["central_magnitude"]: r["class_id"] for r in middle}
    require(len(middle) == 2 and set(class_for) == {0, 2}, "Unexpected two-seam central face")
    motifs = {}
    for label, magnitude in (("cancel", 0), ("reinforce", 2)):
        cohort = [r for r in two if r["class_id"] == class_for[magnitude]]
        count = sum(r["footprints"] for r in cohort)
        excess = sum(r["footprints"] for r in cohort if r["bond_work_half_gaps"] > 2)
        payout = sum(r["bond_work_half_gaps"] * r["footprints"] for r in cohort)
        require(count == next(r["footprints"] for r in middle if r["central_magnitude"] == magnitude),
                "Each two-mark path must have exactly one measured central face")
        motifs[label] = {"class_id": class_for[magnitude], "footprints": count, "above_minimum": excess,
                         "mean_bond_gaps_per_seam": ratio(payout / 2, 2 * count),
                         "example": next(r["example"] for r in cohort if r["bond_work_half_gaps"] > 2)}

    strata = {}
    for label, query in (
        ("formation_rank", """SELECT f.class_id, CASE WHEN s.formation_rank<=3 THEN '1–3'
                            WHEN s.formation_rank<=10 THEN '4–10' WHEN s.formation_rank<=20 THEN '11–20'
                            ELSE '21+' END stratum, count(*) seams,sum(s.bond_work_half_gaps) half_gaps
                            FROM footprints f JOIN seams s USING(board,component_id)
                            WHERE f.board=? AND f.edges=2 GROUP BY 1,2 ORDER BY 1,2"""),
        ("orientation", """SELECT class_id,positive_marked_seams stratum,sum(edges) seams,
                           sum(bond_work_half_gaps) half_gaps FROM footprints
                           WHERE board=? AND edges=2 GROUP BY 1,2 ORDER BY 1,2"""),
    ):
        bins = rows(db, query, board)
        strata[label] = []
        for s in dict.fromkeys(r["stratum"] for r in bins):
            item = {"stratum": s}
            for kind, motif in motifs.items():
                hit = next(r for r in bins if r["class_id"] == motif["class_id"] and r["stratum"] == s)
                item[kind] = ratio(hit["half_gaps"]/2, hit["seams"])
            strata[label].append(item)

    # Every oriented marked edge makes +sign and -sign contributions at its
    # two incident faces. Reconstruct each native face by ID before comparing.
    incidence, = rows(db, """WITH cohort AS (SELECT * FROM seams WHERE board=?),
        terms AS (SELECT component_id,left_face_id face_id,seam_sign contribution FROM cohort
                  UNION ALL SELECT component_id,right_face_id,-seam_sign FROM cohort),
        rebuilt AS (SELECT component_id,face_id,sum(contribution) expected,count(*) incident_marks
                    FROM terms GROUP BY component_id,face_id)
        SELECT count(*) faces,sum(r.expected!=f.curl) mismatches, max(incident_marks) maximum_incidence
        FROM rebuilt r JOIN faces f ON f.component_id=r.component_id AND f.face_id=r.face_id
             AND f.board=(SELECT board FROM cohort LIMIT 1)""", board)
    require(incidence["faces"] == stats["footprints"] + stats["seams"] and not incidence["mismatches"],
            "Measured signed face differs from composing its seam contributions")

    entropy_bins = rows(db, """SELECT edges,positive_marked_seams,count(*) footprints,
                            min(ordered_seam_load_entropy_change_nats) lo,max(ordered_seam_load_entropy_change_nats) hi
                            FROM footprints WHERE board=? GROUP BY 1,2 ORDER BY 1,2""", board)
    max_error = 0.0
    for cell in entropy_bins:
        p = cell["positive_marked_seams"] / cell["edges"]
        expected = sum(q * log(q) for q in (p, 1-p) if q)
        max_error = max(max_error, abs(cell["lo"]-expected), abs(cell["hi"]-expected))
    require(max_error < 1e-11, "Orientation entropy differs from the published rounding")
    named, = rows(db, """SELECT min(CASE WHEN lower_z>0 and upper_z>0 THEN component_id END) both_z,
                         min(CASE WHEN edges=1 THEN component_id END) dipole
                         FROM footprints WHERE board=?""", board)

    cancel, reinforce = motifs["cancel"], motifs["reinforce"]
    correct = cancel["footprints"] - cancel["above_minimum"] + reinforce["above_minimum"]
    pairs = cancel["footprints"] + reinforce["footprints"]
    return {
        "counts": stats, "classes": classes, "class_entropy_bits": ratio(signed_class_bits, stats["footprints"]),
        "two_seam_motifs": motifs, "two_seam_work_histogram": two, "two_seam_work_strata": strata,
        "composition_check": incidence,
        "two_seam_work_classifier": {"correct": correct, "total": pairs,
            "always_choose_more_common_correct": max(cancel["footprints"], reinforce["footprints"]),
            "true_reinforce": reinforce["above_minimum"], "false_reinforce": cancel["above_minimum"],
            "false_cancel": reinforce["footprints"]-reinforce["above_minimum"],
            "true_cancel": cancel["footprints"]-cancel["above_minimum"]},
        "quiet_contact_histogram": quiet, "later_endpoint_contacts": later, "zero_later_contacts": zero_later,
        "contact_lower_bound": {"tested": stats["seams"], "nontrivial": extra_count, "violations": violations,
                                "equalities": tight},
        "ordered_entropy_max_error_nats": max_error,
        "examples": {**named, "quiet_bound": with_extra[-1]["example"]},
    }


def finding(data, key, title, reading, interpretation, unit, stat, example, comp=None, comparison_label=None):
    result = {"id": key, "title": title, "reading": reading, "interpretation": interpretation,
              "unit": unit, "boards": {b: stat(data[b]) for b in BOARDS},
              "subjects": {b: {"component_id": example(data[b])} for b in BOARDS}}
    if comp:
        result["comparison"] = {b: comp(data[b]) for b in BOARDS}
        result["comparison_label"] = comparison_label
    return result


def mine(path):
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        data = {b: board_metrics(db, b) for b in BOARDS}
        manifest = dict(db.execute("SELECT name,sha256 FROM provenance ORDER BY name"))
    audit_path = HERE/"work-contact-check.json"
    native_ports = json.loads(audit_path.read_text())
    for board in BOARDS:
        counts = data[board]["counts"]
        matched = native_ports[board]["individually_matched_extra_half_gaps"]
        require(native_ports[board]["strokes_with_extra_reading"] == data[board]["contact_lower_bound"]["nontrivial"]
                and matched == counts["bond_half_gaps"] - counts["seams"],
                "Later native port audit disagrees with bond-work ledger")
        data[board]["contact_lower_bound"]["matched_later_ports"] = matched
    digest = sha256(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    f = [
        finding(data, "two-seam-work", "A reinforcing middle face accompanies higher formation work",
                "Among two-seam footprints with middle face magnitude 2, the fraction paying above the two-half-gap minimum.",
                "The comparison uses two seams in both groups. The reinforcing group also pays more per seam within each of four formation-rank ranges and each orientation-count group on both boards.",
                "%", lambda b: ratio(b["two_seam_motifs"]["reinforce"]["above_minimum"], b["two_seam_motifs"]["reinforce"]["footprints"],100),
                lambda b: b["two_seam_motifs"]["reinforce"]["example"],
                lambda b: ratio(b["two_seam_motifs"]["cancel"]["above_minimum"],b["two_seam_motifs"]["cancel"]["footprints"],100), "Middle face zero"),
        finding(data, "face-composition", "Two repairs can cancel on their shared face",
                "Fraction of two-seam paths whose two signed contributions cancel on the middle face.",
                "The other two-seam paths reinforce to magnitude 2. Summing signed unit seam contributions reproduced every face reading, including all branched footprints. This is composition of recorded screen marks. Binding or fusion would require a time-ordered product and its own readout.",
                "%", lambda b: ratio(b["two_seam_motifs"]["cancel"]["footprints"], b["two_seam_work_classifier"]["total"],100),
                lambda b: b["two_seam_motifs"]["cancel"]["example"]),
        finding(data, "quiet-bound", "Every extra bond half-gap links to a later quiet contact",
                "Among seams paying more than one bond half-gap, the fraction with at least payout minus one later ordinary contacts at the two ends.",
                "Checking each contributing exterior port gives a later quiet reading on that very port for all 159,794 extra half-gaps. At a quiet return the conditional sharp site and bond work is zero at fixed exterior loads. An appointment rank orders services. A maintenance rate per physical tick requires a measured clock interval and work over that interval.",
                "%", lambda b: ratio(b["contact_lower_bound"]["nontrivial"]-b["contact_lower_bound"]["violations"], b["contact_lower_bound"]["nontrivial"],100),
                lambda b: b["examples"]["quiet_bound"]),
        finding(data, "work-screen", "Formation work partially predicts the measured two-seam category",
                "Classify a path as reinforcing if its total payout exceeds two bond half-gaps. The displayed value is the fraction correctly classified.",
                "The threshold comes from the minimum payout of two independently formed seams. The same rule is scored unchanged on both boards. The comparison always chooses the more common category. Individual readings overlap.",
                "%", lambda b: ratio(b["two_seam_work_classifier"]["correct"], b["two_seam_work_classifier"]["total"],100),
                lambda b: b["two_seam_motifs"]["reinforce"]["example"],
                lambda b: ratio(b["two_seam_work_classifier"]["always_choose_more_common_correct"], b["two_seam_work_classifier"]["total"],100), "Always predict cancellation"),
        finding(data,"class-bits","A footprint’s signed shape carries about half a bit on average",
                "Mean signed-class self-information when a complete footprint is sampled uniformly from that board.",
                "One-seam dipoles dominate both catalogues. Rare classes have much larger individual surprisal. This entropy belongs to the distribution of signed classes in this sampling scheme.",
                "bits", lambda b: b["class_entropy_bits"], lambda b: b["examples"]["dipole"]),
        finding(data,"sign-sampling","Very few sampled footprints contain both weak Z readings",
                "Among footprints with at least one linked Z reading, the fraction with both a corrected lower and upper observation.",
                "A blank entropy has no Z sample. Empirical entropy zero can result from just one sample. The ordered-load entropy separately follows the observed orientation frequencies of the strict seams.",
                "%", lambda b: ratio(b["counts"]["both_z"],b["counts"]["with_z"],100),lambda b: b["examples"]["both_z"]),
    ]
    return {"schema": "oph.reciprocal-seam.catalogue-mining.v1", "law": "Reciprocal Seam v3",
            "scope": "All complete repair footprints in the trimmed Level 13 first shard and Level 202 radius-3,000 core. Each board contributes one archived history.",
            "method": "Exact finite census with board-specific denominators. Comparisons are exploratory. Formation-rank and orientation controls are separate stratifications. The two regions share a law and archive conventions.",
            "work_contact_audit_sha256": sha256(audit_path.read_bytes()).hexdigest(),
            "registered_input_manifest_sha256": digest, "registered_inputs": manifest, "findings": f, "boards": data}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--db", type=Path, default=HERE/"catalogue.sqlite3")
    p.add_argument("--output", type=Path, default=HERE/"mining-results.json")
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    payload = json.dumps(mine(args.db), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.verify:
        require(args.output.read_text() == payload, "Deposited mining results differ")
        print("Verified both finite census summaries and all findings.")
    else:
        args.output.write_text(payload)


if __name__ == "__main__":
    main()
