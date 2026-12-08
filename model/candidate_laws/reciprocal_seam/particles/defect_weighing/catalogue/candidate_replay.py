"""Replay the archived weak-source bookings and the two charge-compatible paths of one rim."""

import argparse
import gzip
import json
from pathlib import Path
import sqlite3
import sys
from fractions import Fraction

from check import ARCHIVE, HERE, PLAYER, ROOT, digest, metadata

LDC = ROOT / "large-defect-collider"
sys.path.insert(0, str(LDC / "science/electric_catalogue"))
from electric_weak import native_counterexamples, QUERY, Readout
from quark_rims import NativeRims
from rim_transfer import named_selective_control
from weak_two_hop import (
    ARMS,
    CHARGE,
    chamber,
    describe,
    probe,
    route_panel,
    terms,
    vacant,
)

RUN = "level202-r7904"
BINARY = LDC / "target/release/lss"
RIM = 79044077650042


def field_energy(flux):
    return str(Fraction(flux**2, 18))


def released(name):
    path = PLAYER / "excitations" / (RUN + "-" + name + ".json")
    return json.loads(path.read_bytes()), digest(path)


def component(catalogue, folder, component_id):
    p = next(p for p in catalogue["parts"] if p["first"] <= component_id <= p["last"])
    raw = (folder / p["file"]).read_bytes()
    from hashlib import sha256

    assert sha256(raw).hexdigest() == p["compressed_sha256"]
    sql = gzip.decompress(raw)
    assert sha256(sql).hexdigest() == p["sha256"]
    db = sqlite3.connect(":memory:")
    db.deserialize(sql)
    db.row_factory = sqlite3.Row
    fp = dict(
        db.execute(
            "SELECT * FROM footprints WHERE component_id=?", (component_id,)
        ).fetchone()
    )
    links = [
        dict(r)
        for r in db.execute(
            "SELECT first_row, second_row, first_primary_flux_thirds, second_primary_flux_thirds "
            "FROM seams WHERE component_id=? ORDER BY first_row",
            (component_id,),
        )
    ]
    assert all(
        k["first_primary_flux_thirds"] == -k["second_primary_flux_thirds"]
        for k in links
    )
    result = {
        "component_id": component_id,
        "detail_sha256": p["sha256"],
        "whole_formation": {
            name: fp[name]
            for name in (
                "class_id",
                "edges",
                "site_work_gaps",
                "bond_work_half_gaps",
                "endpoint_load_entropy_change_nats",
                "ordered_seam_load_entropy_change_nats",
                "empirical_signed_entropy_nats",
                "information_bits",
                "topology_status",
            )
        },
        "strict_links": links,
        "whole_strict_electric_energy": str(
            sum(Fraction(k["first_primary_flux_thirds"] ** 2, 18) for k in links)
        ),
    }
    return db, result


def weak(m, cat, folder, ranked, native):
    cid = ranked["component_id"]
    db, result = component(cat, folder, cid)
    query = QUERY.replace(
        "ORDER BY", "WHERE d.component_id=? AND d.source_row=? ORDER BY"
    )
    (r,) = [Readout(*row) for row in db.execute(query, (cid, ranked["row_index"]))]
    db.close()
    (word,) = native_counterexamples([r], ARCHIVE / RUN / "material", native)
    assert r.corrected_active == ranked["corrected_z"] == 0
    assert r.corrected_partner == ranked["held_corrected"] == 1
    assert (
        r.receiver_row == ranked["receiver_row"]
        and r.partner_row == ranked["partner_row"]
    )
    assert vacant(m, r.receiver_row) and r.booked_primary_thirds == 0
    q = r.first_settled_charge_thirds
    stock = {0: 4, -3: 5}[q]
    result.update(
        source_row=r.source_row,
        receiver_row=r.receiver_row,
        partner_row=r.partner_row,
        source_initial_thirds=r.first_initial_charge_thirds,
        source_settled_thirds=q,
        partner_settled_thirds=r.second_settled_charge_thirds,
        source_birth_energy=field_energy(r.first_primary_flux_thirds),
        historical_active_z=r.corrected_active,
        held_z=r.corrected_partner,
        formation_rank=r.formation_rank,
        receiver_slot=r.receiver_slot,
        source_slot=word["source_route_slot"],
    )
    arms = {}
    for op in ("withhold", "repair", "exchange"):
        (forward,) = terms(BINARY, op, stock, 0, 0)
        a, b = forward["output"]
        flux, other = forward["outward_flux_thirds"]
        (back,) = terms(BINARY, op, a, b, flux)
        assert back["output"] == [stock, 0] and back["outward_flux_thirds"] == [0, 0]
        assert [a, b] == ([0, stock] if op == "exchange" else [stock, 0])
        assert CHARGE[b] == -flux == other
        if op == "exchange":
            assert [flux, other] == [r.booked_outward_thirds, r.receiver_outward_thirds]
            assert back["outward_flux_thirds"] == [
                r.booked_returned_thirds,
                r.receiver_returned_thirds,
            ]
        arms[op] = {
            "receiver_charge_thirds": CHARGE[b],
            "receiver_vacancy_probe": str(probe(BINARY, b)),
            "booked_link_flux_thirds": flux,
            "booked_link_electric_energy": field_energy(flux),
            "inverse_restores_opening": True,
        }
    result["matched_one_gate"] = arms
    gates = chamber(m, r)
    if gates:
        result["second_gate_acquisition"] = describe(
            m, r, gates, BINARY, ARCHIVE / RUN / "material", native
        )
        result["matched_two_gate"] = {
            k: route_panel(BINARY, stock, *ops) for k, ops in ARMS.items()
        }
    return result


def quark(m, cat, directory):
    db, out = component(cat, directory, RIM)
    db.close()
    survey, _ = released("quark-rims")
    ref = survey["representative"]
    assert ref["component_id"] == RIM
    lead = ref["oriented_rim"][0]
    edges = m.walk(lead["first_row"], lead["slot"])
    actual = m.describe(RIM, ref["face_id"], edges)
    assert ref == actual
    lower = set(ref["paths"]["lower"]["rows"])
    upper = set(ref["paths"]["upper"]["rows"])
    ledger = {"internal_lower": [], "internal_upper": [], "crossing": []}
    assert not lower & upper and len(lower | upper) == 6
    for e in ref["oriented_rim"]:
        endpoints = {e["first_row"], e["second_row"]}
        group = (
            "internal_lower"
            if endpoints <= lower
            else "internal_upper"
            if endpoints <= upper
            else "crossing"
        )
        ledger[group].append(
            {k: e[k] for k in ("first_row", "second_row", "first_primary_thirds")}
        )
    for group in ledger.values():
        for edge in group:
            edge["electric_energy"] = field_energy(edge["first_primary_thirds"])
    summed = sum(
        Fraction(e["electric_energy"]) for group in ledger.values() for e in group
    )
    assert len(edges) == sum(map(len, ledger.values())) == 6
    panel, _ = released("rim-transfer")
    named = panel["archive"]["witnesses"]
    native_arms = named_selective_control(
        named["named_lower"], named["named_upper"], BINARY
    )
    assert native_arms == panel["commissioned"]["named_selective_control"]
    out.update(
        path_charges_thirds=ref["paths"],
        face_id=ref["face_id"],
        six_rim_edges=ledger,
        whole_six_rim_electric_energy=str(summed),
        matched_reservation=native_arms,
    )
    return out


def run():
    audit, cat, directory = metadata(RUN)
    survey, h = released("weak-specimen-ranking")
    native = json.loads((ARCHIVE / RUN / "manifest.json").read_bytes())
    m = NativeRims(
        ARCHIVE / RUN / "material",
        native["owners"],
        int(cat["meta"]["boards"][0]["address_base"]),
    )
    assert survey["native_manifest_sha256"] == audit["manifest_sha256"]
    cases = [
        weak(m, cat, directory, item, native)
        for item in survey["branches"]["lower"]["top_bookings"]
    ]
    assert len(cases) == survey["branches"]["lower"]["first_place_ties"] == 4
    return {
        "run": RUN,
        "manifest_sha256": audit["manifest_sha256"],
        "catalogue_sha256": audit["catalogue_sha256"],
        "published_input_hashes": {
            k: released(k)[1]
            for k in (
                "weak-specimen-ranking",
                "quark-rims",
                "weak-two-hop",
                "rim-transfer",
            )
        },
        "selected_lower_sources": cases,
        "selected_quark_rim": quark(m, cat, directory),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = HERE / "candidate_replay.json"
    report = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        assert report == out.read_text()
        print(
            "Verified all four lower bookmarks, their gate controls and both nominated rim paths."
        )
    else:
        out.write_text(report)
