"""Compare the two birth alternatives on the six catalogued Level 202 weak-Z deliveries."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from model.experiments.joined_seam.replay import LOADS, WEAK_DOWN, WEAK_UP
from ...electric import CHARGE_THIRDS, SHARP_STOCKS, ElectricField, repair_terms, swap_term
from ..receipts import matches
from .phase_domain import chart, enrolled_hexagons, require


HERE = Path(__file__).resolve().parent
CATALOGUES = HERE.parent / "flux_settling_20261203/excitation_catalogue"
INPUTS = HERE / "catalogue-phase-inputs.json"
INPUT_HASH = "481d7a4b24fb6a8564d9a9f35ee163f742d76278d76b380609a537eba26918ba"
RUNS = ("level202-r2582", "level202-r3000", "level202-r7904")
TAGS = ("lower_z", "upper_z")


def verify_terminal(case, entry, base):
    source, partner, receiver = case["terminals"]
    a, b, r = (t["offset"] for t in case["terminals"])
    require(len({a,b,r}) == 3, "The catalogue terminal requires a distinct receiver")
    for t, name, row in zip(case["terminals"], ("station", "partner", "receiver"),
                            ("row_index", "partner_row", "receiver_row"), strict=True):
        require(t["archive_row"] == entry[row] and str(base + t["offset"]) == entry[name]
                and len(t["material"]) == 48 and len(t["electric"]) == 8, "Wrong archived observer")
    s, p, z = (t["material"] for t in case["terminals"])
    e, f, g = (t["electric"] for t in case["terminals"])
    birth_slots, delivery_slots = case["links"]
    i, j = birth_slots if a < b else birth_slots[::-1]
    u, v = delivery_slots if a < r else delivery_slots[::-1]
    require([i,j] == [entry["first_slot"],entry["partner_slot"]] and s[1:4] == [1,2,i] and p[1:4] == [1,2,j]
            and s[4+i] >> 4 == p[4+j] >> 4 == 1
            and int.from_bytes(s[8+2*i:10+2*i], "little") == entry["formation_rank"]
            == int.from_bytes(p[8+2*j:10+2*j], "little"), "Different strict formation")
    require(e[i] == entry["primary_flux_thirds"] == -f[j] == -entry["partner_primary_flux_thirds"]
            and e[5:7] == [entry["initial_charge_thirds"],entry["settled_charge_thirds"]]
            and f[5:7] == [entry["partner_initial_charge_thirds"],entry["partner_settled_charge_thirds"]],
            "The primary electric and matter records disagree")
    raw, held = entry["raw_active"], entry["raw_partner"]
    bit, partner_bit = entry["corrected_active"], entry["corrected_partner"]
    held_axis = "XYZ".index(entry["partner_axis"])
    require(entry["active_axis"] == "Z" and bit == TAGS.index(case["tag"]) and s[22:24] == [1,u]
            and s[34] == 2 + 4 * held_axis and s[35:37] == [raw+2*held, bit+2*partner_bit],
            "The source joint axes or terminal bits differ from the catalogue")
    require(p[22] == 3 and p[45:47] == [held_axis, held+2*partner_bit],
            "The passive forming partner has a different held axis or terminal bit")
    active_copy = z[37+v]
    require(active_copy == 16+2*raw+bit, "The receiver has a different active Z record")
    terminal_records = {
        "active": {"axis": "XYZ"[s[34] & 3], "source_raw_corrected": [s[35] & 1, s[36] & 1],
                   "receiver_raw_corrected": [(active_copy >> 1) & 1, active_copy & 1]},
        "held": {"source_axis": "XYZ"[s[34] >> 2], "partner_axis": "XYZ"[p[45]],
                 "source_raw_corrected": [s[35] >> 1, s[36] >> 1],
                 "partner_raw_corrected": [p[46] & 1, p[46] >> 1]}}
    require((e[7],g[7]) == (u,v) and e[u] == -g[v] and e[3:5] == [-g[3],-g[4]]
            and e[3:5] == [entry["booked_outward_thirds"],entry["booked_returned_thirds"]]
            and g[3:5] == [entry["receiver_outward_thirds"],entry["receiver_returned_thirds"]],
            "Different booked electric out-and-back record")
    # The commissioned superposition spans both strict alternatives at the actual orientation.
    # The archived signed primary and terminal instrument read separate copies.
    terms = repair_terms(SHARP_STOCKS[s[4+i] & 3], SHARP_STOCKS[p[4+j] & 3])
    weights = {stock: sum(abs(t.amplitude)**2 for t in terms if t.left == stock)
               for stock in (WEAK_UP, WEAK_DOWN)}
    require(all(2*w == 1 for w in weights.values()), "Missing birth branch")
    observed = [t for t in terms if t.flux == e[i] and CHARGE_THIRDS[t.left] == e[6]]
    require(len(observed) == 2 and all(CHARGE_THIRDS[t.right] == f[6] for t in observed),
            "The archived sharp sector is absent from the source law")
    # A recorded colour third can have three colour labels. Test each compatible label.
    require(z[2] in (0, 1) and z[3] == 255, "Receiver belongs to a second formation")
    spectators = [k for k,q in enumerate(CHARGE_THIRDS) if q == g[6] and LOADS[k] == z[1]]
    require(bool(spectators), "No receiver preparation at the observed charge and load")
    for stock in spectators:
        sharp = swap_term(observed[0].left, stock, e[u])
        require(sharp.flux == e[3] and swap_term(sharp.left, sharp.right, sharp.flux).flux == e[4],
                "The settled charge sector does not reproduce the archived booking")
        cuts = {t.left: (t.flux, swap_term(t.left, stock, e[u]).flux) for t in terms}
        require(tuple(x-y for x,y in zip(cuts[WEAK_UP],cuts[WEAK_DOWN], strict=True)) == (3,-3),
                "The launch contrast depends on the receiver label")
    return {"component_id": entry["component_id"], "source_partner_receiver": [a,b,r],
            "formation_rank": entry["formation_rank"], "archived_primary_outward_thirds": e[i],
            "archived_terminal_lower_z": bit == 0, "terminal_records": terminal_records,
            "booked_outward_and_return_thirds": e[3:5],
            "receiver_load": z[1], "receiver_sharp_charge_thirds": g[6], "compatible_spectator_labels": spectators}


def magnetic_reads(case, radius, paths):
    """Replay the difference on matched copies by linearity of the reversible sharp field step."""
    sites = {a for a,ring in case["sites"] if ring <= radius}
    pairs = [(a,b) for a,b,rank,*_ in case["gateways"] if a in sites and b in sites and rank is not None]
    adjacent = {a:set() for a in sites}
    for a,b in pairs:
        adjacent[a].add(b)
        adjacent[b].add(a)
    faces = enrolled_hexagons(adjacent)
    readings = {}
    for name, path in paths.items():
        initial = {(a,b):3 for a,b in zip(path,path[1:])}
        field = ElectricField(pairs, initial, faces=faces)
        lags = []
        for _ in range(3):
            field.step()
            nonzero = [(f,field._magnetic[f]) for f in faces if field._magnetic[f]]
            first = (list(nonzero[0][0]), str(nonzero[0][1])) if nonzero else None
            lags.append({"distinguishing_faces": len(nonzero), "first_face_and_difference": first})
        readings[name] = lags
    return readings


def specimen(case):
    raw = (CATALOGUES / (case["run"] + ".json")).read_bytes()
    require(sha256(raw).hexdigest() == case["catalogue_sha256"], "Different published excitation catalogue")
    index = json.loads(raw)
    require(case["radius"] == 12 and index["run"] == case["run"], "Different release or camera")
    entry = index["weak_branches"][case["tag"]]["representative"]
    receipt = verify_terminal(case, entry, int(index["address_base"]))
    a,b,r = receipt["source_partner_receiver"]
    panels = []
    for radius in (8,12):
        data = chart(case, radius)
        birth, = [s for s in data["births"] if set(s["source"]) == {a,b}]
        require(birth["rank"] == entry["formation_rank"], "The chart and catalogue births differ")
        booking = [test[2] for test in birth["booked"] if test[:2] == [a,r]]
        paths = {"ordinary": (a,b)}
        if booking:
            paths["booked"] = (r,a,b)
        require(len(booking) <= 1, "Duplicate catalogue route")
        panels.append({"radius": radius, "owners": data["owners"], "faces": data["hexagons"],
                       "ordinary": birth["ordinary"], "booked": booking[0] if booking else "outside_enrolled_chart",
                       "first_three_field_updates": magnetic_reads(case,radius,paths)})
    return {"run":case["run"], "tag":case["tag"], "total_deliveries_of_tag":index["weak_branches"][case["tag"]]["deliveries"],
            "clipped_camera_owners":case["clipped"], **receipt, "panels":panels}


def result():
    raw = INPUTS.read_bytes()
    require(sha256(raw).hexdigest() == INPUT_HASH, "Different catalogue cameras or terminal bytes")
    cases = json.loads(raw)
    require([(c["run"], c["tag"]) for c in cases] == [(r,t) for r in RUNS for t in TAGS],
            "Incomplete preselected set of catalogue leads")
    return {"inputs_sha256": INPUT_HASH, "cases": [specimen(case) for case in cases]}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(HERE / "catalogue-phase.json", data), "Different catalogue release comparison")
        print("Verified both weak-Z representatives on each of the three Level 202 releases.")
    else:
        print(json.dumps(data, indent=2))
