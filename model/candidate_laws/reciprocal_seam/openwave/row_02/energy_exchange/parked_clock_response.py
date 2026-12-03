"""Compare a charged bank with the same bank empty using two local clocks and a journal."""

from fractions import Fraction as F
from math import acos

from model.experiments.joined_seam.replay import LOADS, VACANT, WEAK_DOWN
from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ....experiments.causal_order import versioned_repair
from .charge_delivery import FACE, verify_delivery_face
from .orbital_charge_phase import source_records
from .staged_echo import CAMERAS, CLOCK, RECEIVER, RIM, SOURCE, closed_loop, form, graph_for


def prepare(coin, delivered, match_display=False):
    edges, initial, stocks = form(coin)
    oriented = closed_loop(FACE)
    edges = sorted({tuple(sorted(edge)) for edge in edges + oriented})
    baseline = ElectricField(edges, initial)
    circulation = {tuple(sorted((a, b))): 1 if a < b else -1 for a, b in oriented}
    flux = {edge: baseline.read(*edge) + circulation.get(edge, 0) for edge in edges}
    if match_display:
        # Closed circuits leave the vacant bank's divergence unchanged. The
        # near-face circuit adds three at the transfer link and 18 to its
        # oriented sum. The adjacent rim removes 15 from that sum.
        assert not delivered
        for face, strength in ((FACE, 3), (RIM, 15)):
            for a, b in closed_loop(face):
                edge = tuple(sorted((a, b)))
                flux[edge] += strength if a < b else -strength
    field = ElectricField(edges, flux, faces=[FACE])
    if delivered:
        term = swap_term(stocks[SOURCE], stocks[RECEIVER], field.read(SOURCE, RECEIVER))
        field.apply_term(SOURCE, RECEIVER, term)
        stocks[SOURCE], stocks[RECEIVER] = term.left, term.right
        assert term.flux - term.prior_flux == 3
    assert stocks[RECEIVER] == (WEAK_DOWN if delivered else VACANT)
    assert all(field.enclosed([site]) == CHARGE_THIRDS[stocks.get(site, VACANT)] for site in field.divergence())
    return field, stocks


def field_panel(coin, delivered, near_step, match_display=False):
    # The tag stays parked; the clock near the bank responds to the field
    # containing the charge-bearing link. The reference has its own face.
    near, stocks = prepare(coin, delivered, match_display)
    far_edges = closed_loop(CLOCK)
    far = ElectricField(far_edges, dict.fromkeys(far_edges, 1), faces=[CLOCK])
    near_edge = (RECEIVER, SOURCE)
    far_edge = far_edges[0]
    near_raw, far_raw = [near.read(*near_edge)], [far.read(*far_edge)]
    charges = []
    for _ in range(8):
        quiet, = repair_terms(stocks[SOURCE], stocks[RECEIVER], near.read(SOURCE, RECEIVER))
        assert (quiet.left, quiet.right, quiet.flux, quiet.amplitude) == (
            stocks[SOURCE], stocks[RECEIVER], quiet.prior_flux, 1)
        near.apply_term(SOURCE, RECEIVER, quiet)
        near.step(near_step)
        far.step(F(1, 3))
        near_raw.append(near.read(*near_edge))
        far_raw.append(far.read(*far_edge))
        charges.append(near.enclosed([RECEIVER]))
        assert near.read(*near_edge) == -near.read(SOURCE, RECEIVER)
        assert far.read(*far_edge) == -far.read(*reversed(far_edge))
    assert set(charges) == {CHARGE_THIRDS[stocks[RECEIVER]]}

    def read_frequency(raw):
        # A single observer reads its own signed seam before and after each
        # appointment. Constant backgrounds cancel in successive differences.
        kicks = [after - before for before, after in zip(raw, raw[1:])]
        coefficient = (kicks[0] + kicks[2]) / kicks[1]
        residuals = [c - coefficient * b + a for a, b, c in zip(kicks[1:], kicks[2:], kicks[3:])]
        assert residuals == [0] * 5
        return {"outward_seam_readings": list(map(str, raw)), "initial_kick": str(kicks[0]),
                "twice_cosine": str(coefficient), "held_out_recurrence_errors": list(map(str, residuals)),
                "principal_radians_per_appointment": acos(float(coefficient / 2))}

    near_hand, far_hand = read_frequency(near_raw), read_frequency(far_raw)
    assert F(near_hand["twice_cosine"]) == 2 - 6 * near_step ** 2
    assert F(far_hand["twice_cosine"]) == F(4, 3)
    return {"formation_coin": coin, "bank_load": LOADS[stocks[RECEIVER]],
            "bank_enclosed_thirds": str(charges[0]), "near_step": str(near_step),
            "reference_step": "1/3", "near_read_by_bank": near_hand, "reference_read": far_hand,
            "near_to_reference_rate_ratio": near_hand["principal_radians_per_appointment"] /
                                             far_hand["principal_radians_per_appointment"]}


def journal_panel(rows, delivered, hold_seam):
    ordered = sorted(FACE)
    bank = ordered.index(RECEIVER)
    source = ordered.index(SOURCE)
    edges = {frozenset(link) for link in closed_loop(FACE)}
    if hold_seam:
        edges.remove(frozenset((SOURCE, RECEIVER)))
    ports = [[(slot, ordered.index(peer)) for slot, peer in enumerate(rows[site][4])
              if frozenset((site, peer)) in edges] for site in ordered]
    _, stocks = prepare(0, delivered)
    loads = [LOADS[stocks.get(site, VACANT)] for site in ordered]
    hist, _, _ = versioned_repair.run(ports, loads, "ascending", reference_digest=False)
    reverse, _, _ = versioned_repair.run(ports, loads, "descending", reference_digest=False)
    assert hist == reverse

    # Pool every productive local version and every actual value-supplying
    # read on the enrolled ring. The two tips belong to the same bank.
    ancestry = {}
    for owner, versions in enumerate(hist):
        for v, version in enumerate(versions):
            parents = [] if v == 0 else [(owner, v - 1)]
            for slot, peer, prev, mask in version.deliveries:
                assert (slot, peer) in ports[owner] and prev == v - 1
                for origin in versioned_repair.indices(mask):
                    assert versioned_repair.read(hist[peer][prev], origin) == versioned_repair.read(version, origin)
                parents.append((peer, prev))
            ancestry[owner, v] = parents

    def ancestors(tip):
        pending, seen = [tip], set()
        while pending:
            node = pending.pop()
            if node not in seen:
                seen.add(node)
                pending.extend(ancestry[node])
        return seen

    anchor = bank, 0
    counts = [sum(anchor in ancestors(e) for e in ancestors((bank, v))) for v in (1, 2, 3)]
    bank_read = versioned_repair.read(hist[bank][0], bank)
    arrival = next(i for i, row in enumerate(hist[source]) if row.known & (1 << bank))
    assert versioned_repair.read(hist[source][arrival], bank) == bank_read
    return {"bank_load_record": bank_read, "source_first_version_reading_bank_load": arrival,
            "bank_productive_versions": len(hist[bank]) - 1, "inclusive_diamond_counts_at_versions_1_2_3": counts,
            "interval_3_to_interval_1_count_ratio": str(F(counts[-1], counts[0]))}


def clock_response_study(archive=None):
    source = source_records(archive)
    rows, graph = graph_for(CAMERAS, "face")
    if archive is not None:
        matter_edges, _, _ = form(0)
        verify_delivery_face(archive, source["run"], rows, [*matter_edges, *closed_loop(FACE), *closed_loop(CLOCK)])
    for face in (FACE, CLOCK, RIM):
        assert all(b in graph[a] for a, b in closed_loop(face))
    assert set(FACE).isdisjoint(CLOCK)
    field = [field_panel(c, delivered, F(1, 3)) for c in (0, 1) for delivered in (False, True)]
    assert {p["near_to_reference_rate_ratio"] for p in field} == {1.0}
    assert field[0]["near_read_by_bank"]["initial_kick"] != field[1]["near_read_by_bank"]["initial_kick"]
    control = field_panel(0, True, F(1, 6))
    assert F(control["near_read_by_bank"]["twice_cosine"]) == F(11, 6)
    mimic = field_panel(0, False, F(1, 3), match_display=True)
    assert mimic["bank_enclosed_thirds"] == "0"
    assert mimic["near_read_by_bank"] == field[1]["near_read_by_bank"]
    assert mimic["reference_read"] == field[1]["reference_read"]
    journal = [journal_panel(rows, loaded, False) for loaded in (False, True)]
    seam_held = journal_panel(rows, True, True)
    assert journal[0]["bank_load_record"] == 0 and journal[1]["bank_load_record"] == 1
    for key in ("source_first_version_reading_bank_load", "bank_productive_versions",
                "inclusive_diamond_counts_at_versions_1_2_3"):
        assert journal[0][key] == journal[1][key]
    assert seam_held["source_first_version_reading_bank_load"] > journal[1]["source_first_version_reading_bank_load"]
    return {"release": source["release"], "run": source["run"], "manifest_sha256": source["manifest_sha256"],
            "near_face": FACE, "reference_face": CLOCK, "reference_owner": CLOCK[0], "bank": RECEIVER,
            "field_panels_vacant_occupied_by_coin": field, "near_half_step_control": control,
            "vacant_bank_with_matched_clock_displays": mimic,
            "extra_circulations_near_and_rim_thirds": [3, 15],
            "fresh_journal_vacant_occupied": journal, "held_source_bank_seam_control": seam_held,
            "scope": "Matched final-law preparations park the lower charge at source or deliver it to bank. "
                     "The bank's clock face includes the transfer seam. Two local exact flux readers "
                     "resolve its initial display and its recurrence on the discrete frequency branch [0,pi]. "
                     "The fresh ring journal publishes separate sharp loads after the custody decision. "
                     "Its complete ancestry comprises the enrolled ring's productive value-supplying and local records. "
                     "This count comparison has no independently certified 1+3 diamond-volume refinement or "
                     "law mapping a bank rest energy into the two clock rates. A common energy per stock never "
                     "enters either reader. No gravitational mass or upper mass bound follows from equal rates."}
