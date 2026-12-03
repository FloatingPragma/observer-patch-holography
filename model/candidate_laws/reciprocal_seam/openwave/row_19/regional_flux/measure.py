"""Compare boundary receipts and regional stock balance on the entropy preparations."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....thermal_probes.work.work_probe import before, instrument, observed, trial
from ...row_26.regional_ranging import tag_instrument
from ..overlap_meter import CORRELATED, FAIR, INPUT, audit, mean

HERE = Path(__file__).resolve().parent
RESULT = HERE / "readings.json"
PATCH = (1, 3)


def require(ok, explanation):
    if not ok:
        raise ValueError(explanation)


def contrast(values):
    return mean(values, CORRELATED) - mean(values, FAIR)


def split(values):
    return Counter((values[0], values[3])) != Counter((values[1], values[2]))


def summarize(values):
    fair = mean(values, FAIR)
    correlated = mean(values, CORRELATED)
    squares = [x * x for x in values]
    return {
        "values": values,
        "independent_mean": str(fair),
        "correlated_mean": str(correlated),
        "difference": str(correlated - fair),
        "independent_variance": str(mean(squares, FAIR) - fair**2),
        "correlated_variance": str(mean(squares, CORRELATED) - correlated**2),
    }


def read_edges(rows, graph, reverse):
    # Each owner independently verifies its complete path of loads.
    for row in rows:
        history = observed(lambda owner: (graph[owner], row[owner]))
        for owner in range(len(graph)):
            history(owner)

    fields, transfers = {}, [[] for _ in rows]
    for a, neighbours in enumerate(graph):
        for slot, b in enumerate(neighbours):
            if a >= b:
                continue
            back = reverse[a][slot]
            records = []
            for arm, row in enumerate(rows):
                # Preserve abstentions, quiet contacts, reciprocal depths, ports,
                # and both owners' initial and settled readings in the assay.
                own, other = int(row[a, 4 + slot]), int(row[b, 4 + back])
                depth = int(row[a, 8 + 2 * slot]) + 256 * int(row[a, 9 + 2 * slot])
                records.append((own, other, depth, int(row[a, 0]), int(row[b, 0]),
                                int(row[a, 1]), int(row[b, 1])))
                if own >> 4 == 1:
                    donor, receiver = (a, b) if own & 3 == 2 else (b, a)
                    transfers[arm].append((depth, donor, receiver))
            fields[a, b] = records
    return fields, transfers


def work_clicks(rows, graph, boundary):
    """On separate copies, present each enrolled contact to the empty work weight."""
    all_counts = []
    for arm, row in enumerate(rows):
        history = observed(lambda owner: (graph[owner], row[owner]))
        clicks = []
        for (a, b), records in boundary.items():
            word, _, depth, *_ = records[arm]
            if word >> 4 == 3:
                clicks.append(None)
                continue
            own, peer = word & 3, (word >> 2) & 3
            # The ordinary forward pickup takes a vacancy in its first port.
            sites = [a, b] if own <= peer else [b, a]
            energy = instrument(history, sites, depth)
            result = trial(tuple(sorted((own, peer))), ["repair"], energy, "site", initial=0)
            click = result["secondary_load_excited"]
            require(click == int({own, peer} == {0, 2}), "Load pointer and sharp boundary disagree")
            clicks.append(click)
        all_counts.append(clicks)
    totals = [sum(c for c in clicks if c is not None) for clicks in all_counts]
    return dict(by_arm_and_boundary=all_counts, sum_of_separate_clicks=summarize(totals))


def conditional_pickup(rows, graph):
    """Test the two registered energy readings at the same incoming opportunity."""
    reports = []
    depth, ports = 26, [3, 0]
    for row in rows:
        history = observed(lambda owner: (graph[owner], row[owner]))
        contacts = [e for e in history(3)[2] if e[1] == 0]
        require(len(contacts) == 1 and contacts[0][0] == depth, "Wrong incoming opportunity")
        _, _, own, other, _ = contacts[0]
        loads = (own, other)
        internal_edges = sorted({tuple(sorted((a, b))) for a in ports for _, b, *_ in history(a)[2]})
        exterior = sorted({i for e in internal_edges for i in e} - set(ports))
        frozen_loads = {i: before(history, i, depth) for i in exterior}
        require(exterior == [1, 4, 16], "Changed set of enrolled neighbours")

        def pickups(energy):
            return {model: trial(loads, ["repair"], energy, model, initial=0) for model in ("site", "bond")}

        native = pickups(instrument(history, ports, depth))
        # Positive control on a matched copy. Retain the native enrolled edge list,
        # prepare a fixed double at 1, and keep every other outside load at the
        # undriven value for this opportunity. The meter reads the fixed snapshot.
        def held_snapshot(i):
            load = 2 if i == 1 else before(history, i, depth)
            return load, load, history(i)[2]

        held = pickups(instrument(held_snapshot, ports))
        reports.append(dict(native_input_at_3_and_0=loads, all_incident_enrolled_edges=internal_edges,
                            exterior_sites=exterior, exterior_loads=[frozen_loads[i] for i in exterior],
                            native_exterior=native, held_double_at_1=held))
    for field in ("native_exterior", "held_double_at_1"):
        for model in ("site", "bond"):
            require(reports[2][field][model] == reports[3][field][model],
                    "Conditioning on the native neighbour changed a work trajectory")
    require([r["native_exterior"]["site"]["weight_half_units"][-1] for r in reports] == [0, 0, 2, 2]
            and [r["native_exterior"]["bond"]["weight_half_units"][-1] for r in reports] == [0, 0, 1, 1]
            and [r["held_double_at_1"]["bond"]["secondary_load_excited"] for r in reports] == [0, 0, 1, 1],
            "Unexpected calibrated response or held-neighbour control")
    return reports


def quiet_control(rows, fields):
    """Replay every enrolled offer on both the ordinary and the quiet-only law."""
    final = []
    for arm, row in enumerate(rows):
        services = sorted((records[arm][2], a, b, records[arm][0]) for (a, b), records in fields.items()
                          if records[arm][0] >> 4 != 3)
        def simulate(law, check_native):
            stocks = row[:, 0].tolist()
            for _, a, b, word in services:
                if check_native:
                    require((stocks[a], stocks[b]) == (word & 3, (word >> 2) & 3), "Wrong pre-contact loads")
                stocks[a], stocks[b] = law(stocks[a], stocks[b])
            return stocks

        ordinary = simulate(lambda a, b: (1, 1) if {a, b} == {0, 2} else (a, b), True)
        require(ordinary == row[:, 1].tolist(), "Replay diverges from native released stocks")
        control = simulate(lambda a, b: (a, b), False)
        final.append([control[i] for i in PATCH])
    return final


def balance(region, rows, transfers):
    incoming, outgoing, internal, starts, finishes = [], [], [], [], []
    for row, moves in zip(rows, transfers, strict=True):
        gain = sum(a not in region and b in region for _, a, b in moves)
        loss = sum(a in region and b not in region for _, a, b in moves)
        start = sum(int(row[i, 0]) for i in region)
        end = sum(int(row[i, 1]) for i in region)
        require(start + gain - loss == end, "Stock in the region fails its independent boundary account")
        incoming.append(gain)
        outgoing.append(loss)
        internal.append(sum(a in region and b in region for _, a, b in moves))
        starts.append(start)
        finishes.append(end)
    return dict(incoming=incoming, outgoing=outgoing, internal=internal, initial=starts, final=finishes)


def journal_cuts(depths, rows, transfers, sources):
    cuts = []
    for depth in range(int(depths.max()) + 1):
        inside = set(map(int, np.flatnonzero(depths <= depth)))
        counts = balance(inside, rows, transfers)
        cuts.append(dict(maximum_arrival_version=depth, owners=sorted(inside),
                         encloses_both_source_seams=sources <= inside, **counts))
    return cuts


def replay():
    provenance = audit()
    require(provenance["source_word_order"] == [[0, 0], [0, 1], [1, 0], [1, 1]], "Changed source words")
    with np.load(INPUT, allow_pickle=False) as saved:
        rows, journals = saved["rows"], saved["receipts"]
        graph, reverse = saved["graph"].tolist(), saved["reverse"].tolist()
    # Bind the two fixed observers and the existing gap calibration independently
    # of which cut will have a nonzero interaction.
    work_file = HERE.parent / "connected-work.json"
    work = json.loads(work_file.read_text())
    require(work["candidate_seams"] == [list(PATCH)] and work["ordinary_forward_control_secondary_load"] == 1
            and work["native_receipt_sha256"] == provenance["input_sha256"], "Incompatible work calibration")
    require(np.all(journals != 65535) and np.all(journals >> 4 == journals[0] >> 4),
            "Cannot compare like arrival-defined regions across arms")
    fields, moves = read_edges(rows, graph, reverse)
    p = set(PATCH)
    boundary = {edge: records for edge, records in fields.items() if len(p.intersection(edge)) == 1}
    mixed_edges = [list(edge) for edge, records in fields.items() if split(records)]
    require(mixed_edges == [list(PATCH)], "Complete single-contact marginal changed on another edge")

    for r00, r01, r10, r11 in boundary.values():
        require((r00 == r01 and r10 == r11) or (r00 == r10 and r01 == r11),
                "Edge records violate the pairs in additive_boundary_contrast")

    # A complete transfer-by-transfer history, down to each shared contact
    # depth, distinguishes an empty boundary from a zero *net* boundary flow.
    depths = sorted({d for history in moves for d, a, b in history if len(p.intersection((a, b))) == 1})
    stages = []
    for cut in [0, *depths]:
        loads = []
        for row, history in zip(rows, moves, strict=True):
            local = {i: int(row[i, 0]) for i in p}
            for depth, a, b in history:
                if depth <= cut:
                    if a in p:
                        local[a] -= 1
                    if b in p:
                        local[b] += 1
            loads.append([local[i] for i in PATCH])
        stages.append(dict(through_contact_depth=cut, local_loads=loads,
                           both_single=summarize([int(q == [1, 1]) for q in loads])))
    require(stages[-1]["local_loads"] == rows[:, list(PATCH), 1].tolist(), "Final two-site readings differ")
    require(stages[0]["both_single"]["difference"] == "0" and stages[-1]["both_single"]["difference"] == "1/8",
            "Joint-occupation contrast differs")
    site_change = []
    for row in rows:
        twice_delta = sum((int(row[i, 1]) - 1)**2 - (int(row[i, 0]) - 1)**2 for i in p)
        site_change.append(twice_delta)
    require(contrast(site_change) == 0, "Ordinary site balance developed a connected difference")
    work_assay = work_clicks(rows, graph, boundary)
    patch = balance(p, rows, moves)
    net = [a-b for a,b in zip(patch["incoming"], patch["outgoing"], strict=True)]
    require(net == [0, -1, 1, 0], "Unexpected net transfer control")

    centers = journals[0] >> 4
    sources = {0, 16, 1, 25}
    regions = {
        "pair_union": journal_cuts(centers[list(PATCH)].min(axis=0), rows, moves, sources),
        "reader_13": journal_cuts(centers[13], rows, moves, sources),
    }
    # Poll both ends through the separately defined journal-challenge reader.
    echoes = []
    for journal in journals:
        closed, _ = tag_instrument(np.asarray(graph), journal)
        echoes.append([[closed((b,), center=a), closed((a,), center=b)] for a, b in boundary])
    require(all(arm == echoes[0] for arm in echoes), "Boundary echo readout depends on the word")
    boundaries = [dict(endpoints=list(edge), words=records, reciprocal_echoes=echo)
                  for (edge, records), echo in zip(boundary.items(), echoes[0], strict=True)]
    quiet_only = quiet_control(rows, fields)
    return {
        "law": "Reciprocal Seam v3", "sphere_observers": len(graph), "seed": provenance["seed"],
        "input_sha256": provenance["input_sha256"], "work_receipt_sha256": sha256(work_file.read_bytes()).hexdigest(),
        "ordinary_forward_control_secondary_gaps": work["ordinary_forward_control_secondary_load"],
        "reader": 13, "source_words": provenance["source_word_order"], "independent_counts": FAIR,
        "correlated_counts": CORRELATED, "region": list(PATCH), "wire_count": len(fields),
        "rank_26_conditional_pickup": conditional_pickup(rows, graph),
        "mixed_single_edge_records": mixed_edges, "work_seam_records": fields[PATCH],
        "boundary_record_fields": ["lower_endpoint_word", "upper_endpoint_word", "agreed_contact_depth",
                                   "initial_lower", "initial_upper", "final_lower", "final_upper"],
        "boundary_records": boundaries, "ordinary_forward_pickups": work_assay, "source_patch_boundary_account": patch, "signed_inward_stock": summarize(net),
        "time_resolved_pair_readout": stages,
        "change_in_ordinary_site_assignment_in_half_gaps": summarize(site_change),
        "control_quiet_identity_at_all_contacts": {
            "terminal_patch_loads": quiet_only, "both_single": summarize([int(q == [1, 1]) for q in quiet_only]),
            "net_stock": [0]*len(rows)},
        "cuts": regions,
        "time_reference": "Two-ended contact depths order local primary services. Echoes use local journal versions.",
        "inference": "The four complete exterior contact marginals have zero mixed difference. Every fixed additive tariff on these boundary records has zero change in ensemble mean, including tariffs using measured address and depth. A joint-occupation storage term requires a separate connected contribution to a regional first law.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    receipt = json.dumps(replay(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(RESULT.read_text() == receipt, "Regional record differs from deposit")
        print("Verified four complete boundary balances, 23 nested cuts, joint storage and reciprocal echo controls.")
    else:
        print(receipt, end="")
