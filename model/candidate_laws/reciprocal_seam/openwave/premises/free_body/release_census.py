"""Method B of the free-body census: the release's archived rows and the registered Python law.

From the RER root, after collider_census.mjs:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/free_body/release_census.py

Shares no code with method A (collider_census.mjs):
  * settlement read from the release's archived 48-byte primary rows (production kernel), compared field
    by field with the collider replay in collider-settlement.json;
  * operations from the registered law: electric.repair_terms, electric.swap_term,
    joined_seam.replay.charged_write (unguarded control), coupled.joint_structure (port pulses, signed
    charts and terminal trials in exact cyclotomic arithmetic), electric.ElectricField (source-free face
    step), joined_seam.replay.one_cell_spatial_channel (clock exposure generator);
  * the gateway receipts that the release recorded for every settled single;
  * the complete alphabet of the registered terms on all 49 ordered label pairs.
Writes release-census.json beside this file.
"""
import json
import os
import re
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, flux_after, repair_terms, swap_term  # noqa: E402
from model.experiments.joined_seam.replay import KAPPA, LOADS, charged_write  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
RUNS = RER / "model/candidate_laws/reciprocal_seam/runs"
# Release run manifests (level1/manifest.json, level2/manifest.json) and the primary-row digests they list.
MANIFEST_SHA256 = {1: "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
                   2: "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"}
MANIFEST_PRIMARY_ROWS_SHA256 = {1: "01741517ec180547959f4bcc4a11a32a1be2b951f77296aede5186b8bbe28d8a",
                                2: "a3f989aa83af6d3b13746c03f96d9c7421e86f4aa4d6a9a3a2c713e5d7967976"}

LOAD = (0, 1, 1, 1, 1, 1, 2)
NC = (0, 1, 1, 1, 0, 0, 0)
NW = (0, 0, 0, 0, 1, 1, 2)
Q3 = CHARGE_THIRDS
assert tuple(LOADS) == LOAD == tuple(a + b for a, b in zip(NC, NW))


def file_sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def prob(amplitude):
    return sp.nsimplify(sp.Abs(sp.sympify(amplitude)) ** 2)


# ---------------------------------------------------------------- operations as term lists
# Each returns [(left', right', probability, outward flux change at the single's end)].
def op_contact(x, y):
    return [(t.left, t.right, prob(t.amplitude), t.flux - t.prior_flux) for t in repair_terms(x, y, 0)]


def op_exchange(x, y):
    t = swap_term(x, y, 0)
    return [(t.left, t.right, prob(t.amplitude), t.flux - t.prior_flux)]


def op_exchange_inverse(x, y):
    t = swap_term(x, y, 0)
    u = swap_term(t.left, t.right, t.flux)
    return [(u.left, u.right, prob(t.amplitude) * prob(u.amplitude), u.flux)]


def op_abstain(x, y):
    return [(x, y, sp.Integer(1), 0)]


def op_changed_exchange(x, y):  # changed law A: a quiet service becomes a full exchange
    terms = repair_terms(x, y, 0)
    if len(terms) == 1:
        return op_exchange(x, y)
    return [(t.left, t.right, prob(t.amplitude), t.flux) for t in terms]


def op_changed_unguarded(x, y):  # changed law B: the joined-seam write with no coarse guard
    return [(a, b, prob(amp), flux_after(x, y, a, b, 0)) for (_, _, a, b), amp in charged_write(x, y).items()]


OPS = {
    "ordinary_contact": ("native", op_contact),
    "abstention": ("native", op_abstain),
    "booked_exchange": ("booked", op_exchange),
    "booked_exchange_then_inverse": ("booked", op_exchange_inverse),
    "changed_quiet_to_exchange": ("changed law (control)", op_changed_exchange),
    "changed_unguarded_write": ("changed law (control)", op_changed_unguarded),
}


def classify(op, x, y):
    """Exact probabilities that the single at the left end moves, changes its own constituent counts,
    changes the two-stock totals, or changes the peer's label or seam flux."""
    ambiguous = x == y
    moved = own = total = peer = sp.Integer(0)
    for a, b, p, dflux in op(x, y):
        moves = (not ambiguous) and a == y and b == x
        if moves:
            moved += p
        mine = b if moves else a
        if (NC[mine], NW[mine]) != (NC[x], NW[x]):
            own += p
        if (NC[a] + NC[b], NW[a] + NW[b]) != (NC[x] + NC[y], NW[x] + NW[y]):
            total += p
        if b != y or dflux != 0:
            peer += p
    return ambiguous, moved, own, total, peer


# ---------------------------------------------------------------- archived release rows
def npz_path(level):
    return RUNS / f"level{level}-seed{SEED}.npz"


def decode(level):
    with np.load(npz_path(level), allow_pickle=False) as z:
        rows, nb, rev, electric = z["primary_rows"], z["neighbors"], z["reverse"], z["electric"]
    rows_sha = sha256(np.ascontiguousarray(rows)).hexdigest()
    if rows_sha != MANIFEST_PRIMARY_ROWS_SHA256[level]:
        raise SystemExit(f"Level {level} primary rows differ from the release manifest")
    owners = []
    for i, r in enumerate(rows):
        owners.append({
            "home": int(r[0]), "load": int(r[1]), "payload": int(r[2]), "partner": int(r[3]),
            "words": [int(v) for v in r[4:7]], "offered": int(r[7]),
            "depth": [int(r[8 + 2 * k]) | int(r[9 + 2 * k]) << 8 for k in range(3)],
            "terminal": int(r[22]), "sibling_slot": int(r[23]), "chart": int(r[24]), "trial": int(r[29]),
            "peers": [int(v) for v in nb[i]], "back": [int(v) for v in rev[i]],
            "electric": [int(v) for v in electric[i]],
        })
    return owners, rows_sha


def compare_with_collider(level, owners):
    ldc = json.loads((HERE / "collider-settlement.json").read_text())["spheres"][f"L{level}"]
    triple = lambda k, i: ldc[k][3 * i:3 * i + 3]
    mismatch = {k: 0 for k in ("home", "load", "formed_vs_payload", "partner", "words", "offered", "peers", "back", "ranks")}
    assert len(owners) == len(ldc["home"])
    for i, o in enumerate(owners):
        mismatch["home"] += o["home"] != ldc["home"][i]
        mismatch["load"] += o["load"] != ldc["load"][i]
        payload_from_ldc = 0 if ldc["load"][i] != 1 else (1 if ldc["formed"][i] == 1 else 2)
        mismatch["formed_vs_payload"] += o["payload"] != payload_from_ldc
        mismatch["partner"] += o["partner"] != ldc["partner"][i]
        mismatch["words"] += o["words"] != triple("words", i)
        mismatch["offered"] += o["offered"] != ldc["offered"][i]
        mismatch["peers"] += o["peers"] != triple("peers", i)
        mismatch["back"] += o["back"] != triple("back", i)
        mismatch["ranks"] += o["depth"] != triple("ranks", i)
    return mismatch


def codes(o):
    if o["load"] == 0:
        return [0]
    if o["load"] == 2:
        return [6]
    return [4, 5] if o["payload"] == 2 else [1, 2, 3, 4, 5]


def enrolled(owners, i, s):
    o = owners[i]
    j, t = o["peers"][s], o["back"][s]
    return bool(o["offered"] >> s & 1) and bool(owners[j]["offered"] >> t & 1)


def sphere_census(level, owners):
    singles = [i for i, o in enumerate(owners) if o["load"] == 1]
    per = {name: {"kind": kind, "instances": 0, "instances_moving": 0, "instances_changing_own_constituents": 0,
                  "instances_changing_total_constituents": 0, "instances_changing_peer_record": 0,
                  "moved_probability_sum": sp.Integer(0), "singles_moved": 0}
           for name, (kind, _) in OPS.items()}
    # Fixed point: the settled word is quiet on every enrolled contact.
    ready = sum(1 for i in range(len(owners)) for s in range(3)
                if owners[i]["peers"][s] > i and enrolled(owners, i, s)
                and abs(owners[i]["load"] - owners[owners[i]["peers"][s]]["load"]) == 2)
    for i in singles:
        o = owners[i]
        moved_by = set()
        for s in range(3):
            j = o["peers"][s]
            en = enrolled(owners, i, s)
            for name, (_, op) in OPS.items():
                if (name == "abstention") == en:
                    continue
                rec = per[name]
                rec["instances"] += 1
                flags = [False] * 4
                psum, n = sp.Integer(0), 0
                for x in codes(o):
                    for y in codes(owners[j]):
                        amb, mv, own, tot, peer = classify(op, x, y)
                        flags = [flags[0] or mv != 0, flags[1] or own != 0, flags[2] or tot != 0, flags[3] or peer != 0]
                        if not amb:
                            psum += mv
                            n += 1
                rec["instances_moving"] += flags[0]
                rec["instances_changing_own_constituents"] += flags[1]
                rec["instances_changing_total_constituents"] += flags[2]
                rec["instances_changing_peer_record"] += flags[3]
                if n:
                    rec["moved_probability_sum"] += psum / n
                if flags[0]:
                    moved_by.add(name)
        for name in moved_by:
            per[name]["singles_moved"] += 1
    for rec in per.values():
        rec["moved_probability_sum"] = str(rec["moved_probability_sum"])
    terminal = {}
    for o in owners:
        terminal[o["terminal"]] = terminal.get(o["terminal"], 0) + 1
    return {
        "settled_loads_0_1_2": [sum(o["load"] == v for o in owners) for v in range(3)],
        "settled_singles": len(singles),
        "prepared_code_singles": sum(owners[i]["payload"] == 1 for i in singles),
        "formed_weak_halves": sum(owners[i]["payload"] == 2 for i in singles),
        "strict_ready_enrolled_contacts_after_settlement": ready,
        "terminal_status_counts": {str(k): v for k, v in sorted(terminal.items())},
        "operations": per,
    }


def release_receipts(owners):
    """The services the release itself recorded for every settled single: receipt words (status, own
    load, peer load) at both ends, the primary flux change and the order relative to a formation."""
    tally = {"services_with_single_present": 0, "quiet": 0, "strict": 0, "peer_receipt_agrees": 0,
             "primary_flux_change_nonzero_on_quiet_gateways": 0,
             "after_formation_services_of_formed_halves": 0, "after_formation_quiet": 0}
    for o in owners:
        if o["load"] != 1:
            continue
        formed = o["payload"] == 2
        birth = o["depth"][o["partner"]] if formed else 0
        for s in range(3):
            w = o["words"][s]
            if w == 255:
                continue
            status, own, peer = w >> 4, w & 3, w >> 2 & 3
            if status == 3 or own != 1:
                continue  # abstention, or the formation itself (own load 0 or 2 before the strict write)
            back = owners[o["peers"][s]]["words"][o["back"][s]]
            tally["services_with_single_present"] += 1
            tally["quiet"] += status == 0
            tally["strict"] += status == 1
            tally["peer_receipt_agrees"] += (back & 3) == peer and (back >> 2 & 3) == own and back >> 4 == status
            if status == 0 and o["electric"][s] not in (0, -128):
                tally["primary_flux_change_nonzero_on_quiet_gateways"] += 1
            if formed and o["depth"][s] > birth:
                tally["after_formation_services_of_formed_halves"] += 1
                tally["after_formation_quiet"] += status == 0
    return tally


def alphabet():
    out = {}
    for name, op in (("repair_terms", lambda x, y: repair_terms(x, y, 0)), ("swap_term", lambda x, y: (swap_term(x, y, 0),))):
        r = {"columns": 49, "terms": 0, "constituent_total_changed": 0, "charge_total_changed": 0,
             "load_one_label_leaves_its_end": 0, "flux_change_differs_from_charge_transfer": 0}
        for x in range(7):
            for y in range(7):
                for t in op(x, y):
                    r["terms"] += 1
                    r["constituent_total_changed"] += (NC[t.left] + NC[t.right], NW[t.left] + NW[t.right]) != (NC[x] + NC[y], NW[x] + NW[y])
                    r["charge_total_changed"] += Q3[t.left] + Q3[t.right] != Q3[x] + Q3[y]
                    r["load_one_label_leaves_its_end"] += (LOAD[x] == 1 and t.left != x) or (LOAD[y] == 1 and t.right != y)
                    r["flux_change_differs_from_charge_transfer"] += (t.flux - t.prior_flux) != (Q3[t.left] - Q3[x])
        out[name] = r
    return out


# ---------------------------------------------------------------- port pulses, charts, terminal trials
ATOMIC = RER / "model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json"
CONTRACT = RER / "model/candidate_laws/reciprocal_seam/coupled/table-contract.json"


def terminal_algebra():
    from model.candidate_laws.reciprocal_seam.coupled import joint_structure as js
    generators, opposite = js.turns()
    F = js.FIELD
    weak_up, weak_down = 3, 4  # code indices of labels 4 and 5
    colour, weak = range(3), range(3, 5)

    def block_report(m):
        rows = m.to_list()
        off = any(rows[k][i] != F.zero for k in colour for i in weak) or any(rows[k][i] != F.zero for k in weak for i in colour)
        charge = rows[weak_up][weak_down] != F.zero or rows[weak_down][weak_up] != F.zero
        colours = any(rows[k][i] != F.zero for k in colour for i in colour if k != i)
        return off, charge, colours

    pulse_checks = {"pulses_checked": 0, "pulses_mixing_colour_and_weak": 0, "pulses_mixing_weak_upper_and_lower": 0,
                    "pulses_mixing_the_three_colours": 0}
    for g in generators:
        for e in (5, -5, 12, -12, 1, -1):
            off, charge, colours = block_report(js.pulse(g, e))
            pulse_checks["pulses_checked"] += 1
            pulse_checks["pulses_mixing_colour_and_weak"] += off
            pulse_checks["pulses_mixing_weak_upper_and_lower"] += charge
            pulse_checks["pulses_mixing_the_three_colours"] += colours
    entries = json.loads(ATOMIC.read_text())["port_maps_and_native_word_witnesses"]
    trials = json.loads(CONTRACT.read_text())["trials"]
    signs = {(p, s): js.pulse(generators[p], 5 if s == 1 else -5) for p in range(12) for s in (1, -1)}

    def trial_matrix(t):
        return js.chain([signs[(p, s)] for p, s in trials[t]])

    charts = {}
    for c in range(120):
        chart, inverse, _ = js.chart_pair(c, entries, generators, opposite)
        charts[c] = (chart, inverse)
    chart_checks = {"signed_charts": 120,
                    "charts_mixing_colour_and_weak": sum(block_report(c)[0] or block_report(i)[0] for c, i in charts.values()),
                    "trials": len(trials), "trials_mixing_colour_and_weak": sum(block_report(trial_matrix(t))[0] for t in range(len(trials)))}

    def numeric(m):
        z = complex(np.exp(2j * np.pi / 60))
        return np.array([[sum(float(c) * z ** k for k, c in enumerate(reversed(x.to_list()))) for x in row] for row in m.to_list()], dtype=complex)

    def composite(chart_index, trial_index, corrected):
        chart, inverse = charts[chart_index]
        u = trial_matrix(trial_index) * chart
        return inverse * u if corrected else u
    return pulse_checks, chart_checks, composite, block_report, numeric


def terminal_census(owners, composite, block_report, numeric):
    """Acquired terminal rows whose source is a settled single. The single goes out over the sibling gateway
    by a booked exchange, the receiver applies its chart and trial, and a booked exchange returns it. The
    return of the single and of the receiver's stock is an identity of two successive swap_term calls."""
    out = {"acquired_rows": 0, "acquired_on_settled_single": 0, "arms_evaluated": 0, "moved_after_return": 0,
           "constituent_changing": 0, "receiver_stock_changed_after_return": 0}
    for o in owners:
        if o["terminal"] != 1:
            continue
        out["acquired_rows"] += 1
        if o["load"] != 1:
            continue
        out["acquired_on_settled_single"] += 1
        j = o["peers"][o["sibling_slot"]]
        for corrected in (False, True):
            u = composite(o["chart"], o["trial"], corrected)
            out["constituent_changing"] += block_report(u)[0]
            un = numeric(u)
            for x in codes(o):
                for y in codes(owners[j]):
                    t = swap_term(x, y, 0)
                    assert (t.left, t.right) == (y, x)
                    for k in range(1, 6):
                        if abs(un[k - 1, x - 1]) < 1e-14:
                            continue
                        back = swap_term(t.left, k, t.flux)
                        out["moved_after_return"] += back.left != k
                        out["receiver_stock_changed_after_return"] += back.right != y
                        assert back.flux == Q3[k] - Q3[x]  # the gateway keeps the charge change of the turned code
            out["arms_evaluated"] += 1
    return out


# ---------------------------------------------------------------- clock exposure and face step
def clock_and_face():
    from model.executable_model.carrier import CELL_SEAMS
    from model.experiments.joined_seam.replay import one_cell_spatial_channel
    labels = range(7)
    dim = 49
    S, D, NCt, NWt = sp.zeros(dim), sp.zeros(dim), sp.zeros(dim), sp.zeros(dim)
    for a in labels:
        for b in labels:
            S[7 * b + a, 7 * a + b] = 1
            D[7 * a + b, 7 * a + b] = (LOAD[a] - LOAD[b]) ** 2
            NCt[7 * a + b, 7 * a + b] = NC[a] + NC[b]
            NWt[7 * a + b, 7 * a + b] = NW[a] + NW[b]
    H = (sp.eye(dim) - S) / 2 + KAPPA * D
    seam_generator = {"kappa": KAPPA, "pair_space_dimension": dim,
                      "commutes_with_total_colour_count": (H * NCt - NCt * H).is_zero_matrix,
                      "commutes_with_total_weak_count": (H * NWt - NWt * H).is_zero_matrix,
                      "carried_code_of_moving_stock_unchanged": all(S[7 * b + a, 7 * a + b] == 1 for a in labels for b in labels)}
    spatial = one_cell_spatial_channel()
    ports = sorted({p for e in CELL_SEAMS for p in e})
    field = ElectricField([(0, 1), (1, 2), (0, 2)], {(0, 1): 3, (1, 2): 0, (0, 2): -3}, faces=[(0, 1, 2)])
    seams = [(0, 1), (1, 2), (2, 0)]
    before = {e: field.read(*e) for e in seams}
    div_before = {k: str(v) for k, v in field.divergence().items()}
    field.step()
    after = {e: field.read(*e) for e in seams}
    div_after = {k: str(v) for k, v in field.divergence().items()}
    field.step(inverse=True)
    restored = {e: field.read(*e) for e in seams}
    return {
        "clock_exposure_seam_generator": seam_generator,
        "registered_one_cell_spatial_channel": {k: spatial[k] for k in ("all_open_free_generator_on_carried_code", "slow_spatial_rank", "slow_laplacian_eigenvalue")},
        "cell_ports": len(ports), "clock_ports_all_in_one_cell": ports == list(range(12)),
        "face_step_one_triangle": {"flux_before": [str(before[e]) for e in seams], "flux_after_one_step": [str(after[e]) for e in seams],
                                   "divergence_unchanged": div_before == div_after, "inverse_restores": before == restored,
                                   "matter_arguments_of_the_update": 0},
    }


def compact(obj):
    """Indented JSON with every list of numbers or short strings on one line."""
    text = json.dumps(obj, indent=1, default=str)
    return re.sub(r"\[\s+([-\w.,\s\"/]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


def main():
    result = {"release": RELEASE, "seed": SEED, "inputs": {
        "release_manifest_sha256": {f"L{k}": v for k, v in MANIFEST_SHA256.items()},
        "archived_rows_npz_sha256": {f"L{k}": file_sha(npz_path(k)) for k in (1, 2)},
        "atomic_rechart_json_sha256": file_sha(ATOMIC), "table_contract_json_sha256": file_sha(CONTRACT),
        "collider_settlement_json_sha256": file_sha(HERE / "collider-settlement.json")}}
    pulse_checks, chart_checks, composite, block_report, numeric = terminal_algebra()
    result["port_pulses"] = pulse_checks
    result["charts_and_trials"] = chart_checks
    for level in (1, 2):
        owners, rows_sha = decode(level)
        census = {"archived_primary_rows_sha256": rows_sha, "mismatches_with_collider_replay": compare_with_collider(level, owners)}
        census.update(sphere_census(level, owners))
        census["terminal_comparisons"] = terminal_census(owners, composite, block_report, numeric)
        census["release_receipts"] = release_receipts(owners)
        result[f"L{level}"] = census
    result["alphabet"] = alphabet()
    result["clock_and_face"] = clock_and_face()
    text = compact(result)
    (HERE / "release-census.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
