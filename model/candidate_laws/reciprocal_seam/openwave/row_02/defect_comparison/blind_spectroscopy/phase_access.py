"""Look for a relative weak/colour phase in original Level 202 reference-stock clicks."""
import argparse
import json
from itertools import permutations
from math import acos, atan2, ceil, floor, hypot, log, pi, sqrt, tau
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from model.experiments.joined_seam.current_epoch import oriented_cell_frames, probe_blades
from .....coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from .....experiments.neutral_current.native_preparation import TABLE_HASH, build_table
from ...common_port import strict_components
from model.experiments.joined_seam.replay import DOUBLE, VACANT
from ..catalogue import sha256, fetch_checked
from ..level202 import CERTIFICATE_SHA, original_certificate, MATERIAL

HERE = Path(__file__).resolve().parent
RESULT = HERE / "phase-access.json"
BLADE = 2  # Diagonal difference between the last colour and first weak basis vector.


def match_rate(allowed, ticks, centre, cosine, sine, observed, error):
    """Intersect all windings of a sinusoidal probability with a simultaneous count interval."""
    magnitude = hypot(cosine, sine)
    lower = max(-1, (observed-error-centre)/magnitude)
    upper = min(1, (observed+error-centre)/magnitude)
    if lower > upper:
        return []
    left, right = acos(upper), acos(lower)
    angle = atan2(sine, cosine)
    result = []
    for lo, hi in allowed:
        for a, b in ((left, right), (-right, -left)):
            for k in range(ceil((ticks*lo-angle-b)/tau), floor((ticks*hi-angle-a)/tau)+1):
                base = k*tau+angle
                result.append((max(lo, (base+a)/ticks), min(hi, (base+b)/ticks)))
    merged = []
    for lo, hi in sorted(result):
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return merged


def port_pulses(frames, angle=pi/6):
    pauli = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
    pulses = {}
    for p, (v, w) in enumerate(zip(*frames, strict=True)):
        x,y,z = v
        cross = np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
        colour_projector = (np.eye(3)-np.outer(v,v)-1j*cross)/2
        weak_projector = (np.eye(2)+np.einsum("i,ijk->jk",w,pauli))/2
        for sign in (1,-1):
            pulses[p,sign] = (np.eye(3)+np.expm1(1j*sign*angle)*colour_projector,
                              np.eye(2)+np.expm1(-1j*sign*angle)*weak_projector)
    return pulses


def chart_operators(frames, entries):
    opposite = np.argmin(np.linalg.norm(frames[0][:, None, :] + frames[0][None, :, :],axis=2),axis=1)
    turns = port_pulses(frames,tau/5)
    charts = []
    for entry in entries:
        word = min(entry["vertex_generator_words"],key=lambda w: (len(w),w))
        col, weak = np.eye(3), np.eye(2)
        for p in word:
            plus, minus = turns[p,1], turns[opposite[p],-1]
            col, weak = minus[0] @ plus[0] @ col, minus[1] @ plus[1] @ weak
        charts.extend(((col,weak),(col.conj().T,weak.conj().T)))
    return charts


def response_components(chart, trial, arm, charts, menu, pulses):
    """Split the actual returned stock operator into its two traces and blade traces."""
    original_col, original_weak = charts[chart]
    col, weak = original_col, original_weak
    for port, sign in menu[trial]:
        cp, wp = pulses[port,sign]
        col, weak = cp @ col, wp @ weak
    if arm == 1:
        col, weak = original_col.conj().T @ col, original_weak.conj().T @ weak
    return col.trace(),weak.trace(),col[2,2],weak[0,0]


def detect(parts, weak_phase):
    c, w, cdiag, wdiag = parts
    z = np.exp(-1j*weak_phase)
    return float(0.5+((c+z*w).conjugate()*(-1j)*(cdiag-z*wdiag)).real/25)


def selection(cache, cert):
    arrays = {}
    for name, width in (("rows.u8", 48), ("core-mask.u8", 1)):
        path = fetch_checked(cache/name, MATERIAL+name, cert["inputs_sha256"][name])
        if path.stat().st_size != width*cert["buffered_owners"]:
            raise ValueError(f"Unexpected size for {name}")
        arrays[name] = np.memmap(path, "u1", "r").reshape(-1,width)
    rows, mask = arrays["rows.u8"], arrays["core-mask.u8"][:,0]
    subset = rows[(mask == 1) & (rows[:,22] == 1) & (rows[:,30] == BLADE)]
    held, formed = subset[subset[:,2] == 1], subset[subset[:,2] == 2]
    if not np.isin(held[:,31:33], [0,1]).all() or not (formed[:,31:33] == 255).all():
        raise ValueError("Formed and held-code detector words differ from the native register")
    return held, formed


def run(cache, table):
    cert = original_certificate()
    if CERTIFICATE_SHA != "7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac" or sha256(table) != TABLE_HASH:
        raise ValueError("Unexpected material or detector release")
    charts_path = HERE.parents[3]/"coupled/gauge/atomic-rechart.json"
    blade, _ = list(probe_blades())[BLADE]
    if blade != "22-33":
        raise ValueError("Changed native detector ordering")
    frames = [np.array(m.evalf(),float).T for m in oriented_cell_frames()]
    frames = [f/np.linalg.norm(f,axis=1)[:,None] for f in frames]
    menu = [[]] + [[(p,s)] for p in range(12) for s in (1,-1)]
    menu += [[(p,1),(q,1)] for p,q in permutations(range(12),2)]
    pulses = port_pulses(frames)
    charts = chart_operators(frames,json.loads(charts_path.read_text())["port_maps_and_native_word_witnesses"])
    probabilities = np.memmap(table, "<f8", "r", offset=NUMERIC_OFFSET,
                              shape=(PROBABILITIES,)).reshape(120,157,24,2)
    held, formed = selection(cache, cert)
    cohorts = []
    for arm,selected,role in ((1,held[:,29]<25,"fit_idle_or_single_port"),
                              (1,held[:,29]>=25,"withheld_two_port"),
                              (0,np.full(len(held),True),"withheld_outward_chart")):
        lo = 40+2*arm
        ticks = held[:,lo].astype(int)+256*held[:,lo+1].astype(int)
        for t in sorted(set(ticks[selected])):
            cohorts.append((role, arm, int(t), selected & (ticks == t)))
    kept = [(-pi,pi)]
    groups = []
    stages = {}
    for role, arm, time, selected in cohorts:
        cohort = held[selected]
        settings, counts = np.unique(cohort[:,[24,29]], axis=0, return_counts=True)
        weighted = np.zeros(3)
        for (chart, trial), n in zip(settings, counts, strict=True):
            parts = response_components(chart, trial, arm, charts, menu, pulses)
            p0, ppi, phalf = (detect(parts, x) for x in (0, pi, pi/2))
            if abs(p0-probabilities[chart,trial,BLADE,arm]) > 1e-12:
                raise ValueError("Registered Born probability disagrees with reconstructed arm")
            centre = (p0+ppi)/2
            weighted += n*np.array([centre,(p0-ppi)/2,phalf-centre])
        coefficients = weighted/len(cohort)
        clicks = int(sum(map(int,cohort[:,31+arm])))
        width = sqrt(log(2*len(cohorts)/.01)/(2*len(cohort)))
        kept = match_rate(kept, int(time), *coefficients, clicks/len(cohort), width+1e-12)
        stages[role] = len(kept)
        groups.append({"role":role,"clock_exposure_pulses": int(time), "cohort":len(cohort), "original_plus": clicks,
                       "mean_probability_constant_cosine_sine": coefficients.round(12).tolist(),
                       "simultaneous_99_probability_halfwidth": round(width,10)})
    if not any(lo <= 0 <= hi for lo,hi in kept) or any(lo <= pi <= hi for lo,hi in kept):
        raise ValueError("The declared zero-rate and half-turn alternatives were not distinguished")
    for orders in ((DOUBLE,VACANT),(VACANT,DOUBLE)):
        strict_components(*orders)  # Fails if any nonzero output uses a colour component.
    return {
        "scope": "One archive, one registered blade, all certified Level 202 reporting owners. On compensated returns fit idle and 24 signed one-port settings, then test 132 ordered two-port settings. Independently compare the reconstructed spectrum to the original outward-chart registers on fresh matched cohorts.",
        "phase_model": "A constant relative weak-minus-colour phase per booked pulse on the active held-code leg; the held reference defines phase. Broad-band free particle proper-time evolution and transport are separate premises.",
        "analytic_test": "For total booked exposure t and excess phase rate w, each stock/reference outcome has probability C+A*cos(t*w)+B*sin(t*w). Average the known coefficients on the actual acquired chart and pulse settings. Intersect every periodic solution of the eight count inequalities on [-pi, pi], using a two-sided Hoeffding union bound conditional on registered settings and simulated independent draws. Integer exposure times repeat the result every 2*pi.",
        "native_blade": blade, "held_code_bookings": len(held), "formed_bookings_in_same_menu_with_absent_held_code_meter": len(formed),
        "idle_probability": "1/2 + sin(relative phase)/5",
        "formed_weak_stock_prediction": "A whole weak block phase multiplies the two original weak-spin amplitude branches equally. Every original one-path joint Pauli probability is invariant for every rate.",
        "cohorts":groups, "search_unit": "radians per booked exposure pulse",
        "admissible_band_counts_by_stage": stages,
        "fundamental_period": "2*pi", "admissible_bands_within_minus_pi_plus_pi": [[floor(lo*1e9)/1e9,ceil(hi*1e9)/1e9] for lo,hi in kept],
        "admissible_fraction_of_one_alias_period": round(sum(hi-lo for lo,hi in kept)/tau,8),
        "input_sha256": {"rows.u8":cert["inputs_sha256"]["rows.u8"], "core-mask.u8":cert["inputs_sha256"]["core-mask.u8"],
                         "tables.bin":TABLE_HASH, "atomic-rechart.json":sha256(charts_path)}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="Level 202 material cache directory")
    parser.add_argument("--tables", type=Path, help="Registered tables.bin; regenerated in a temporary directory if omitted")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as temporary:
        result = run(args.cache, args.tables or build_table(Path(temporary)))
    output = json.dumps(result, indent=2)+"\n"
    if args.verify:
        if RESULT.read_text() != output:
            raise SystemExit("The saved phase audit differs")
        print("Verified Level 202 held-sector relative phase access and formed-pair invariance.")
    else:
        RESULT.write_text(output)
