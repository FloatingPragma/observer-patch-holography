"""Read native book-clock returns and test a separately instrumented v3 history.

Run from the RER root with model.candidate_laws.reciprocal_seam.clocks.audit as a Python module. The directory
argument contains the complete local Level 10 native preparation. The
instrumented controls read the archived Level 1 acquisition at Git revision 161baf823dbdb809627b254cf5c2020964460dc2. The Level 10 input must match the December 1 receiver receipt.
"""
import argparse
from io import BytesIO
from hashlib import file_digest, sha256
import json
from math import acos, ceil, floor, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from model.executable_model.carrier import CELL_SEAMS
from ..engine import native_inputs, simulate
from ...reciprocal_seam_history.source import archived_run_bytes


HERE = Path(__file__).resolve().parent
GAP = (5 - sqrt(5)) / 2
UNIT = pi / 6
SWING = 1 / (4 * sqrt(3))
COHORT = 131_072
BRANCH = (1.2, 1.55)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def pulse_probabilities(exposure, frequency):
    phase = frequency * UNIT * exposure
    return 1 / 6 + SWING * np.stack([np.cos(phase), np.sin(phase)], axis=-1)


def likelihood_fit(exposures, observations, clicks):
    def nll(frequency):
        p = pulse_probabilities(exposures, frequency)
        return -float((clicks * np.log(p) + (observations[:, None] - clicks) * np.log1p(-p)).sum())

    # Local spectroscopy on the conjugate-mode branch. Exposure windings can
    # produce other maxima. Select the best basin across the declared band.
    grid = np.linspace(*BRANCH, 701)
    i = int(np.argmin([nll(x) for x in grid]))
    fit = minimize_scalar(nll, method="bounded",
                          bounds=(grid[max(i-1,0)], grid[min(i+1,len(grid)-1)]),
                          options={"xatol": 1e-12})
    return float(fit.x)


def matching_frequency(allowed, exposure, axis, measured, halfwidth):
    """Intersect a conditional Hoeffding strip with the current frequency set."""
    scale = exposure * UNIT
    offset = axis * pi/2
    lower = max(-1., (measured-halfwidth-1/6)/SWING)
    upper = min(1., (measured+halfwidth-1/6)/SWING)
    if lower > upper:
        return []
    if scale == 0:
        return allowed if lower <= np.cos(offset) <= upper else []
    left, right = acos(upper), acos(lower)
    kept = []
    for lo,hi in allowed:
        for a,b in ((left,right),(-right,-left)):
            first = ceil((scale*lo-offset-b)/(2*pi))
            last = floor((scale*hi-offset-a)/(2*pi))
            for winding in range(first,last+1):
                phase = winding*2*pi+offset
                kept.append((max(lo,(phase+a)/scale), min(hi,(phase+b)/scale)))
    merged = []
    for lo,hi in sorted(kept):
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0],max(merged[-1][1],hi))
        else:
            merged.append((lo,hi))
    return merged


def material_returns(directory):
    receipt = json.loads(archived_run_bytes("level10-observer0.json"))
    expected = receipt["native_input_provenance"]["rows_sha256"]
    if digest(directory / "rows.u8") != expected:
        raise ValueError("Material input differs from registered Level 10 preparation")
    rows = np.memmap(directory / "rows.u8", dtype="u1", mode="r", shape=(receipt["reporting_owners"],48))
    observations = np.zeros((2,65536), dtype=np.int64)
    clicks = np.zeros((2,65536,2), dtype=np.int64)
    for start in range(0,len(rows),250_000):
        block = rows[start:start+250_000]
        granted = block[block[:,22] == 1]
        for arm in range(2):
            col = 40+2*arm
            exposure = granted[:,col].astype(np.int64) + 256*granted[:,col+1].astype(np.int64)
            observations[arm] += np.bincount(exposure, minlength=65536)
            for axis in range(2):
                flags = (granted[:,33] >> (2*arm+axis)) & 1
                clicks[arm,:,axis] += np.bincount(exposure[flags==1], minlength=65536)
    active_bins = int(np.count_nonzero(observations))
    groups = []
    for arm in range(2):
        exposure = np.flatnonzero(observations[arm])
        n = observations[arm,exposure]
        c = clicks[arm,exposure]
        if n.sum() != receipt["clock_readout"]["sphere_native_terminal_acquisitions"]:
            raise ValueError("Incomplete material-clock acquisition count")
        predicted = pulse_probabilities(exposure, GAP)
        # Simultaneous 99% two-sided Hoeffding check over both axes, every
        # populated exposure and both arms. The predictions are fixed before
        # fitting and the count allowance is conditional on native settings.
        bound = np.sqrt(np.log(4*active_bins/0.01) / (2*n))
        normalized = np.abs(c/n[:,None]-predicted) / bound[:,None]
        allowed = [BRANCH]
        for e,k,observed,halfwidth in zip(exposure,n,c,bound):
            for axis in range(2):
                allowed = matching_frequency(allowed, int(e), axis, observed[axis]/k, halfwidth)
        groups.append({
            "arm": ["outbound","corrected_roundtrip"][arm], "owners": int(n.sum()),
            "fitted_gap_native_units": likelihood_fit(exposure,n,c),
            "frequency_intervals_simultaneous_99pct_native_branch": allowed,
            "max_fraction_of_simultaneous_99pct_hoeffding_allowance": float(normalized.max()),
            "bins_outside_allowance": int((normalized>1).sum()),
            "bins": [[int(e),int(k),int(h[0]),int(h[1])] for e,k,h in zip(exposure,n,c)],
        })
    return {"material_rows_sha256":expected, "preparation_seed":receipt["base_seed"],
            "omega_branch":BRANCH, "predicted_gap":GAP,
            "columns":["exposure_in_pi_over_six","matched_preparations_per_axis","cosine_clicks","sine_clicks"],
            "arms":groups, "productive_version_readouts_with_material_timestamp":0}


def recorded_intervals(words, ports, home):
    """Count intervals on the trace of actual new-value suppliers plus local predecessors."""
    stops = [1,2,3,4,6,8]
    n = len(ports)
    edges = {}
    after_anchor = {(home,0)}
    for r in range(1,max(stops)+1):
        for i in range(n):
            origins = np.flatnonzero((words[i] != 65535) & ((words[i] >> 4) == r))
            if not len(origins):
                continue
            parents = {(i,r-1)}
            peers = dict(ports[i])
            for origin in origins:
                observed = int(words[i,origin])
                peer = peers[observed & 3]
                supplied = int(words[peer,origin])
                if supplied == 65535 or supplied >> 4 > r-1 or (observed >> 2)&3 != (supplied >> 2)&3:
                    raise ValueError("An archived supplier lacks the claimed prior value")
                parents.add((peer,r-1))
            event = (i,r)
            edges[event] = parents
            if parents & after_anchor:
                after_anchor.add(event)
    counts = []
    for stop in stops:
        tip = (home,stop)
        seen = {tip}
        queue = [tip]
        while queue:
            for parent in edges.get(queue.pop(),set()) - seen:
                seen.add(parent)
                queue.append(parent)
        counts.append(len(seen & after_anchor))
    return {"graph":"Strictly data-carrying new-reading suppliers and the prior home version in the archived journals. Unused neighbor inputs and detector events are omitted.",
            "tips":"The selected owner's version 0 and the listed productive version",
            "reference_tip":2, "intervals":[{"tip_version":r,"inclusive_event_count":k,
                                              "fourth_root_ratio_to_reference":(k/counts[1])**0.25}
                                             for r,k in zip(stops,counts)]}


def controlled_hand():
    """One booked observer, three readout arrangements, one immutable journal."""
    manifest = json.loads(archived_run_bytes("manifest.json"))
    registration = next(row for row in manifest["runs"] if row["level"] == 1)
    archive = archived_run_bytes(registration["archive"])
    archive_hash = registration["archive_sha256"]
    if sha256(archive).hexdigest() != archive_hash:
        raise ValueError("Archived Level 1 clock controls differ from their source registration")
    with np.load(BytesIO(archive)) as data:
        raw = data["primary_rows"]
        ports, loads = native_inputs(data["neighbors"], data["reverse"], raw)
        home = int(np.flatnonzero(raw[:,22]==1)[0])
        row = raw[home]
        initial_exposure = int(row[42])+256*int(row[43])
        matrix = data["first_receipts"]
        intervals = recorded_intervals(matrix, ports, home)
        words = matrix[home]
        counts = np.bincount(words[words != 65535] >> 4)
    replay = [simulate(ports,loads,observer=home,schedule=s) for s in ("ascending","descending")]
    journals = [r["observer_journal"] for r in replay]
    if journals[0] != journals[1]:
        raise ValueError("Different schedules gave a different local history")
    positive_counts = [sum(len(d["readings"]) for d in v["deliveries"]) for v in journals[0]["versions"]]
    if positive_counts != counts[1:].tolist():
        raise ValueError("Archived and literally scheduled acquisitions differ")
    # All-open material exchange on the registered icosahedral cell, with a
    # held reference and the two published quadrature preparations.
    lap = np.eye(12)*5
    for a,b in CELL_SEAMS:
        lap[a,b]=lap[b,a]=-1
    values, vectors = np.linalg.eigh(lap/2)
    bright_basis = vectors[:,np.isclose(values,GAP)]
    bright = 2 * (bright_basis @ bright_basis[0])
    uniform = np.full(12,1/sqrt(12))
    preparation = np.stack([(uniform+bright)/sqrt(2), (uniform+1j*bright)/sqrt(2)], axis=-1)
    def unitary(duration):
        return (vectors*np.exp(-1j*values*duration)) @ vectors.T
    initial = unitary(initial_exposure*UNIT) @ preparation
    single_pulse = unitary(UNIT)
    rng = np.random.default_rng(2026120114)
    stops = [0,1,2,3,len(counts)-1,len(counts)]
    settings = {}
    for protocol in ("parked","one_pulse_per_commit","one_pulse_per_new_remote_origin"):
        hand = initial.copy()
        pulses = 0
        witnessed = []
        for version in range(len(counts)+1):
            if version:
                fresh = int(counts[version]) if version<len(counts) else 0
                steps = {"parked":0, "one_pulse_per_commit":1, "one_pulse_per_new_remote_origin":fresh}[protocol]
                for _ in range(steps):
                    hand = single_pulse @ hand
                pulses += steps
            if version in stops:
                probabilities = np.abs(hand[0])**2
                expected = pulse_probabilities(initial_exposure+pulses,GAP)
                if np.max(np.abs(probabilities-expected))>1e-11:
                    raise ValueError("Port-zero projection differs from the registered clock spectrum")
                observed = rng.binomial(COHORT, probabilities)
                witnessed.append({"version":version,"pulses_after_terminal_booking":pulses,
                                  "port_zero_probabilities":probabilities.tolist(),
                                  "port_zero_clicks":observed.tolist()})
        settings[protocol] = witnessed
    bound = sqrt(log(2*2*len(stops)*len(settings)/0.01)/(2*COHORT))
    maximum = max(abs(click/COHORT-p) for observations in settings.values() for s in observations
                  for click,p in zip(s["port_zero_clicks"],s["port_zero_probabilities"]))
    # Distinguish the three independently specified active/parked assignments
    # at the first commit using counts, both quadratures, and the same error budget.
    first = {name: np.asarray(records[1]["port_zero_clicks"])/COHORT for name,records in settings.items()}
    separations = [float(np.max(np.abs(left-right))) for i,left in enumerate(first.values())
                   for right in list(first.values())[i+1:]]
    return {"archive_sha256":archive_hash, "native_owner":home,"selection":"Lowest address with a granted material terminal assay",
            "terminal_roundtrip_exposure_pi_over_six":initial_exposure,
            "asynchronous_schedules":["ascending","descending"],"productive_new_remote_origins":positive_counts,
            "seal_version":journals[0]["seal_version"], "equal_complete_journals":True,
            "retrospective_diamond_observables":intervals,
            "shots_per_quadrature_per_stop":COHORT,"sampling_seed":2026120114,"stops":stops,
            "registered_instrument":"Native port-zero quadratures; new readout arrangements use the same measured origin history and an independently prepared two-mode hand.",
            "co_readout_controls":settings, "simultaneous_99pct_click_probability_halfwidth":bound,
            "max_observed_minus_predicted_abs":maximum,
            "minimum_pairwise_Linf_empirical_click_probability_difference_at_first_commit":min(separations),
            "three_controls_separated_by_disjoint_simultaneous_intervals":min(separations)>2*bound,
            "one_pulse_in_native_time":UNIT,"one_pulse_in_hand_revolutions":GAP*UNIT/(2*pi)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("native_level10", type=Path)
    cli.add_argument("--output", type=Path, default=HERE/"results.json")
    args = cli.parse_args()
    result = {"release":"20261201-versioned-v3", "native_terminal_spectroscopy":material_returns(args.native_level10),
              "separately_instrumented_readout_comparison":controlled_hand()}
    args.output.write_text(json.dumps(result, indent=2)+"\n")
