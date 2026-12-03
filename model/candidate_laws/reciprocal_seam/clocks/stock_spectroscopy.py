"""Reproduce the pre-electric hand-frequency comparison on the two original registered preparations."""
import argparse
import json
from pathlib import Path

import numpy as np

from ...reciprocal_seam_history.source import RUN_HASHES, archived_run_bytes
from .audit import GAP, digest, likelihood_fit, matching_frequency, pulse_probabilities


def measurements(folder, receipt, sliced):
    if sliced:
        pins = receipt["inputs_sha256"]
        n = receipt["buffered_owners"]
    else:
        pins = {"rows.u8": receipt["native_input_provenance"]["rows_sha256"]}
        n = receipt["reporting_owners"]
    path = folder / "rows.u8"
    if digest(path) != pins["rows.u8"] or path.stat().st_size != 48*n:
        raise ValueError("Material rows differ from the run receipt")
    rows = np.memmap(path, dtype="u1", mode="r", shape=(n, 48))
    mask = None
    if sliced:
        mask_path = folder / "core-mask.u8"
        if digest(mask_path) != pins["core-mask.u8"] or mask_path.stat().st_size != n:
            raise ValueError("Unverified slice boundary")
        mask = np.memmap(mask_path, dtype="u1", mode="r", shape=(n,))
    groups = {}
    for start in range(0, n, 250_000):
        block = rows[start:start+250_000]
        accepted = block[:,22] == 1
        if mask is not None:
            accepted &= mask[start:start+len(block)] == 1
        booked = block[accepted]
        for stock, name in [(1, "held_reference"), (2, "formed_weak_pair")]:
            r = booked[booked[:,2] == stock]
            for arm, label in enumerate(("outbound", "corrected_return")):
                bins = groups.setdefault((name,label), {})
                lo = 40 + 2*arm
                ticks = r[:,lo].astype(int) + 256*r[:,lo+1].astype(int)
                observed, which = np.unique(ticks,return_inverse=True)
                sizes = np.bincount(which,minlength=len(observed))
                cosine = np.bincount(which[((r[:,33] >> (2*arm)) & 1) == 1],minlength=len(observed))
                sine = np.bincount(which[((r[:,33] >> (2*arm+1)) & 1) == 1],minlength=len(observed))
                for exposure, total, c, s in zip(observed,sizes,cosine,sine,strict=True):
                    bins.setdefault(int(exposure),np.zeros(3, dtype=np.int64))[:] += [total,c,s]
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("full_level10",type=Path)
    parser.add_argument("level202_radius3000",type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("stock-spectroscopy.json"))
    args = parser.parse_args()
    result = {}
    provenance = {}
    census = json.loads((Path(__file__).resolve().parents[1] / "observer_tests/release/results.json").read_text())
    for name, folder, receipt in (
            ("level10",args.full_level10,"level10-observer0.json"),
            ("level202_r3000",args.level202_radius3000,"level202-r3000/level202-central.json")):
        registered = json.loads(archived_run_bytes(receipt))
        groups = measurements(folder, registered, name != "level10")
        expected = next(b for b in census["boards"] if b["level"] == registered["level"])
        for arm in ("outbound", "corrected_return"):
            total = sum(sum(v[0] for v in bins.values()) for (_,label),bins in groups.items() if label == arm)
            if total != expected["reporting_terminal_appointments"]:
                raise ValueError("Clock cohorts do not cover the verified terminal-booking census")
        provenance[name] = {"seed":registered["base_seed"],"reporting_owners":registered["reporting_owners"],
                            "material_rows_sha256":expected["material_inputs_sha256"]["rows.u8"],
                            "selected_receipt_sha256":RUN_HASHES[receipt]}
        result[name] = groups
    # Two quadratures per exposure bin, on every carrier, stock, and arm.
    comparisons = 2*sum(len(bins) for groups in result.values() for bins in groups.values())
    family_log = np.log(2*comparisons / 0.01)
    cells = []
    for board, groups in result.items():
        for (stock,arm), bins in groups.items():
            exposures = np.array(sorted(bins))
            counts = np.array([bins[t] for t in exposures])
            n, hits = counts[:,0], counts[:,1:]
            observed = hits / n[:,None]
            bounds = np.sqrt(family_log / (2*n))
            # The exposure register counts pi/6 pulses. One full alias period
            # in angular frequency therefore spans 12 native inverse units.
            allowed = [(0.,12.)]
            for t, p, width in zip(exposures,observed,bounds,strict=True):
                for axis in range(2):
                    allowed = matching_frequency(allowed,int(t),axis,p[axis],width)
            theoretical = pulse_probabilities(exposures,GAP)
            cells.append({"carrier":board,"stock":stock,"arm":arm,"acquired_sources":int(n.sum()),
                          "fitted_on_registered_clock_branch":likelihood_fit(exposures,n,hits),
                          "surviving_intervals_over_alias_period":allowed,
                          "tested_clock_gap":GAP,
                          "quadratures_outside_simultaneous_bound":int((np.abs(observed-theoretical)>bounds[:,None]).sum()),
                          "bins_exposure_preparations_cosine_sine":np.column_stack((exposures,counts)).tolist()})
    out = {"release":"20261201-versioned-v3","unit":"radians per native booked exposure unit",
           "tested_quadratures":comparisons,"conditional_simultaneous_coverage":0.99,"runs":provenance,
           "meaning":"Fixed registered hand measured with two distinct material stocks. The instrument measures the hand's phase at a native exposure. It has no matrix element measuring a propagating particle's excess energy above vacuum.",
           "groups":cells}
    args.output.write_text(json.dumps(out,indent=2)+"\n")
    for g in cells:
        print(g["carrier"],g["stock"],g["arm"],g["acquired_sources"],round(g["fitted_on_registered_clock_branch"],6),g["surviving_intervals_over_alias_period"],g["quadratures_outside_simultaneous_bound"])


if __name__ == "__main__":
    main()
