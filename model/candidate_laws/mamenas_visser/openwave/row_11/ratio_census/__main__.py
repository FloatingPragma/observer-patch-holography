"""Replay the charged-lepton ratio screen within each fixed shared-scale dictionary."""

from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from math import ceil, comb, floor
from pathlib import Path

from model.experiments.mamenas_visser_family_measurements.charged_leptons.mass import (
    __main__ as registered,
)


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[1]
FAMILY = registered.CENSUS.parents[1]
NATIVE = registered.HERE / "results.json"
OPTICAL = OPENWAVE / "row_03/weighed_return/results.json"
GUIDE = FAMILY / "electron_prediction/cyclic_service/results.json"
PDG = "https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf"
MASSES = (
    ("0.51099895069", "0.00000000016"),
    ("105.6583755", "0.0000023"),
    ("1776.93", "0.09"),
)
PINS = {
    NATIVE: "85c2b7eb40397f848116e13ac45f2b728e7f20243fa278396887b4e5803b37ed",
    OPTICAL: "fca0a8f18a25da093047f5111741f541d7b3014a43a03665e747e8339c99f33a",
    GUIDE: "440378f9c1b876845605450a370220c61eb48afe30c1e47c6a3c6c52131f460b",
}
TARGETS = tuple((Fraction(m) - Fraction(u), Fraction(m) + Fraction(u)) for m, u in MASSES)


def read(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Changed ratio-census input: {path}")
    return json.loads(raw, parse_float=Fraction)


def ratio(numerator, denominator):
    return numerator[0] / denominator[1], numerator[1] / denominator[0]


def enclosure(interval):
    scale = 10**9
    lo, hi = interval
    return [floor(lo * scale) / scale, ceil(hi * scale) / scale]


def enclosing_scale(gaps):
    admissible = tuple(ratio(target, gap) for target, gap in zip(TARGETS, gaps, strict=True))
    return max(lo for lo, _ in admissible), min(hi for _, hi in admissible)


def widen(interval, digits):
    last_place = Fraction(1, 10**digits)
    return interval[0] - last_place, interval[1] + last_place


def positive_order(intervals):
    assert intervals[0][0] > 0
    assert all(first[1] < second[0] for first, second in zip(intervals, intervals[1:]))


def native_screen():
    record = read(NATIVE, PINS[NATIVE])
    census = read(registered.CENSUS, record["archive_census_sha256"])
    assert sha256((registered.HERE / "PROTOCOL.md").read_bytes()).hexdigest() == record["method_sha256"]
    mode = "whole_cycle_principal"
    spectrum = record["five_appointment_words"]["registered"][mode]
    replay = registered.spectra(census, True)[mode]
    lines = [x["radians_per_five_appointments"] for x in spectrum["lines"]]
    assert lines == sorted(set(lines))
    assert [float(x) for x in lines] == [x["radians_per_five_appointments"] for x in replay["lines"]]
    assert sum(x["word_multiplicity"] for x in spectrum["lines"]) == replay["addressed_trials"] == 1488
    certificate = registered.certified_span(census["incident_seam_indices"])[mode]
    assert all(Fraction(str(v)) == record["outward_all_word_bounds"]["registered"][mode][k]
               for k, v in certificate.items())
    span = Fraction(str(certificate["span_upper"]))
    assert span < min(ratio(target, TARGETS[0])[0] for target in TARGETS[1:])
    trials = comb(len(lines), 3)
    assert trials == spectrum["distinct_triples"] == 3317040
    return {"distinct_positive_lines": len(lines), "strictly_increasing_triples": trials,
            "certified_span_upper": float(span), "compatible_triples": 0}


def optical_screen():
    record = read(OPTICAL, PINS[OPTICAL])
    directory = OPENWAVE / "observer_metrology/mass"
    reference = read(directory / "results.json", record["optical_record_sha256"])
    assert reference["cell_excerpt_sha256"] == record["cell_sha256"]
    assert sha256(decompress((directory / "scans.json.gz").read_bytes())).hexdigest() == (
        reference["scans_sha256_uncompressed"]
    ) == record["optical_counts_sha256_uncompressed"]
    ports = ("4", "2", "10", "1")
    intervals = []
    for port in ports:
        observed = [station[port]["mass"] for station in record["summary"]]
        intervals.append(widen((min(lo for lo, _ in observed), max(hi for _, hi in observed)), 12))
    positive_order(intervals)
    trials = []
    for candidate in combinations(zip(ports, intervals), 3):
        labels, gaps = zip(*candidate, strict=True)
        lo, hi = enclosing_scale(gaps)
        trials.append({"ports": labels, "common_scale_exists": lo <= hi,
                       "muon_over_electron": enclosure(ratio(gaps[1], gaps[0])),
                       "tau_over_electron": enclosure(ratio(gaps[2], gaps[0]))})
    assert len(trials) == 4 and not any(row["common_scale_exists"] for row in trials)
    return {"ports": dict(zip(ports, map(enclosure, intervals), strict=True)),
            "all_increasing_triples": trials, "compatible_triples": 0,
            "span_upper": enclosure(ratio(intervals[-1], intervals[0]))[1]}


def guide_screen():
    record = read(GUIDE, PINS[GUIDE])
    assert sha256((GUIDE.parent / "PROTOCOL.md").read_bytes()).hexdigest() == record["protocol_sha256"]
    charts = {}
    for chart in ("L12", "L13", "independent_charts"):
        checks = []
        for station, lab in enumerate(record["runs"][chart]["meshes"]["64"]["labs"], start=1):
            roles = lab["daughter"]["role_by_outdegree"]
            for readout, winding in enumerate((1, 2)):
                moving = [lab["spectra"][tag]["moving"][readout] for tag in roles]
                assert all(row["ruler"]["winding"] == winding for row in moving)
                gaps = [widen(row["interval"], 11) for row in moving]
                positive_order(gaps)
                checks.append((station, winding, gaps))
        shared_gaps = [(max(lo for lo, _ in readings), min(hi for _, hi in readings))
                       for readings in zip(*(gaps for _, _, gaps in checks), strict=True)]
        assert all(lo <= hi for lo, hi in shared_gaps)
        lo, hi = enclosing_scale(shared_gaps)
        compatible = []
        for station, winding, gaps in checks:
            lower, upper = enclosing_scale(gaps)
            if lower <= upper:
                compatible.append([station, winding])
        charts[chart] = {
            "compatible_station_windings": compatible,
            "common_scale_all_station_windings": enclosure((lo, hi)) if lo <= hi else None,
        }
        assert (lo <= hi) == (chart == "independent_charts")
    return charts


def main():
    muon, tau = (enclosure(ratio(mass, TARGETS[0])) for mass in TARGETS[1:])
    print(json.dumps({
        "PDG_2026": PDG,
        "physical_ratio_boxes_one_reported_standard_uncertainty": [muon, tau],
        "registered_native_five_appointment_lines": native_screen(),
        "four_optical_sphere_returns": optical_screen(),
        "monitored_guide_control_mesh_64": guide_screen(),
        "input_sha256": {str(path.relative_to(HERE.parents[5])): digest for path, digest in PINS.items()},
    }, indent=2))


if __name__ == "__main__":
    main()
