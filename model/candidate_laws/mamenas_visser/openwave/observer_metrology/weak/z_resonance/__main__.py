"""Find local clock aliases and measure a blind left–right neutral-current asymmetry."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.sphere_replication import (
    __main__ as archive,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from . import instrument as m
from . import sector

HERE = Path(__file__).resolve().parent
SOURCES = archive.HERE / "bookings.json"
WEAK = HERE.parent / "results.json"
SEEDS = (1031387, 1031411)


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [clean(k) for k in x]
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return round(float(x), 12)
    return x


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def survey(cells, random, target, result, raw):
    lines, banks = [], []
    choices = {}
    for cell in sorted(cells, key=lambda r: (r["level"], r["cell"])):
        tape = sphere.steps(cell)
        for port, source_sector in enumerate(sphere.first_word(cell)):
            R, _ = m.rest.material(tape, port, source_sector, np.sqrt(2))
            if np.linalg.norm(R.imag) > 2e-12 or abs(np.linalg.det(R) - 1) > 2e-12:
                raise ValueError("Clock tomography requires a real rotation")
            counts = [m.spin_counts(R, rng) for rng in random]
            key = [cell["level"], cell["cell"], port]
            estimates = np.stack([m.line(c) for c in counts])
            banks.append([key, counts])
            lines.append([key, estimates])
            level = cell["level"]
            distance = abs(estimates[0, 0] - np.mean(target))
            if level not in choices or distance < choices[level][0]:
                choices[level] = (distance, cell, port, R, estimates)
    for level, (_, cell, port, R, estimates) in choices.items():
        data = np.stack([row for key, row in lines if key[0] == level])
        inside = (data[:, :, 1] <= target[1]) & (target[0] <= data[:, :, 2])
        result["survey"][str(level)] = {
            "screened": len(data), "overlap_with_Z_by_lab": inside.sum(axis=0),
            "two_lab_box_overlap_with_Z": int(inside.all(axis=1).sum()),
            "closest": [cell["cell"], port], "sector": sphere.first_word(cell)[port],
            "observed_clock": estimates, "time_series": [],
        }
        row = result["survey"][str(level)]
        far, gate = m.terminal_gate(port, sphere.first_word(cell))
        row["receiver"] = far
        row["archived_receiver_sector"] = sphere.first_word(cell)[far]
        raw["held"][str(level)] = []
        for rng in random:
            tomography = m.spin_counts(R, rng, full=True)
            b = m.bisector(tomography)
            native = {s: m.live_records(R, gate, b, s, rng) for s in m.SETTINGS}
            row["time_series"].append({s: m.live_read(h, np.mean(target)) for s, h in native.items()})
            raw["held"][str(level)].append({"orientation_counts": tomography, "real_host": b, "receivers": native})
    raw["survey_address_level_cell_port_and_station_axis_counts"] = banks


def run(stock, weak):
    random = [np.random.default_rng(seed) for seed in SEEDS]
    prior = np.array([lab["endpoint_everywhere"]["pole"]["Z"] for lab in weak["labs"]])
    target = [min(prior[:, 0]), max(prior[:, 1])]
    frequency = np.mean(target)
    result = {
        "schema": "mv-resolved-neutral-resonance-v1",
        "target_Z": target, "clock_words": m.T, "new_counting_coverage": 0.99,
        "seeds": SEEDS, "native_starts_per_bank": m.SHOTS,
        "field_starts_per_bank": m.CHART_SHOTS, "simultaneous_limit": m.LIMIT,
        "bookings_sha256": sha(SOURCES), "weak_calibration_sha256": sha(WEAK),
        "protocol_sha256": sha(HERE / "PROTOCOL.frozen.txt"), "survey": {}, "chart": [],
        "weak_asymmetry_forecast_by_prior_station": [m.current_prediction(lab) for lab in weak["labs"]],
    }
    raw = {"schema": result["schema"], "held": {}, "chart": []}
    survey(stock["cells"], random, target, result, raw)
    poles, strengths = m.spectrum(*weak["material_rates"])
    frequencies = {"zero": 0.0, "Z": frequency, "lower": frequency - 2 * np.pi / m.T,
                   "upper": frequency + 2 * np.pi / m.T}
    result["frequency_settings"] = frequencies
    for rng in random:
        counts = {arm: {f: m.chart_records(poles, strengths, arm, omega, rng)
                        for f, omega in frequencies.items()} for arm in m.ARMS}
        reads = {arm: {f: m.chart_read(row) for f, row in settings.items()} for arm, settings in counts.items()}
        raw["chart"].append(counts)
        result["chart"].append(reads)
    return clean(result), clean(raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    operator = parser.add_mutually_exclusive_group(required=True)
    operator.add_argument("--write", action="store_true")
    operator.add_argument("--check", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    stock = json.loads(SOURCES.read_bytes())
    if args.archive and archive.capture(args.archive) != stock:
        raise SystemExit("Raw sphere archive differs from the enrolled cells")
    result, raw = run(stock, json.loads(WEAK.read_bytes()))
    alternative, sector_counts = sector.run(stock, result, raw["held"])
    alternative["protocol_sha256"] = sha(HERE / "SECTOR_PROTOCOL.md")
    for prefix, readings, histograms in (("", result, raw), ("sector_", clean(alternative), clean(sector_counts))):
        counts = json.dumps(histograms, ensure_ascii=False, separators=(",", ":")).encode()
        readings["counts_sha256"] = hashlib.sha256(counts).hexdigest()
        record, path = HERE / (prefix + "results.json"), HERE / (prefix + "counts.json.gz")
        if args.write:
            record.write_text(json.dumps(readings, indent=2, ensure_ascii=False) + "\n")
            path.write_bytes(gzip.compress(counts, mtime=0))
        elif json.loads(record.read_bytes()) != readings or gzip.decompress(path.read_bytes()) != counts:
            raise SystemExit(f"Neutral resonance observations differ in {record.name}")
    print("Both stations reproduced the 1,920 clock spectra, live receivers, neutral currents and sector controls.")


if __name__ == "__main__":
    main()
