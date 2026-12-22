"""Measure the exact OPH incidence bands in the original two-reader 10M records."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.mamenas_visser.candidate import LABELLING
from model.executable_model.carrier import isomorphism
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive, open_source, read_bytes

from .protected_shape_readout import RESULT as CENSUS, SWEEPS


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "code/a5_closure"))
import family_band_attachment_certificate as certificate


RESULT = HERE / "family-band-readout.json"
PORTS = 12
POPCOUNT = np.array([i.bit_count() for i in range(4096)], dtype=np.uint8)
BIT_TABLE = ((np.arange(4096)[:, None] >> np.arange(PORTS)) & 1).astype(float)


def incidence_bands():
    chart, _, pin = certificate.load_carrier()
    edges = [(i, j) for i in range(PORTS) for j in chart.adjacency[i] if i < j]
    mapping = isomorphism(LABELLING, edges)
    if mapping is None:
        raise ValueError("Archive wiring does not realize the theorem's port graph")
    incidence = certificate.lift(certificate.adjacency_int(chart))
    bands = certificate.spectral_projectors(incidence)
    certificate.verify_spectral_resolution(incidence, bands)
    native = {}
    for band, projector in bands.items():
        table = np.array([[float(x.a) + sqrt(5) * float(x.b) for x in row] for row in projector])
        native[band] = table[np.ix_(mapping, mapping)]
    return native, mapping, pin


def singleton_readout(words, singleton_rows, bands):
    # Balance the twelve orientations. Any common (mark-independent) port
    # pattern then cancels, including the all-clear control, since P 1 = 0.
    counts = np.array([len(rows) for rows in singleton_rows])
    rates = np.stack([BIT_TABLE[words[rows]].mean(axis=0) for rows in singleton_rows])
    results = {}
    for name in ("3", "3p", "5"):
        p = bands[name]
        diagonals = p.diagonal()[:, None]
        contrast = (p / diagonals)[:, None, :]
        response = (rates * contrast).sum(axis=2).mean(axis=0)
        weights = np.abs(contrast[:, 0]).sum(axis=1) / PORTS
        # Two readers, three signed contrasts, two dates, simultaneous 99%.
        error = sqrt(0.5 * log(2 * 12 / 0.01) * np.sum(weights**2 / counts))
        results[name] = {"reader_A_B": np.round(response, 9).tolist(),
                         "simultaneous_error_99": round(error, 9)}
    return results


def measure(payload, sweep, census, bands, singleton_rows):
    digest = sha256(payload).hexdigest()
    if digest != census["click_sweep_sha256"][str(sweep)]:
        raise ValueError(f"Sweep {sweep} differs from the enrolled two-reader words")
    n = census["core_owners"]
    words = np.frombuffer(payload, dtype="<u2").reshape(n, 2)
    if words.max() >= len(BIT_TABLE):
        raise ValueError("Reader word exceeds twelve ports")
    cross = np.zeros((PORTS, PORTS), dtype=np.int64)
    for start in range(0, n, 65536):
        a, b = words[start:start + 65536].T
        # Every sum of binary products is exactly representable in float64.
        cross += (BIT_TABLE[a].T @ BIT_TABLE[b]).astype(np.int64)
    observed = int(POPCOUNT[words[:, 0] & words[:, 1]].sum())
    if np.trace(cross) != observed or observed != census["reader_totals"][str(sweep)]["both_clicks"]:
        raise ValueError("Cross-port measurement fails the enrolled same-port coincidence check")
    symmetric = (cross + cross.T) / (2 * n)
    # Across both sweeps all 78 symmetric entries of the +/- 1/2 cross moment
    # have range width 1/2. Centering changes no nonuniform-band quadratic form.
    entry_error = 0.5 * sqrt(log(2 * len(SWEEPS) * (PORTS * (PORTS + 1) // 2) / 0.01) / (2 * n))
    operator_error = PORTS * entry_error
    records = {}
    for name, projector in bands.items():
        basis = np.linalg.eigh(projector)[1][:, -round(np.trace(projector)):]
        eigenvalues = np.linalg.eigvalsh(basis.T @ symmetric @ basis)
        power = np.sum(projector * symmetric)
        records[name] = {"rank": len(eigenvalues), "power_per_owner": round(float(power), 9)}
        if name != "1":
            records[name].update(
                measured_directional_eigenvalues=np.round(eigenvalues, 9).tolist(),
                minimum_directional_power_lower_99=round(float(eigenvalues[0]) - operator_error, 9),
            )
    nonuniform = np.eye(PORTS) - bands["1"]
    basis = np.linalg.eigh(nonuniform)[1][:, 1:]
    minimum = np.linalg.eigvalsh(basis.T @ symmetric @ basis)[0]
    return {
        "click_sha256": digest, "same_port_both_clicks": observed, "bands": records,
        "singleton_mark_contrast": singleton_readout(words, singleton_rows, bands),
        "cross_reader_port_pairs": cross.tolist(),
        "simultaneous_nonuniform_operator_error_99": round(operator_error, 9),
        "all_eleven_directions_minimum_power_lower_99": round(float(minimum) - operator_error, 9),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive", help="Original NPZ or its S3 URI")
    source.add_argument("--files", type=Path, nargs=3, metavar=("WORDS", "CLICKS_1", "CLICKS_1000"))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    census = json.loads(CENSUS.read_bytes())
    bands, mapping, pin = incidence_bands()
    n = census["core_owners"]
    if args.files:
        sector_payload = args.files[0].read_bytes()
        readings = [p.read_bytes() for p in args.files[1:]]
    else:
        with open_source(args.archive) as stream:
            archive = RecordArchive(stream)
            if archive.owner_count != n:
                raise ValueError("Archive owner count differs from the enrollment")
            sector_payload = read_bytes(stream, archive.offsets["words"], 2 * n)
            readings = []
            for sweep in SWEEPS:
                offset = archive.offsets["click_words"] + (sweep - 1) * 4 * n
                readings.append(read_bytes(stream, offset, 4 * n))
    if sha256(sector_payload).hexdigest() != census["words_sha256"]:
        raise ValueError("Addressed sector words differ from the enrollment")
    sectors = np.frombuffer(sector_payload, dtype="<u2")
    singleton_rows = [np.flatnonzero(sectors == 1 << port) for port in range(PORTS)]
    if sum(map(len, singleton_rows)) != sum(r["owners"] for r in census["shapes"] if r["marks"] == 1):
        raise ValueError("Singleton enrollment differs from the shape census")
    result = {str(s): measure(payload, s, census, bands, singleton_rows)
              for s, payload in zip(SWEEPS, readings, strict=True)}
    report = {
        "source": census["source"], "etag": census["etag"], "core_owners": census["core_owners"],
        "words_sha256": census["words_sha256"], "singleton_owners_per_port": list(map(len, singleton_rows)),
        "certificate_carrier": pin, "native_port_to_certificate_port": mapping, "sweeps": result,
    }
    if args.write:
        RESULT.write_text(json.dumps(report, indent=2) + "\n")
    elif report != json.loads(RESULT.read_bytes()):
        raise ValueError("Incidence-band measurement differs from the deposited result")
    for s, data in result.items():
        print("Sweep", s, "->", {k: v["power_per_owner"] for k, v in data["bands"].items()},
              "minimum over all 11 directions (99% lower bound)", data["all_eleven_directions_minimum_power_lower_99"])


if __name__ == "__main__":
    main()

