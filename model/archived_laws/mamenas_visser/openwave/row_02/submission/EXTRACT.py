"""Verify the portable inputs against the archived sphere and the source acquisitions."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (  # noqa: E402
    loaded_source,
    mass,
    rest,
    source,
)
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402
from model.candidate_laws.mamenas_visser.openwave.row_02.common_receiver.__main__ import (  # noqa: E402
    path_for,
)


def pairs(vector):
    return [[float(x.real), float(x.imag)] for x in vector]


def extract():
    excerpt, optics, _, _ = loaded_source()
    data = {
        "schema": "mv.shared.receiver.inputs.v1",
        "theta": float(law.THETA),
        "shots": 2**22,
        "coordinates": [a.tolist() for a in law.port_vectors()],
        "source_sha256": optics["cell_excerpt_sha256"],
        "ports": {},
    }
    for port in mass.PORTS:
        _, raw, frame, _, _ = source(excerpt, port, optics["contrast"])
        data["ports"][port] = {
            "sector": int(rest.sphere.first_word(excerpt)[port]),
            "path": path_for(port),
            "raw": pairs(raw),
            "level_vectors_cold_axial_upper": [pairs(frame[:, j]) for j in (2, 0, 1)],
        }
    return (json.dumps(data, indent=1, allow_nan=False) + "\n").encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="explicit first recording")
    write = parser.parse_args().write
    study = HERE.parent / "common_receiver"
    files = {
        "INPUTS.json": extract(),
        "COUNTS.json.gz": (study / "counts.json.gz").read_bytes(),
    }
    files["BALANCE_COUNTS.json.gz"] = (study / "capacity-counts.json.gz").read_bytes()
    for name, content in files.items():
        if write:
            (HERE / name).write_bytes(content)
        elif (HERE / name).read_bytes() != content:
            raise SystemExit("Archive extract differs: " + name)
    print("Verified raw sphere extract and original event-count files.")
