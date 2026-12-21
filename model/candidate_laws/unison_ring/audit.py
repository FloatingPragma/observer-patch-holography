"""Audit every edge using the shared packets and independent incidence."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
from ..unison import observer
from ..unison_loom.circuit_work.audit import geometry
from ..unison_loom.circuit_work.opening import require
from ..unison_loom.circuit_work.release import PIN, load
from .release import PANEL, EXTRA
from .read import shifts


def meter(sample, measured):
    log, tape, _, _ = observer.delivered(*sample, who=40, corner_bundle=True)
    # Derive directed sides without the ring matrix used in the code.
    C, _, _ = geometry(log)
    p = 36 * np.pi
    cases = []
    for t, k in enumerate(measured):
        if not k.any():
            continue
        # A local update must be a circulation. Reconstruct the vertex
        # integers up to one additive constant from the edge field.
        edges = np.argwhere(C == 1)[:, 1]
        other = np.argwhere(C == -1)[:, 1]
        heights = np.full(C.shape[1], np.nan)
        heights[0] = 0
        for _ in range(len(heights)):
            for a, b, delta in zip(edges, other, k, strict=True):
                if np.isfinite(heights[a]):
                    heights[b] = heights[a] - delta
                elif np.isfinite(heights[b]):
                    heights[a] = heights[b] + delta
        require(np.array_equal(C @ heights, k), "not a gradient of corner integers")
        # A calibrated reading of the change in central cost, conditional
        # on identifying the integer. No access to hidden electric values.
        exposed = float(p * (k @ tape["close"][t]) / 6 + p * p * (k @ k) / 12)
        sd = float(p * np.sqrt(3 * (k @ k)) / 6)
        cases.append((t, int(k @ k), round(exposed, 3), round(sd, 3)))
    return cases


def audit(root, reference):
    ring = json.loads((root / "ring" / "manifest.json").read_bytes())
    original = json.loads((root / "spindle" / "manifest.json").read_bytes())
    for name, book in (("Ring", ring), ("Spindle", original)):
        require(
            book["kernel"] == PIN
            and book["law"] == "Unison " + name
            and [tuple(row["booking"]) for row in book["releases"]] == PANEL,
            "bookings",
        )
        for booking, row in zip(PANEL, book["releases"], strict=True):
            seed, _, _, run = booking
            base = root / name.lower() if name == "Ring" or booking in EXTRA else reference
            folder = base / (str(seed) + ("-circuit" if run else "-hold"))
            require(
                {f.name: sha256(f.read_bytes()).hexdigest() for f in folder.iterdir()}
                == row["files"],
                "archive",
            )
            sample = load(folder)
            score, k = shifts(sample, booking)
            for key, expected in score.items():
                if isinstance(expected, float):
                    np.testing.assert_allclose(row[key], expected, atol=1.0e-8, rtol=0)
                else:
                    require(row[key] == expected, key)
            require(name == "Ring" or not k.any(), "Spindle change")
            if k.any():
                print(seed, meter(sample, k), flush=True)


if __name__ == "__main__":
    print("Unison Ring and Unison Spindle. The final law remains open.")
    audit(*map(Path, sys.argv[1:]))
