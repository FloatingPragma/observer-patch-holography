"""Convert the complete cell-word census to the registered 96 rotational shapes."""

import argparse
import json
from pathlib import Path

import numpy as np
from model.executable_model import rotations
from .geometry import digest

LEVELS = (0, 1, 2, 6, 12, 13)


def run(folder):
    masks = np.arange(4096)[:, None]
    words = (masks >> np.arange(12)) & 1
    canonical = (words @ (1 << np.array(rotations())).T).min(axis=1)
    reps, sizes = np.unique(canonical, return_counts=True)
    if len(reps) != 96:
        raise ArithmeticError("The catalogue must have 96 rotation classes")
    shapes = [
        {
            "representative": int(r),
            "word_in_port_order": format(int(r), "012b")[::-1],
            "orbit_size": int(size),
            "cells_by_level": {},
        }
        for r, size in zip(reps, sizes, strict=True)
    ]
    results = []
    for level in LEVELS:
        a = json.loads((folder / f"L{level}.audit.json").read_text())
        hist = np.array(a.pop("labelled_word_counts"), dtype=np.int64)
        n = a["cells"]
        second = json.loads((folder / f"L{level}.audit2.json").read_text())
        if second.pop("labelled_word_counts") != hist.tolist():
            raise ArithmeticError("The two sweeps address different populations")
        if len(hist) != 4096 or int(hist.sum()) != n or n != 20 * 4**level:
            raise ArithmeticError("Incomplete sphere census")
        for s in shapes:
            s["cells_by_level"][str(level)] = int(
                hist[canonical == s["representative"]].sum()
            )
        singles = int(hist[1 << np.arange(12)].sum())
        p = 12 / 4096
        edges = a["external_seams"]
        joined = a["edges_with_two_singleton_cells"]
        # Degree-three owner graph. Unordered edge pairs sharing one endpoint total 3*n.
        pair_variance = edges * p**2 * (1 - p**2) + 6 * n * p**3 * (1 - p)
        if (
            sum(
                a["external_AB_minus_histogram_same"]
                + a["external_AB_minus_histogram_opposite"]
            )
            != edges
        ):
            raise ArithmeticError("External contact histogram")
        a.update(
            singleton_cells=singles,
            iid_expected_singletons=n * p,
            singleton_z=(singles - n * p) / (n * p * (1 - p)) ** 0.5,
            iid_expected_neighbor_singletons=edges * p * p,
            neighbor_singleton_z=(joined - edges * p * p) / pair_variance**0.5,
            occupied_labelled_words=int(np.count_nonzero(hist)),
            occupied_rotation_shapes=sum(
                s["cells_by_level"][str(level)] > 0 for s in shapes
            ),
            internal_meters_fraction=[x / (12 * n) for x in a["internal_meters"]],
            gateway_after_4_fraction=[x / (3 * n) for x in a["gateway_after_4"]],
            second_sweep=second,
            sector_word_repetition_probability=1,
            one_shot_bank_internal_contacts=30 * n,
            one_shot_bank_external_contacts=4 * edges,
            audit_sha256=digest(folder / f"L{level}.audit.json"),
            file_bytes={
                k: (folder / f"L{level}.{k}").stat().st_size
                for k in ("internal", "external", "gates", "internal2", "external2")
            },
        )
        results.append(a)
    return dict(
        schema="oph.mamenas_visser.screen_formation.results.v1",
        levels=results,
        sector_null_probability=p,
        source="homogeneous product, common internal x axis, no planted location",
        controls={
            "pinching": "same sector words, no polarization clicks",
            "sharp_source_off": "uniform first-sector word, no polarization clicks",
        },
        small_density_reference=json.loads(
            (folder / "density_follow_reference.json").read_text()
        ),
        deeper_runs=json.loads((folder / "deep.json").read_text()),
        independent_random_preparations=json.loads((folder / "haar.json").read_text()),
        spread_checks=[
            {
                k: v
                for k, v in json.loads(
                    (folder / f"L{level}.spot.json").read_text()
                ).items()
                if k != "cell_ids"
            }
            for level in (6, 12, 13)
        ],
        second_sweep_spread_checks=[
            {
                k: v
                for k, v in json.loads(
                    (folder / f"L{level}.spot2.json").read_text()
                ).items()
                if k != "cell_ids"
            }
            for level in (6, 12, 13)
        ],
        rotation_shapes=shapes,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    a = ap.parse_args()
    (a.folder / "results.json").write_text(json.dumps(run(a.folder), indent=2) + "\n")
