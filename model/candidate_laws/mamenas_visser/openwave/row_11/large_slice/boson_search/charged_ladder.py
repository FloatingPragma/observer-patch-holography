"""Check the electric charge step and delivered coherence on the archived postings."""

import gzip
import json
from collections import Counter

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.dynamic_slice import rotation

from ....row_22.archive_colour_families import measure as archive
from .mass_scale import settings_by_geometry


def measure():
    run = json.loads(archive.RUN.read_text())
    with gzip.open(archive.RECEIPT, "rt") as source:
        document = json.load(source)
    owners = document["excerpts"]
    archive.verify_excerpt(owners, run["archive"], document["source"])
    settings = Counter()
    for group in settings_by_geometry(owners).values():
        settings.update(group)

    charge = law.SECTORS[1]
    # Every one-port generator decomposes in these complex matrix units.
    units = np.eye(36).reshape(36, 6, 6)
    steps = (charge.diagonal()[:, None] - charge.diagonal()[None, :]).ravel()
    np.testing.assert_array_equal(charge @ units - units @ charge, steps[:, None, None] * units)
    for (pair, count) in settings:
        channel = law.kraus(rotation(*pair, count))
        delivered = np.array([law.channel(channel, unit) for unit in units])
        # For each charged unit, this checks both real and imaginary Hermitian
        # contrasts by linearity and inclusion of its conjugate transpose.
        np.testing.assert_array_equal(delivered[steps != 0], 0)
        neutral = delivered[steps == 0]
        np.testing.assert_array_equal(charge @ neutral - neutral @ charge, 0)
        np.testing.assert_allclose(np.linalg.norm(neutral, axis=(1, 2)), 1, rtol=0, atol=2e-14)
    return {
        "archived_booking_posts": int(sum(settings.values())),
        "distinct_ordered_pair_and_capped_bank_settings": len(settings),
        "raising_matrix_units_erased_per_setting": int((steps == 1).sum()),
        "lowering_matrix_units_erased_per_setting": int((steps == -1).sum()),
        "neutral_matrix_units_surviving_per_setting": int((steps == 0).sum()),
    }


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2))
