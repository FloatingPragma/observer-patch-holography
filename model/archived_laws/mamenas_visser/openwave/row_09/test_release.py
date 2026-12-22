from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .__main__ import ACTIVE, COLD, EDGE, HOT, frame, release


def test_two_fresh_bookings_against_full_native_pair_instruments():
    a = np.pad(frame(EDGE, 0)[:, HOT], (0, 3))
    b = np.pad(frame(EDGE, 1)[:, COLD], (3, 0))
    launch = np.kron(a, b)
    density = np.outer(launch, launch.conj())
    total = np.zeros_like(density)
    for s, t in product((0, ACTIVE), repeat=2):
        after = law.channel(law.pair_kraus(law.seam_kraus(EDGE, s)), density)
        total += law.channel(law.pair_kraus(law.seam_kraus(EDGE[::-1], t)), after) / 4
    modes = np.kron(np.pad(frame(EDGE, 0), ((0, 3), (0, 0))),
                    np.pad(frame(EDGE, 1), ((3, 0), (0, 0))))
    observed = np.diag(modes.conj().T @ total @ modes).real.reshape(3, 3)
    np.testing.assert_allclose(observed, release(HOT, True, False)[2][:3, :3], atol=2e-14)


def test_public_word_can_correlate_coincidences_without_transferring_the_source():
    hot, cold = [release(p, True, False)[8] for p in (HOT, COLD)]
    np.testing.assert_allclose(hot.sum(0), cold.sum(0), atol=2e-14)
    assert abs(hot[:HOT, HOT].sum() - hot[:HOT].sum() * hot[:, HOT].sum()) > 0.001
    data = json.loads(Path(__file__).with_name("results.json").read_text())
    for lab in data["labs"]:
        probes = lab["releases"]["alternating"]["signed_at_8_given_lower_parent_by_receiver_level"]
        assert probes["plus"]["interval_99"][0] > 0.9
        assert probes["minus"]["interval_99"][1] < -0.9
