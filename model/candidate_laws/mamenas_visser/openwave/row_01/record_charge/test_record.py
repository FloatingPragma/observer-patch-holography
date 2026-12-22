import json

import numpy as np

from .measure import HERE, branches


def test_sector_branches_agree_with_full_six_level_projector():
    rng = np.random.default_rng(1083)
    wave = rng.normal(size=(3, 3, 3)) + 1j * rng.normal(size=(3, 3, 3))
    wave /= np.linalg.norm(wave)
    bits = (0, 1, 0)
    from model.candidate_laws.mamenas_visser import candidate as law

    full = np.zeros((6, 6, 6), complex)
    full[:3, 3:, :3] = wave
    outputs = list(branches(wave, bits, (0, 1), (0, 1, 5), 0))
    for (code, sa, sb), _, _, out in outputs:
        sign = 2 * (code & 1) - 1
        post = (full + sign * full.swapaxes(0, 1)) / 2
        ops = law.seam_kraus(
            (0, 1),
            np.sqrt(2) if (code >> 2) + ((code >> 1) & 1) > 2 * (code & 1) else 0,
        )
        unpacked = np.einsum("ij,kl,jlm->ikm", ops[sa], ops[sb], post)[
            3 * sa : 3 * (sa + 1), 3 * sb : 3 * (sb + 1), :3
        ]
        np.testing.assert_allclose(
            unpacked / np.linalg.norm(unpacked), out, rtol=0.0, atol=1e-12
        )


def test_real_history_and_phase_reference_are_distinguished():
    for lab in json.loads((HERE / "results.json").read_text())["labs"]:
        assert lab["results"]["0/0"]["TV"]["record"] == 0
        assert lab["results"]["0/0"]["TV"]["with_circular"] > 0.31
        assert lab["results"]["1/0"]["TV"]["record"] > 0.01
        assert set(lab["results"]["0/1"]["positive_impulses"]) == {"0,2", "2,0"}
