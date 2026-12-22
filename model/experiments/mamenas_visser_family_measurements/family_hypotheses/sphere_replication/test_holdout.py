import json
from collections import Counter

import numpy as np

from . import __main__ as study


def test_held_sampling_and_disjoint_decisions():
    stock = json.loads((study.HERE / "bookings.json").read_bytes())
    data = json.loads((study.HERE / "results.json").read_bytes())
    assert len(stock["cells"]) == 160
    assert len({(c["level"], c["cell"]) for c in stock["cells"]}) == 160
    cnt = Counter((c["level"], c["root"]) for c in stock["cells"])
    assert len(cnt) == 40 and set(cnt.values()) == {4}
    for c, result in zip(stock["cells"], data["records"], strict=True):
        assert c["cell"] in study.addresses(c["level"], c["root"])
        assert c["cell"] and c["cell"] // 4 ** c["level"] == c["root"]
        assert len(study.sphere.steps(c)) == 84
        tape, bits = study.sphere.steps(c), study.sphere.first_word(c)
        assert [r["port"] for r in result["ports"]] == list(range(12))
        for port in result["ports"]:
            counts = np.array(port["correct_by_lab_cut_basis"])
            assert counts.shape == (2, 4, 2)
            assert (counts >= 0).all() and (counts <= study.SHOTS).all()
            assert study.decision(counts) == (
                port["distinctive"],
                port["coherence_witness"],
                port["resolved_return"],
            )
            service, _ = study.material(
                tape, port["port"], bits[port["port"]], np.sqrt(2.0)
            )
            process_fidelity = (
                abs(np.trace(np.linalg.matrix_power(service, 12)) / 3) ** 2
            )
            assert all(
                bound <= process_fidelity + 1e-12
                for bound in port["identity_process_fidelity_lower_by_lab"]
            )
            if not port["fired"]:
                assert (
                    np.all(counts == study.SHOTS) and port["distinctive"] == "excluded"
                )
    for level, table in data["counts"].items():
        hits = table["all"]
        assert (
            hits["tested"]
            == hits["confirmed"] + hits["excluded"] + hits["inconclusive"]
            == 960
        )
        assert table["active"]["confirmed"] == hits["confirmed"] > 0


def test_decision_refuses_near_threshold_even_on_matching_readers():
    p = np.full((2, 4, 2), 0.9)
    p[:, 2] = 0.99
    assert study.decision(np.rint(p * study.SHOTS))[0] == "inconclusive"
    p[:, 2] = 1
    assert study.decision(np.rint(p * study.SHOTS))[0] == "confirmed"
    p[:, 1] = 1
    assert study.decision(np.rint(p * study.SHOTS))[0] == "excluded"
