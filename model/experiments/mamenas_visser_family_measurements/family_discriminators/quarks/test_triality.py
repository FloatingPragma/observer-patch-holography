import json

import numpy as np

from . import __main__ as study
from . import compiler


def record():
    return json.loads((study.HERE / "results.json").read_bytes())


def test_five_edge_word_and_independent_full_kraus_columns():
    from model.candidate_laws.mamenas_visser import candidate as law
    from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
        current,
    )

    pulse = json.loads((study.HERE / "pulses.json").read_bytes())
    edges, linear, quad = compiler.terms(pulse["port"], "quadrupole", 0)
    gens = current("full")
    assert list(map(list, edges)) == pulse["edges"] and len(edges) == 5
    for name, target in [("A", compiler.CLOCK), ("B", compiler.SHIFT)]:
        x = np.array(pulse["plates"][name]["contrasts"])
        assert len(x) == 80 and np.all((x >= 0) & (x <= np.sqrt(2)))
        op = np.eye(3, dtype=complex)
        for i, s in enumerate(x):
            a, b = edges[i % 5]
            u = law.seam_unitary(law.seam_terms(gens[a], gens[b]), s)
            op = law.kraus(u)[0][:3, :3] @ op
        assert compiler.projective_error(target, op) < 3e-8
        np.testing.assert_allclose(op, compiler.evaluate(x, linear, quad), atol=3e-12)
    vs = np.linspace(0.2, 0.8, 15)
    _, grad = compiler.objective(vs, compiler.SHIFT, linear, quad)
    for i in (0, 6, 14):
        eps = np.array(np.eye(len(vs))[i]) * 1e-6
        fp = compiler.objective(vs + eps, compiler.SHIFT, linear, quad)[0]
        fm = compiler.objective(vs - eps, compiler.SHIFT, linear, quad)[0]
        np.testing.assert_allclose(grad[i], (fp - fm) / 2e-6, atol=3e-8)


def test_complete_colour_readout_and_registered_no_go():
    rng = np.random.default_rng(81502)
    for _ in range(12):
        rot, _ = np.linalg.qr(rng.standard_normal((3, 3)))
        rot[:, 0] *= np.linalg.det(rot)
        for z in study.ROOTS:
            q = (1 - (z.conjugate() * np.trace(rot) / 3).real) / 2
            assert abs(np.linalg.norm(rot - z * np.eye(3)) ** 2 - 12 * q) < 2e-13
            if z != 1:
                assert q >= 5 / 12 - 1e-14
    np.testing.assert_allclose(
        study.relative(compiler.CLOCK, compiler.SHIFT),
        compiler.OMEGA**2 * np.eye(3),
        atol=1e-12,
    )


def test_centre_weights_and_asymmetric_word_order_controls():
    d = record()
    expected = {
        "quark": 1,
        "antiquark": 2,
        "diquark": 2,
        "meson": 0,
        "baryon": 0,
        "three independent": 0,
        "two-quark trace": 2,
        "axial colour": 1,
        "circular colour": 1,
    }
    for lab in d["labs"]:
        for setting in ("quadrupole_0", "clock_shift"):
            assert lab["full_colour"][setting]["certified_triality"] == [1]
            assert {
                k: v["triality_matches"] for k, v in lab["specimens"][setting].items()
            } == {k: [v] for k, v in expected.items()}
        for setting in (
            "registered_0",
            "registered_1",
            "quadrupole_1",
            "real_half_turns",
        ):
            assert lab["full_colour"][setting]["certified_triality"] == []
        assert lab["specimens"]["real_half_turns"]["circular colour"][
            "triality_matches"
        ] == [1]
        assert lab["specimens"]["real_half_turns"]["axial colour"][
            "triality_matches"
        ] == [0]
        c = lab["controls"]
        assert c["reverse order"]["certified_triality"] == [2]
        assert c["independent plate phase"]["certified_triality"] == [1]
        assert c["dephased order"]["triality_matches"] == []
        assert c["unbalanced idle"]["certified_triality"] == [1]
        assert c["unbalanced idle with matched blank correction"][
            "certified_triality"
        ] == [0]
        assert np.all(np.array(c["single_path_output_counts"]).sum(axis=2) == study.N)
        obj = lab["specimens"]["registered_0"]
        assert (
            obj["meson"]["triality_matches"] == obj["baryon"]["triality_matches"] == [0]
        )
        assert not lab["full_colour"]["registered_0"]["certified_triality"]


def test_held_domains_and_all_shots():
    for lab in record()["labs"]:
        assert len(lab["archive"]) == 48 and len(lab["held"]) == 36
        for sector, n in [(0, 14), (1, 22)]:
            group = [v for v in lab["held"] if v["sector"] == sector]
            assert len(group) == n
            for v in group:
                passed, refused = v["first_sector_enrollment_pass_refused"]
                assert passed + refused == study.N and passed == (
                    study.N if sector == 0 else 0
                )
                assert v["arms"]["quadrupole"]["triality_matches"] == (
                    [1] if sector == 0 else []
                )
                assert v["arms"]["registered"]["triality_matches"] != [1]
        for setting in ("registered", "quadrupole"):
            held = [v["arms"][setting] for v in lab["archive"] if v["cell"]]
            assert sum(v["certified_triality"] == [0] for v in held) == 24
            assert all(v["certified_triality"] in ([], [0]) for v in held)
            assert all(
                all(0 <= x <= study.N for x in v["dark_by_root"] + v["X_Y_positive"])
                for v in held
            )
