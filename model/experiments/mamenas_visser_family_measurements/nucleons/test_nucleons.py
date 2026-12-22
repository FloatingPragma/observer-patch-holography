from fractions import Fraction
from itertools import combinations, product
import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law
from . import measure as m
from . import sphere


def test_archive_selector_bytes_and_cells():
    archive = json.loads(sphere.EXCERPT.read_text())
    assert sum(len(bytes.fromhex(s)) for s in archive["cell_bytes_hex"].values()) == 25
    assert archive["level"] == 13 and archive["cell"] == 0
    word = sphere.first_word(archive)
    faces, other = sphere.selected_sites(word)
    assert faces == {"1": (0, 1, 5), "2": (0, 10, 11)}
    for k, triple in other.items():
        assert sum(word[p] for p in triple) == int(k)
        assert all(pair not in law.LABELLING for pair in combinations(triple, 2))
    steps = sphere.steps(archive)
    assert len(steps) == 84
    assert [labels for _, _, labels, _ in steps[:30]] == list(law.LABELLING)
    assert [labels for _, _, labels, _ in steps[42:72]] == list(reversed(law.LABELLING))
    for p in range(3):
        assert len([row for row in steps if row[1] == 12+p]) == 8
    assert all(cut[0][0] == cut[1][0] == hit for cut, hit in zip(sphere.archived_clicks(archive), (1, 0), strict=True))


def test_native_rotations_and_independent_stock_activation():
    for labels in law.LABELLING:
        for active in (False, True):
            for b, k in enumerate(law.seam_kraus(labels, np.sqrt(2.) if active else 0.)):
                np.testing.assert_allclose(m.turns(labels, active)[b], k[3*b:3*b+3, 3*b:3*b+3])
    marginal = np.eye(3) / 3
    for equal, expected in ((True, Fraction(8, 27)), (False, Fraction(4, 9))):
        p = [Fraction(2, 3), Fraction(2, 3), Fraction(2, 3) if equal else Fraction(1, 2)]
        total = Fraction()
        for signs in product((1, -1), repeat=3):
            if m.active(signs):
                chance = Fraction(1)
                for bit, high in zip(signs, p, strict=True):
                    chance *= high if bit == 1 else 1-high
                total += chance
        assert total == expected
    # A SWAP on the two legs of the same colour determinant is a different apparatus.
    swap = np.eye(27).reshape(3, 3, 3, 27).swapaxes(0, 1).reshape(27, 27)
    assert np.vdot(m.DET, swap @ m.DET).real == pytest.approx(-1)
    assert np.trace(marginal @ marginal) == pytest.approx(1/3)


def test_tomography_reconstructs_mixed_and_pure_states():
    rng = np.random.default_rng(583022)
    psi = rng.normal(size=27) + 1j*rng.normal(size=27)
    psi /= np.linalg.norm(psi)
    raw = m.colour.density(psi)
    for rho in (raw, m.initial("determinant"), m.initial("permutation mixture"),
                m.lose_first_port(m.initial("determinant"))):
        expected = np.vdot(m.DET, rho @ m.DET).real
        laws = []
        for setting in m.SETTINGS:
            basis = m.tensor([m.BASES[k] for k in setting])
            laws.append(np.diag(basis.conj().T @ rho @ basis).real)
        assert np.sum(np.asarray(laws) * m.tomography()) == pytest.approx(expected, abs=2e-14)
    for i in range(3):
        np.testing.assert_allclose(m.marginal(m.initial("determinant"), i), m.EYE/3, atol=1e-15)
    assert np.vdot(m.DET, m.lose_first_port(m.initial("determinant")) @ m.DET) == pytest.approx(1/9)
    assert abs(m.DET[5])**2 == pytest.approx(1/6)  # product of three distinct axial tags


def test_blind_readers_recover_only_supplied_antisymmetry():
    data = json.loads(m.RECEIPT.read_text())
    m.validate(data)
    grouped = {}
    for lot, report in data["reports"].items():
        key = data["source_key"][lot]
        count = key["target_occupation"]
        assert report["relative_material_readings"] == [count-1, count-2]
        for hist, target in zip(report["reference_histograms"], (1, 2), strict=True):
            assert sum(hist.values()) == m.SHOTS and all(w.count("1") == target for w in hist)
        for cut in report["terminal_cuts"]:
            assert m.reader_a(cut["A"]["tag_counts"]) == cut["A"]["reading"]
            assert m.reader_b(cut["B"]["tag_counts"]) == cut["B"]["reading"]
        if key["booking_tape"] == "rebooked" and key["source"] != "separated determinant":
            grouped.setdefault(count, []).append(report["effort_by_sweep"])
    for copies in grouped.values():
        assert len(copies) == 4 and all(row == copies[0] for row in copies)
    with pytest.raises(ValueError, match="incomplete"):
        m.reader_b([[0]*27 for _ in range(64)])
