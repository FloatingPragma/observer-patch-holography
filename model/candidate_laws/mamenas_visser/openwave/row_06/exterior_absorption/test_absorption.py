import numpy as np

from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_spin import (
    __main__ as charged,
)
from model.candidate_laws.mamenas_visser import candidate as law
from . import instrument as field
from . import retained


def test_five_site_rotation_matches_full_tensor_interferometer():
    radial, rotation, _, rings = field.geometry()
    near = rings[0]
    payload = radial.astype(complex)
    rng = np.random.default_rng(65026)
    for k in near:
        v = rng.normal(size=3) + 1j * rng.normal(size=3)
        payload[k] = v / np.linalg.norm(v)
    # Move five complete physical tensor factors and rotate their internal axes.
    slots = payload[near]
    ket = np.einsum("a,b,c,d,e->abcde", *slots)
    turned = ket.copy()
    c = []
    for _ in range(10):
        c.append(np.vdot(ket, turned))
        turned = np.einsum(
            "ia,jb,kc,ld,me,abcde->ijklm",
            rotation,
            rotation,
            rotation,
            rotation,
            rotation,
            turned,
            optimize=True,
        ).transpose(4, 0, 1, 2, 3)
    p = np.array(
        [
            sum(v * np.exp(2j * np.pi * k * step / 10) for step, v in enumerate(c)).real
            / 10
            for k in range(10)
        ]
    )
    np.testing.assert_allclose(field.character_bins(payload[None])[0], p, atol=1e-13)


def test_real_native_collar_is_mirror_balanced_even_after_reading_the_core():
    _, _, core, _ = charged.source()
    for order in ("forward", "reverse"):
        word = field.contacts(order)
        pos = field.joint(core, word, False)
        neg = field.joint(core.conj(), word, False)
        np.testing.assert_allclose(pos, neg, atol=1e-14)
        np.testing.assert_allclose(pos, pos[:, :, (-np.arange(10)) % 10], atol=1e-14)
        assert pos[:, :, 1::2].max() < 1e-14
    controls = field.calibration()
    assert np.isclose(controls["half_mean"][[0, 2]].sum(), 1)
    assert np.isclose(controls["half_spin_plus"][1], 1)


def test_arrival_probability_and_angular_bins_are_independent_of_the_internal_mark():
    rng = np.random.default_rng(6727)
    for _ in range(4):
        v = rng.normal(size=3) + 1j * rng.normal(size=3)
        v /= np.linalg.norm(v)
        branches = retained.branches(v, 2, True)
        assert np.isclose(sum(p for _, site, p, _ in branches if site == 8), 0.25)
        for _, site, _, material in branches:
            if site:
                np.testing.assert_allclose(
                    retained.character(material)[::2], np.full(5, 0.2), atol=1e-13
                )
                np.testing.assert_allclose(
                    retained.character(material)[1::2], 0, atol=1e-13
                )
        assert all(k == 0 for _, k, _, _ in retained.branches(v, 2, False))


def test_full_ordered_seam_matches_the_conditional_delivery_rotation():
    radial = field.geometry()[0]
    states = np.stack([radial[0], radial[1]])
    gate = law.seam_kraus((0, 1), np.sqrt(2))[0][:3, :3]
    weights, payload = field.histories(radial[0], [(0, 1)], False)
    np.testing.assert_allclose(payload[1, :2], (gate @ states.T).T, atol=1e-14)
    np.testing.assert_allclose(weights[1], (1 - abs(np.vdot(*states)) ** 2) / 2)


def test_first_swap_moves_actual_material_and_second_absorber_recovers_the_blank():
    radial, turn, perm, _ = field.geometry()
    _, _, core, _ = charged.source()
    _, payloads = field.histories(core, field.contacts("forward")[:2], False)
    material = payloads[-1]
    remaining, received = field.absorb(material, radial)
    np.testing.assert_array_equal(remaining[0], material[0])
    np.testing.assert_array_equal(received[1:], material[1:])
    np.testing.assert_array_equal(remaining[1:], radial[1:])
    _, again = field.absorb(remaining, radial)
    np.testing.assert_allclose(
        field.character_bins(again[None])[0], np.eye(10)[0], atol=1e-13
    )

    def rotated(body):
        return body[np.argsort(perm)] @ turn.T

    rotated_pair = field.absorb(rotated(material), rotated(radial))
    for reference, measured in zip((remaining, received), rotated_pair, strict=True):
        np.testing.assert_allclose(rotated(reference), measured, atol=1e-13)
