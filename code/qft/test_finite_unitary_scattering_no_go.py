from __future__ import annotations

from pathlib import Path

import pytest

from finite_unitary_scattering_no_go import (
    audit_step,
    default_replays,
    identity,
    relative_comparison,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
BOUNDARY_SURFACE = (
    REPO_ROOT / "paper" / "tex_fragments" / "QFT_STRUCTURAL_INHERITANCE_STATUS.tex"
)


def test_exact_controls_attack_both_claim_and_boundary() -> None:
    identity_replay, swap, quarter_turn = default_replays(horizon=17)

    assert not identity_replay.nonidentity
    assert identity_replay.adjacent_displacements_squared == (0,) * 17

    for replay in (swap, quarter_turn):
        assert replay.nonidentity
        assert replay.one_step_displacement_squared > 0
        assert replay.adjacent_displacements_squared == (
            replay.one_step_displacement_squared,
        ) * 17
        assert replay.factorization_holds
        assert replay.identical_relative_comparison_is_constant


def test_relative_comparison_control_can_converge_for_nontrivial_steps() -> None:
    swap = ((0, 1), (1, 0))
    for exponent in range(25):
        assert relative_comparison(swap, swap, exponent) == identity(2)


def test_nonorthogonal_input_fails_closed() -> None:
    with pytest.raises(ValueError, match="exact orthogonal"):
        audit_step("shear", ((1, 1), (0, 1)))


def test_noninteger_input_fails_closed_instead_of_truncating() -> None:
    with pytest.raises(ValueError, match="exact integers"):
        audit_step("fractional", ((1, 0.5), (0, 1)))


def test_paper_boundary_forbids_scattering_promotion() -> None:
    boundary = " ".join(BOUNDARY_SURFACE.read_text(encoding="utf-8").split())
    assert "relative evolution can converge" in boundary
    assert "Comparison dynamics, selected projected scalar" in boundary
    assert "The theorem constructs no S-matrix" in boundary
    assert "interacting-QFT/RG/scattering construction remains unresolved" not in boundary
    assert r"it does not close issue~\#743" not in boundary
