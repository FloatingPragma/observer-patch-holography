import numpy as np
import pytest

from . import gateway_reference as ref
from . import gateways, law


def test_complete_reference_audit():
    rows = ref.run()
    for key, dim, ports in (("a", 3, 12), ("b", 2, 12), ("a+b", 6, 144)):
        assert rows[key] == {
            "code_dimension": dim, "port_outcomes": ports,
            "best_reference_fidelity": round(1 / dim, 12),
            "least_half_diamond_distance": round(1 - 1 / dim, 12),
        }


def test_reference_audit_rejects_lost_label_and_wrong_chart_and_coherent_transfer():
    chart = next(g for g in gateways.group()[0] if tuple(g) != tuple(range(law.PORTS)))
    kraus, route = ref._instrument((law.B,), chart, True)
    with pytest.raises(ArithmeticError, match="trace preserving"):
        ref.reference_test(kraus[1:], route)
    with pytest.raises(ArithmeticError, match="separable bound"):
        ref.reference_test(kraus, np.eye(2))
    with pytest.raises(ArithmeticError, match="retains reference entanglement"):
        ref.reference_test(route[None, :, :], route)


@pytest.mark.parametrize("species", [(law.A,), (law.B,), law.FRAMED])
@pytest.mark.parametrize("exchange", [False, True])
def test_native_port_binding_rejects_repeated_projective_basis_and_scrambled_labels(species, exchange):
    chart = next(g for g in gateways.group()[0] if tuple(g) != tuple(range(law.PORTS)))
    kraus, route = ref._instrument(species, chart, exchange)
    dim = len(route)
    repeats = len(kraus) // dim
    basis = np.eye(dim)
    impostor = np.tile([route @ np.outer(e, e) for e in basis], (repeats, 1, 1)) / np.sqrt(repeats)
    # Both false instruments pass the generic recovery theorem, with the
    # right number of equally weighted labels and exactly the same fidelity.
    for wrong in (impostor, np.roll(kraus, 1, axis=0)):
        fidelity, _ = ref.reference_test(wrong, route)
        assert fidelity == pytest.approx(1 / dim)
        with pytest.raises(ArithmeticError, match="input effect"):
            ref.check_port_branches(wrong, species, chart, exchange)
    wrong_destination = np.roll(kraus, 1, axis=1)
    with pytest.raises(ArithmeticError, match="conditional output"):
        ref.check_port_branches(wrong_destination, species, chart, exchange)


def test_relabelled_native_draw_fails_even_when_the_aggregate_distribution_survives(monkeypatch):
    original = gateways.read

    def relabel(*args):
        (port,), norm = original(*args)
        return ((port + 1) % law.PORTS,), norm

    monkeypatch.setattr(gateways, "read", relabel)
    with pytest.raises(ArithmeticError, match="different port label"):
        ref.check_emitted_ports(law.B)
