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
