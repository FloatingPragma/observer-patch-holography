import numpy as np
import pytest

from . import gateway_records as records
from . import gateways, law


class ReadingProbabilities:
    """Capture the full law passed to the live reader's draw; return an allowed port."""

    def choice(self, count, *, p):
        assert count == len(p) == law.PORTS
        self.probabilities = p.copy()
        return int(np.argmax(p))


@pytest.mark.parametrize('species', law.FRAMED)
def test_native_gateway_draws_compose_to_the_endpoint(species):
    observed = []
    for port in range(law.PORTS):
        draw = ReadingProbabilities()
        result, norm = gateways.read(species, (port,), draw)
        assert norm == pytest.approx(1, abs=1e-12)
        assert draw.probabilities[result[0]] == max(draw.probabilities)
        observed.append(draw.probabilities)
    observed = np.asarray(observed)
    np.testing.assert_allclose(observed, records.endpoint_kernel(species, 0), atol=1e-12)
    np.testing.assert_allclose(observed @ observed, records.endpoint_kernel(species, 1), atol=1e-12)


def test_all_start_labels_distinguish_compulsory_reading_from_deferred_reading():
    # Sum all intermediate port outcomes. At each seam distance there are
    # 1, 5, 5, 1 possible endpoint ports. For a pair take both shell counts.
    root = np.sqrt(5)
    expected = [(1 + root) / 16, (1 + root) / 18, (110 + 43 * root) / 720]
    a, b = [records.port_kernel(s) for s in law.FRAMED]
    for kernel, variation in zip((a, b, np.kron(a, b)), expected, strict=True):
        tv = 0.5 * np.abs(kernel - kernel @ kernel).sum(axis=1)
        np.testing.assert_allclose(tv, variation, atol=1e-12)
    receipt = records.run()
    assert [receipt[s]['total_variation_from_deferred_read_by_service_reads']['1']
            for s in ('a', 'b', 'ab')] == [round(v, 6) for v in expected]


def test_a_normalized_uniform_reader_fails_the_source_check(monkeypatch):
    monkeypatch.setattr(records, 'port_kernel', lambda species: np.full((12, 12), 1 / 12))
    with pytest.raises(ArithmeticError, match='port probabilities disagree'):
        records.run()


@pytest.mark.parametrize('reads', (True, -1, 1.5))
def test_endpoint_read_count_must_be_a_nonnegative_integer(reads):
    with pytest.raises(ValueError):
        records.endpoint_kernel(law.B, reads)
