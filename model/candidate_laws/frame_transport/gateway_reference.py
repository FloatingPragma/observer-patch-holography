"""Transport of a framed code entangled with a reference across one declared gateway.

The occupied endpoint and vacuum have count contrast one for each species present.
The bit and chart are known. With one load of each kind the two successive Born
draws define a product instrument conditional on these settings. A finite list
of seeded pseudo-random histories need not sample that product exactly.
"""
import numpy as np

from . import gateways, law, turns


def _instrument(species, chart, exchange):
    """Conditional Kraus operators in port order and the matching coherent route."""
    bras, receivers, route = np.ones((1, 1)), np.ones((1, 1)), np.ones((1, 1))
    for kind in species:
        dim = turns.code(kind).shape[1]
        amplitudes = np.column_stack([
            gateways.amplitudes(kind, [ket], 1) for ket in np.eye(dim)
        ])
        received_ports = chart if exchange else range(law.PORTS)
        outputs = np.array([gateways.own(kind, p) for p in received_ports])
        one_route = turns.rotation_on_code(chart, (kind,)) if exchange else np.eye(dim)
        bras = np.kron(bras, amplitudes)
        receivers = np.kron(receivers, outputs)
        route = np.kron(route, one_route)
    return receivers[:, :, None] * bras[:, None, :], route


def _close(value, expected, what):
    if not np.allclose(value, expected, atol=2e-10, rtol=0):
        raise ArithmeticError(what)


def check_port_branches(kraus, species, chart, exchange):
    """Identify both marginals of each labelled rank-one branch in port order.

    The independent instrument embeds the code and projects onto each addressed
    port coordinate. For a pair its row order is (first-species port, second-
    species port), with the second label varying fastest.
    """
    source, destination = np.ones((1, 1)), np.ones((1, 1))
    for kind in species:
        rows = turns.code(kind)
        source = np.kron(source, rows)
        destination = np.kron(destination, rows[list(chart)] if exchange else rows)
    if kraus.shape != (len(source), source.shape[1], source.shape[1]):
        raise ArithmeticError("wrong number or dimension of labelled port branches")
    adjoint = kraus.conj().transpose(0, 2, 1)
    _close(adjoint @ kraus, source.conj()[:, :, None] * source[:, None, :],
           "wrong input effect for a named port")
    # Each destination ray has the same norm as the corresponding source
    # row. These two outer products determine this rank-one operation up to
    # its unobservable outcome phase.
    _close(kraus @ adjoint, destination.conj()[:, :, None] * destination[:, None, :],
           "wrong conditional output for a named port")


class _ChoosePort:
    def __init__(self, port, probabilities):
        self.port = port
        self.probabilities = probabilities

    def choice(self, size, *, p):
        if size != law.PORTS or p[self.port] <= 0:
            raise ArithmeticError("unsupported native port draw")
        _close(p, self.probabilities, "wrong native categorical port law")
        return self.port


def check_emitted_ports(species):
    """Check the emitted label at every supported native draw on every owned input."""
    basis = turns.code(species)
    embedding = basis @ basis.conj().T
    for source in range(law.PORTS):
        probabilities = abs(embedding[:, source]) ** 2 / embedding[source, source].real
        for port in np.flatnonzero(probabilities > 1e-12):
            reported, norm = gateways.read(species, (source,), _ChoosePort(port, probabilities))
            if reported != (port,):
                raise ArithmeticError("native reader emitted a different port label")
            _close(norm, 1, "native port reader lost probability")


def reference_test(kraus, route):
    """Check all labelled Choi blocks and the mixture after the labels are forgotten."""
    dim = route.shape[0]
    identity = np.eye(dim)
    _close(route.conj().T @ route, identity, "coherent route is not unitary")
    # Each row of vectors is an output/reference ket including the port probability.
    vectors = kraus.reshape(-1, dim * dim) / np.sqrt(dim)
    choi = vectors.T @ vectors.conj()
    _close(np.einsum("aiaj->ij", choi.reshape(dim, dim, dim, dim)),
           identity / dim, "the instrument is not trace preserving")
    singular = np.linalg.svd(kraus, compute_uv=False)
    if np.any(singular[:, 0] <= 0):
        raise ArithmeticError("empty labelled outcome")
    _close(singular[:, 1:], 0, "a labelled output retains reference entanglement")

    ideal = route.reshape(-1) / np.sqrt(dim)
    fidelity = float(np.linalg.norm(vectors.conj() @ ideal) ** 2)
    _close(fidelity, 1 / dim, "uncorrected port labels do not attain the separable bound")
    # The reference conditional on each label is pure. Even if that label is
    # retained, any local recovery gives a product state with Bell overlap <= 1/d.
    # In the destination chart the Kraus operators are sqrt(w_p) times the
    # port projectors P_p up to phase. Since sum(w_p P_p) = I and tr(P_p)=1,
    # J|ideal> = |ideal>/d. The positive remainder is (1-1/d) times a channel:
    # J and Phi both have input marginal I/d.
    ideal_choi = np.outer(ideal, ideal.conj())
    _close(choi @ ideal, ideal / dim, "the Bell vector is not an eigenstate of the mixture")
    residual = choi - ideal_choi / dim
    if np.linalg.eigvalsh(residual)[0] < -2e-10:
        raise ArithmeticError("the candidate remainder is not completely positive")
    # The Bell input attains the upper bound from this channel decomposition.
    half_trace_distance = np.abs(np.linalg.eigvalsh(choi - ideal_choi)).sum() / 2
    _close(half_trace_distance, 1 - 1 / dim, "Bell input misses the diamond distance bound")
    return fidelity, float(half_trace_distance)


def run():
    """All proper charts, including the reverse of every crossing, and both bit values."""
    maps = gateways.group()[0]
    data = {}
    for kind in law.FRAMED:
        check_emitted_ports(kind)
    for species in ((law.A,), (law.B,), law.FRAMED):
        for exchange in (False, True):
            # A zero bit retains both cells' contents for every chart.
            for chart in (maps if exchange else [tuple(range(law.PORTS))]):
                kraus, route = _instrument(species, chart, exchange)
                check_port_branches(kraus, species, chart, exchange)
                fidelity, distance = reference_test(kraus, route)
        data["+".join(s.name for s in species)] = {
            "code_dimension": route.shape[0],
            "port_outcomes": len(kraus),
            "best_reference_fidelity": round(fidelity, 12),
            "least_half_diamond_distance": round(distance, 12),
        }
    return data
