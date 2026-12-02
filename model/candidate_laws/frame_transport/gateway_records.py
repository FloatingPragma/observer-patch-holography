"""Endpoint records of an intact content under the declared gateway reading."""
from __future__ import annotations

from itertools import product

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from . import frames, gateways, law, turns


def port_kernel(species):
    """Source rows, endpoint columns, with one port reading of an owned ray."""
    return np.array([np.abs(gateways.amplitudes(species, [gateways.own(species, p)], 1)) ** 2
                     for p in range(law.PORTS)])


def endpoint_kernel(species, service_reads):
    """Port law after the compulsory readings and one final comparison reading."""
    if isinstance(service_reads, bool) or not isinstance(service_reads, int) or service_reads < 0:
        raise ValueError('the number of service readings must be a nonnegative integer')
    return np.linalg.matrix_power(port_kernel(species), service_reads + 1)


def _require_same(actual, expected):
    if not np.allclose(actual, expected, rtol=0, atol=1e-12):
        raise ArithmeticError('the source and comparison port probabilities disagree')


def _real_embedding(element):
    """Real part at the embedding z = exp(i pi/10)."""
    return sum(sp.Rational(c.numerator, c.denominator) * sp.cos(k * sp.pi / 10)
               for k, c in enumerate(reversed(element.to_list())))


def _spectral_projector(species, dimension, field):
    """Resolve the highest magnetic adjacency level exactly in Q(exp(i pi/10))."""
    size = law.PORTS
    entries = [[field.zero for _ in range(size)] for _ in range(size)]
    z = field.unit
    for i, j in law.CELL_SEAMS:
        exponent = int(law.UNIT_LINKS[i, j]) * species.flux
        entries[j][i] = z ** (exponent % 20)
        entries[i][j] = z ** (-exponent % 20)
    adjacency = DomainMatrix(entries, (size, size), field)
    polynomial = sp.Poly.from_list(adjacency.charpoly(), sp.Symbol('x'), domain=field)
    factors = polynomial.factor_list()[1]
    if any(f.degree() != 1 for f, _ in factors) or sum(n == dimension for _, n in factors) != 1:
        raise ArithmeticError('the magnetic adjacency does not have the expected levels')
    roots = [(-factor.rep.to_list()[-1], n) for factor, n in factors]
    selected = next(root for root, n in roots if n == dimension)
    identity = DomainMatrix.eye(size, field).to_dense()
    projector = identity
    for root, _ in roots:
        if root == selected:
            continue
        difference = selected - root
        # All eigenvalues are real by Hermiticity.
        if _real_embedding(difference).is_positive is not True:
            raise ArithmeticError('the selected code is not strictly lowest in seam cost')
        projector = (projector * (adjacency - identity * root)) * (field.one / difference)
    if projector * projector != projector:
        raise ArithmeticError('invalid level projector')
    return projector.to_list()


def _certify_bands(distance, field):
    """Four orthogonal distance projectors on the twelve port labels."""
    radial = field.one + 2 * (field.unit ** 4 - field.unit ** 6)  # positive sqrt(5)
    coordinate = [field.one, radial / 5, -radial / 5, -field.one]
    dual = [field.one, -radial / 5, radial / 5, -field.one]
    profiles = [[field.one / 12] * 4, [x / 4 for x in coordinate],
                [5 * (3 * x * x - 1) / 24 for x in coordinate], [y / 4 for y in dual]]
    bands = [DomainMatrix([[row[int(r)] for r in shell] for shell in distance],
                          (law.PORTS, law.PORTS), field) for row in profiles]
    identity = DomainMatrix.eye(law.PORTS, field).to_dense()
    if sum(bands[1:], bands[0]) != identity:
        raise ArithmeticError('the four directions do not exhaust port space')
    for i, j in product(range(4), repeat=2):
        expected = bands[i] if i == j else identity * field.zero
        if not (bands[i] * bands[j] - expected).is_zero_matrix:
            raise ArithmeticError('invalid distance projectors')
    return profiles


def _certify_kernel(species, distance, field, profiles):
    dimension = turns.code(species).shape[1]
    projector = _spectral_projector(species, dimension, field)
    weights = ([field.one, field.one / 2, field.one / 10, field.zero] if species == law.A
               else [field.one, field.zero, field.zero, field.one / 3])
    profile = [sum((w * row[r] for w, row in zip(weights, profiles, strict=True)), field.zero)
               for r in range(4)]
    for p, q in product(range(law.PORTS), repeat=2):
        probability = law.PORTS * projector[p][q] * projector[q][p] / dimension
        if probability != profile[int(distance[p, q])]:
            raise ArithmeticError('exact code port probabilities contradict the distance law')
    return np.array([float(_real_embedding(value)) for value in profile])[distance]


def _chart_controls(species, kernel):
    # Deferred reading carries the ray unmeasured, using the candidate's rotation
    # lift. This also checks the labelling when an exchange bit changes the owner.
    code = turns.code(species)
    rays = np.column_stack([gateways.own(species, p) for p in range(law.PORTS)])
    for rotation in gateways.group()[0]:
        chart = turns.rotation_on_code(rotation, (species,))
        mapped = list(rotation)
        coherent = np.abs(code @ chart @ rays).T ** 2
        _require_same(coherent[:, mapped], kernel)
        _require_same(kernel[np.ix_(mapped, mapped)], kernel)


def _tv_rows(first, second):
    return np.abs(first - second).sum(axis=1) / 2


def _loop_readings(kernels):
    """Conditional on crossing each named seam once, with one read per crossing."""
    maps, compose, _, identity = gateways.group()
    sizes, returns = {}, {}
    for level in gateways.LEVELS:
        sphere = gateways.Sphere(level)
        paths = gateways.observer_loop_charts(sphere)
        sizes[str(sphere.cells)] = len(paths)
        for charts in paths:
            n = len(charts)
            around = identity
            for chart in charts:
                around = compose[chart, around]
            for name, kernel in kernels.items():
                arrived = np.eye(law.PORTS)
                for chart in charts:
                    # The service reads in the sender's chart, then exchanges.
                    arrived = (arrived @ kernel)[:, np.argsort(maps[chart])]
                aligned = arrived[:, maps[around]]
                _require_same(aligned, np.linalg.matrix_power(kernel, n))
                # Diagonals of the exact band projectors equal rank / 12.
                terms = 3 * 0.5**n + 5 * 0.1**n if name == 'a' else 3 * (1 / 3)**n
                _require_same(np.diag(aligned), (1 + terms) / law.PORTS)
                returns.setdefault(str(n), {})[name] = gateways.r6(aligned[0, 0])
    return {'loops_by_carrier_cells': sizes, 'chart_image_probability_by_crossings': returns}


def run():
    """Complete endpoint comparisons. Symmetry permits one value for all preparations."""
    distance = frames.distances()
    field = sp.QQ.cyclotomic_field(20)
    profiles = _certify_bands(distance, field)
    single = {}
    for species in law.FRAMED:
        exact = _certify_kernel(species, distance, field, profiles)
        kernel = port_kernel(species)
        _require_same(kernel, exact)
        _require_same(kernel.sum(axis=1), 1)
        _chart_controls(species, kernel)
        single[species.name] = kernel

    all_kernels = {**single, 'ab': np.kron(single['a'], single['b'])}
    out = {}
    for name, kernel in all_kernels.items():
        by_count = {}
        for reads in (0, 1, 2, 4, 8):
            service = np.linalg.matrix_power(kernel, reads + 1)
            _require_same(service.sum(axis=1), 1)
            tv = _tv_rows(service, kernel)
            _require_same(tv, tv[0])
            by_count[str(reads)] = gateways.r6(tv[0])
        out[name] = {'start_labels': len(kernel), 'endpoint_labels': len(kernel),
                     'total_variation_from_deferred_read_by_service_reads': by_count}
    out['conditional_loop_readings'] = _loop_readings(single)
    return out
