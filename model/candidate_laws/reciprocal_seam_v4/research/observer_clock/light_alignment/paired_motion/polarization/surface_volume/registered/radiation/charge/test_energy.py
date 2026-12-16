"""Check the infinite continuation, repeated motion and the locally coupled rival."""

from fractions import Fraction as F

import numpy as np
from flint import arb, ctx
from scipy import sparse

from . import geometry, isolate, modes, train, transport
from ..surface import plate


def test_tail_and_alias_constants():
    with ctx.workprec(128):
        h = arb(2).log()
        z = (-arb.pi()**2/h).exp()
        assert 4*z/(1-z) < arb(3)/10**6
        assert arb(4412712003)/10**10 < 2*h/arb.pi() < arb(4412712004)/10**10
    lo, hi = isolate.homogeneous()
    assert arb("0.0277075339964") < lo <= hi < arb("0.0277075339967")
    # Independent angular midpoint sums extrapolate their integrable origin.
    sums = []
    for n in (128, 256):
        x = (np.arange(n)+.5)*2*np.pi/n
        _, _, low, high = modes.spectrum(x, x[:, None], 0.)
        sums.append(sum(np.mean(1/np.sqrt(w*(4+w))) for w in (low, high))/24)
    assert abs(2*sums[1]-sums[0]-float(lo)) < 1e-8


def test_rational_residual_with_known_green_matrix():
    matrix = sparse.csr_matrix([[2, -1], [-1, 1]], dtype=np.int64)
    rhs = np.eye(2, dtype=np.int64)
    for v in (F(4, 2**32+1), F(6, 11), F(4)):
        lo, width = isolate.sandwich(matrix, rhs, v)
        det = (2+v)*(1+v)-1
        exact = [(1+v)/det, (2+v)/det, 1/det]
        a, b, off = [r-x for x, r in zip(lo, exact, strict=True)]
        assert 0 <= a+b <= width and a*b >= off**2


def test_defect_intervals_and_isolated_components():
    narrow = isolate.enclose(48)
    outer = isolate.enclose(96)
    for (a, b), (x, y) in zip(narrow, outer, strict=True):
        assert a < x < y < b
    assert outer[0][0] > F(28635, 10**6) and outer[1][1] < F(325, 10**4)
    assert F(379, 10**6) < outer[2][0] < outer[2][1] < F(614, 10**6)
    layer = geometry.build()
    alone = np.flatnonzero(np.diff(layer.divergence.indptr) == 0)
    assert len(alone) == 4
    for target in (2, 4):
        price, _ = transport.surface(layer, int(alone[0]), target, height=5)
        assert abs(price-9*target) < 1e-10


def test_exact_train_with_independent_uniform_modes():
    values = train.correlations(max(train.LENGTHS))
    for spacing in train.SPACINGS:
        for n in train.LENGTHS:
            work = float(train.cost(values[spacing], n))
            assert work > train.radiation_floor(n, spacing)
        n = 6
        # The integrand including the static projection is a trigonometric
        # polynomial of degree at most 2*spacing*(n-1)+n in each direction.
        k = 2*np.pi*(np.arange(48)+.5)/48
        _, delta, low, high = modes.spectrum(k[:, None, None], k[None, :, None], k)
        direct = 0.
        for value in (low, high):
            v = (2/3)*(value+delta)
            phase = 4*np.arcsin(np.sqrt(v)/4)
            travelling = sum(np.exp(1j*m*(k-spacing*phase)) for m in range(n))
            static = sum(np.exp(1j*m*k) for m in range(n))
            direct += np.mean((value*abs(travelling)**2+delta*abs(static)**2)/(value+delta))/24
        assert abs(float(train.cost(values[spacing], n))-direct) < 1e-13
    assert abs(float(train.cost(values[2], 128))-3.07537018587716) < 1e-12


def test_fully_coupled_upper_bound():
    bounds = modes.bound()
    assert bounds["trial"] < arb(".176") < arb(".424") < bounds["required"]
    h, v, t = modes.trial(32)
    assert 0 < 3*h+2*v < float(bounds["quanta"])
    assert .102 < t < .103


def test_dipole_lifts_on_both_registered_columns():
    """Check the two extensions to the unmodified graph in the low-frequency proof."""
    layer = geometry.build()
    full = geometry.build(registered=False)
    graph, _, _ = geometry.q_exterior.apparatus()
    patch = plate.unfold(graph, geometry.GATES)
    sheet = plate.extend(patch, layer.side)
    drop = full.laplacian()-layer.laplacian()
    vertices = layer.side**2
    copy = sparse.csr_matrix((np.ones(vertices), (np.arange(vertices), sheet.group)),
                             shape=(vertices, len(sheet.area)))
    bare = full.face @ full.face.T
    for gate, partner in geometry.GATES:
        x, y = layer.owners[gate], layer.owners[partner]
        col, = sorted(set(layer.divergence[x].indices) & set(layer.divergence[y].indices))
        for op, area, owners in ((layer.divergence, np.ones(2*vertices), True),
                                 (layer.face, sheet.area, False)):
            r = op[:, col].toarray().ravel()
            for t in (1/16, 1/256):
                matrix = (op @ op.T+t*sparse.diags(area)).tocsc()
                p = sparse.linalg.spsolve(matrix, r)
                assert np.max(abs(p)) <= r @ p+1e-12 <= 1+1e-12
                assert abs(area @ p) < 1e-9
                if owners:
                    source = r+drop @ p
                    assert np.max(abs((full.laplacian() @ p+t*p)-source)) < 1e-12
                    differences = full.divergence.T @ p
                    assert np.max(abs(differences)) <= 1+1e-12
                else:
                    lifted = copy @ p
                    source = bare @ lifted+t*lifted
                    assert np.max(abs(copy.T @ source-r)) < 1e-12
                    assert np.max(abs(source)) < 13
                    np.testing.assert_allclose(lifted @ lifted, (p*area) @ p, atol=1e-12)
