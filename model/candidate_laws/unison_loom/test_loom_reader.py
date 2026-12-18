"""Independent checks of the Loom receiver on the first L1 booking."""
import base64
from hashlib import sha256
import json
from pathlib import Path
import zlib

import numpy as np
import pytest
from scipy.linalg import expm

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from ..unison_weave import law as weave
from ..unison_weave.transport import face
from . import reader


@pytest.fixture(scope="module")
def record():
    path = Path(__file__).parent
    manifest = json.loads((path / "manifest.json").read_bytes())
    key = next(k for k in manifest if k.startswith("L1-"))
    info, tape, signs, receipts = receive(path / "records" / key)
    assert receipts == manifest[key]["receipts"]
    return info, tape, signs


def ordered_products(info, U):
    """Trace the received oriented rings with the older direct-link walk."""
    _, pairs, idx, _ = weave.setup(info)
    index = {tuple(pair): e for pair, e in zip(pairs, idx, strict=True)}
    out = []
    for f in range(len(info["faces"])//2+2):
        acc = np.eye(5)
        for a, b in face(info, f):
            v = U[index[min(a,b), max(a,b)]]
            acc = (v if a < b else v.conj().T) @ acc
        out.append(acc)
    return np.stack(out)


def test_right_gradient_by_directional_differentiation(record):
    info, tape, _ = record
    mesh = reader.layout(info)
    z = (tape["lo"][0]-tape["hi"][0]) / np.sqrt(12)
    U = np.stack([expm(1j*x*ports.H[p]) for p, x in zip(mesh.port, z, strict=True)])
    traces, gradient = reader.loops_and_gradient(mesh, U)
    W = ordered_products(info, U)
    for k, block in [(0, W[:, :3, :3]), (2, W[:, 3:, 3:])]:
        np.testing.assert_allclose(traces[:, k]+1j*traces[:, k+1],
                                   np.trace(block, axis1=1, axis2=2), atol=1e-13, rtol=0)
    area = np.bincount(np.ravel(info["faces"]))/6
    def energy(links):
        rings = ordered_products(info, links)
        return np.sum((1-np.trace(rings, axis1=1, axis2=2).real/5)/area)
    # A noncentral direction makes the distinction between right and left visible.
    X = 1j*ports.H[(mesh.port+1)%12]*np.cos(np.arange(len(U)))[:, None, None]
    eps = 1e-5
    du = np.stack([expm(eps*x) for x in X])
    slope = (energy(U @ du)-energy(U @ reader.adjoint(du)))/(2*eps)
    assert slope == pytest.approx(np.vdot(gradient, X).real/5, abs=1e-8)
    assert abs(slope - np.vdot(U @ gradient @ reader.adjoint(U), X).real/5) > 1e-4


def test_no_detector_or_sign_leakage_and_causal_prefix(record):
    info, tape, signs = record
    a = reader.replay(info, tape, signs, stop=24, report=True)
    assert a["gauss_max"] < 1e-10
    assert not np.any(a["prob"][signs[:24] == 0])
    # Only the contrasts in the requested prefix. No measured output columns.
    n = min(4, len(signs))
    z = tape["lo"][:n] - tape["hi"][:n]
    stripped = dict(lo=z, hi=np.zeros_like(z))
    raw = sphere._codes(info)[:, :3*n].tobytes()
    keys = ("faces", "partners", "level", "initial_loads")
    short = {k: info[k] for k in keys}
    short.update(records=base64.b64encode(zlib.compress(raw)).decode(),
                 records_sha256=sha256(raw).hexdigest(), passes=n)
    b = reader.replay(short, stripped, -signs[:n], stop=24, report=True)
    for key in ("loop", "electric", "prob", "U"):
        np.testing.assert_allclose(a[key][:n], b[key], rtol=0, atol=1e-13)
    U = b["U"]
    ratio = np.linalg.det(U[:, :, :3, :3])
    np.testing.assert_allclose(ratio[1:], ratio[:-1]*np.exp(1j*b["electric"][:-1]/3),
                               rtol=0, atol=1e-12)
    empty = reader.replay(info, stripped, signs, stop=0)
    assert empty["prob"].size == 0 and empty["gauss_max"] == 0.


def test_serial_carriage_and_controls(record):
    info, tape, signs = record
    out = reader.replay(info, tape, signs, stop=4, report=True)
    visits, pairs, indices, setting = weave.setup(info)
    n, T = len(visits), info["passes"]
    codes = sphere._codes(info).reshape(n, T, 3)
    psi = np.tile(weave.PLUS, (n, 1))
    for t, U in enumerate(out["U"]):
        psi[:, 3:] *= np.exp(-1j*np.pi/6)
        for (a, b), e in zip(pairs, indices, strict=True):
            z = (tape["lo"][t,e]-tape["hi"][t,e]) / np.sqrt(12)
            v = expm(1j*z*ports.H[setting[e]])
            u, w = v@psi[a], v.conj().T@psi[b]
            code = int(codes[a,t,visits[a].index(b)])
            x, y, gain = code//27, code//9 % 3, code//3 % 3-code//27
            if abs(x-y) == 1 and gain:
                u, w = U[e].conj().T@w, U[e]@u
            psi[a], psi[b] = u, w
        for j in np.flatnonzero(signs[t]):
            p = abs(np.vdot(weave.TEST[j%2], psi[j]))**2
            assert p == pytest.approx(out["prob"][t,j], abs=1e-12)
            psi[j] = weave.PLUS
    uncoupled = reader.replay(info, tape, signs, stop=4, carry=False)
    for k in ("loop", "electric"):
        np.testing.assert_allclose(uncoupled[k], out[k], atol=1e-13, rtol=0)
    assert np.max(abs(uncoupled["prob"]-out["prob"])) > 1e-3
    assert reader.replay(info, tape, signs, stop=4, source=0)["gauss_max"] > .5
    flat = reader.replay(info, tape, signs, stop=1, initial=False)
    np.testing.assert_array_equal(flat["loop"][0], np.tile([3,0,2,0], (n//2+2,1)))


def test_no_remote_effect_without_force(record):
    info, tape, signs = record
    mesh = reader.layout(info)
    out = reader.replay(info, tape, signs, force=0, stop=12)
    before = reader.replay(info, tape, signs, force=0, source=0, stop=12)
    code = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    touched = np.zeros(mesh.corners, bool)
    for t, row in enumerate(out["loop"]):
        np.testing.assert_allclose(row[~touched], before["loop"][t, ~touched],
                                   atol=1e-12, rtol=0)
        for home, friends in enumerate(info["partners"]):
            for slot, peer in enumerate(friends):
                x = code[home, t, slot]
                if x//27 != x//3 % 3:
                    border = set(info["faces"][home]).intersection(info["faces"][peer])
                    touched[list(border)] = True
    assert touched.any()


def test_central_only_leaves_absolute_traces_frozen(record):
    info, tape, signs = record
    full = reader.replay(info, tape, signs, stop=12)
    ctrl = reader.replay(info, tape, signs, stop=12, report=True, central_only=True)
    np.testing.assert_array_equal(ctrl["loop"][0], full["loop"][0])
    np.testing.assert_array_equal(ctrl["prob"][0], full["prob"][0])
    np.testing.assert_allclose(ctrl["electric"][0], full["electric"][0],
                               rtol=0, atol=1e-14)
    phases = np.exp(ctrl["electric"][:-1, :, None] * reader.Y.diagonal() / 3)
    np.testing.assert_allclose(ctrl["U"][1:], ctrl["U"][:-1] * phases[:, :, None, :],
                               rtol=0, atol=1e-13)
    def discrepancy(panel):
        z = panel["loop"]
        square = z[..., ::2]**2 + z[..., 1::2]**2
        return np.max(np.abs(square[1:] - square[0]))
    assert discrepancy(ctrl) < 1e-12
    assert discrepancy(full) > 1e-3
