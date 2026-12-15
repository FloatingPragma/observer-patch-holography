"""One common duration variation, five conserved contact readings, twenty regional entropies."""

from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.linalg import schur
from scipy.optimize import nnls

from . import face_meter as fm, member_duration as md, tree_volume as v
from ..rest_reference.eligible import require
from ...dynamics import PHASE_DENOMINATOR, RATE

OUT = Path(__file__).with_suffix(".json")
CUTS = np.asarray(list(combinations(range(6), 3)))
TILT = np.array([2.0, -1.0, -1.0])
PROBES = np.array([[1, -1j, 0], [1, 1j, 0]]) / np.sqrt(2)


def contacts(sector, gates):
    """Local derivative of i U†dU per visit, averaged over one sweep."""
    eye = np.eye(len(sector.words))
    d = np.zeros((len(sector.edges), len(eye), len(eye)), complex)
    u = eye
    for gate, layer in zip(gates, sector.layers, strict=True):
        total = np.zeros_like(eye)
        for j, field in enumerate(np.array(sector.fluxes).T):
            term = np.diag(field.astype(float) ** 2 / PHASE_DENOMINATOR)
            if j in layer:
                term += RATE * (eye - eye[sector.swaps[j]])
            total += term
            require(abs(term @ gate - gate @ term) < 1e-12, "own layer commutation")
            d[j] += u.conj().T @ term @ u / len(gates)
        require(abs(total - sector._generator(layer)) < 1e-12, "local action")
        u = gate @ u
    return d


def projection(key, f):
    _, s, gates, lower, state = md.second.apparatus(key, f)
    u, d = md.sweep(s, gates)
    t, w = schur(u, output="complex")
    val = t.diagonal()
    require(
        np.min(abs(val[:, None] - val) + np.eye(len(val))) > 0.0007, "simple spectrum"
    )
    require(abs((u @ w) - w * val) < 1e-12, "phase basis")
    b = w.conj().T @ state
    de = np.diagonal(w.conj().T @ contacts(s, gates) @ w, axis1=1, axis2=2).real
    p = fm.e.reduced(np.einsum("ji,ej,jk->eik", b.conj(), de, b))
    require(abs(p.sum(0) - md.contrast(md.steady(u, d)[0], state)) < 1e-12, "sum")
    final = u @ u @ state[:, 1:]
    sharp = np.einsum("ai,aj->aij", final.conj(), final)
    # Average over terminal ages, forgetting age before forming the entropy.
    steady = np.einsum("aj,ji,jk->aik", abs(w) ** 2, b[:, 1:].conj(), b[:, 1:])
    return s, p, dict(second=sharp, averaged=steady), lower


def theta(x):
    return (
        np.einsum("li,...ij,lj->...l", PROBES.conj(), x, PROBES).real
        - np.diagonal(x, axis1=-2, axis2=-1)[..., :2].real
    )


def reader(labels, bank):
    code = np.unique(labels, axis=0, return_inverse=True)[1].ravel()
    effects = np.einsum("aj,aik->jik", np.eye(code.max() + 1)[code], bank)
    require(abs(effects.sum(0) - np.eye(3)) < 1e-11, "unfiltered")
    freq = effects.trace(axis1=-2, axis2=-1).real / 3
    require((freq > 1e-12) | (abs(freq) < 1e-23), "support")
    hit = freq > 1e-12
    return np.einsum("j,jik->ik", -np.log(freq[hit]), effects[hit])


def centred(x):
    return x - np.trace(x, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3


def separator(source, gradient):
    """Find, then verify directly, an admissible variation separating one entropy."""

    def real(x):
        return np.concatenate((x.real, x.imag), axis=2).reshape(len(x), -1)

    a = centred(source)
    y = centred(gradient[None])[0]
    weights, _ = nnls(real(a).T, real(y[None])[0])
    r = y - np.einsum("e,eij->ij", weights, a)
    delta = -r / np.linalg.norm(r) + 0.002 * np.diag(TILT)
    delta = (delta + delta.conj().T) / 2
    delta -= np.trace(delta) * np.eye(3) / 3
    return delta


def separate(source, gradient):
    delta = separator(source, gradient)
    require(np.linalg.eigvalsh(np.eye(3) / 3 + delta / 6) > 0, "positive tilt")
    require(np.linalg.eigvalsh(np.eye(3) / 3 - delta / 6) > 0, "negative tilt")
    up = np.einsum("eij,ji->e", source, delta).real.min()
    down = -np.trace(gradient @ delta).real
    require(up > 5.0e-5 and down > 0.001, "strict separator")
    return float(up), float(down)


def analyse(key, f):
    s, p, banks, lower = projection(key, f)
    dp = p.diagonal(axis1=1, axis2=2).real @ TILT
    require((dp > 0.03) & (abs(theta(p)).max() < 1e-10), "contact test")
    proposals = {}
    for age, bank in banks.items():
        proposals[age] = {}
        for label, words in (("charge", lower), ("stock", np.asarray(s.words))):
            response = np.array([reader(words[:, r], bank) for r in CUTS])
            deriv = response.diagonal(axis1=1, axis2=2).real @ TILT
            gap = abs(theta(response)).max(axis=1)
            if age == "averaged":
                margins = np.array([separate(p, x) for x in response])
                check = dict(
                    min_contact_increase=round(float(margins[:, 0].min()), 9),
                    min_entropy_decrease=round(float(margins[:, 1].min()), 9),
                )
            else:
                check = {}
            proposals[age][label] = dict(
                **check,
                slope=np.round(deriv, 9).tolist(),
                matching_sign=int((deriv > 0).sum()),
                time_reversal_gap=np.round(gap, 9).tolist(),
                passes_phase_test=int((gap < 1e-9).sum()),
            )
    # No choice of intermediate record participates in the duration inference.
    triple = fm.candidates(key, f)
    weights, res, err, rank = fm.solve(
        triple["bank"], np.concatenate([p, p.sum(axis=0, keepdims=True)])
    )
    require((rank == 4) & (res.max() < 1e-11), "local recovery")
    return dict(
        contact_slopes=np.round(dp, 9).tolist(),
        worst_tolerance_bound=round(float(err.max()), 9),
        entropy_tests=proposals,
    )


def report():
    key, homes = v.find(md.GROUP)
    return dict(
        group=md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=v.o.ci.g.PIN,
        orders_sha256=v.o.PIN,
        edges=[key[0][j] for j in key[2]],
        regions=["".join(map(str, r)) for r in CUTS],
        fields={str(f): analyse(key, f) for f in v.FIELDS},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
