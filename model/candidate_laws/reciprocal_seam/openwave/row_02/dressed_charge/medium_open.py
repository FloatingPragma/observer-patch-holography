"""What the central electric reader sees on reopening all fifteen exchanges."""

import argparse
from itertools import combinations
import json

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh, expm_multiply


def chain(gain):
    """Order the seats from the far A end through 10, 11 to the far B end."""
    codes = np.sort([sum(1 << i for i in occupied) for occupied in combinations(range(16), 8)])
    bits = (codes[:, None] >> np.arange(16)) & 1
    cuts = np.cumsum(np.tile([2, 1], 8) - 3*bits, axis=1)
    np.testing.assert_array_equal(cuts[:, -1], 0)
    flux = cuts[:, 7]//3
    reflection = np.searchsorted(codes, (1-bits[:, ::-1]) @ (1 << np.arange(16)))
    np.testing.assert_array_equal(flux[reflection], flux)

    # The twenty-four parked colours add the same 48/36 to every word.
    h0 = sparse.diags((cuts**2).sum(axis=1)/36, format="csr")
    for bond in range(15):
        unlike = bits[:, bond] != bits[:, bond+1]
        dest = np.searchsorted(codes, codes ^ ((3 << bond)*unlike))
        rows = np.arange(len(codes))
        swap = sparse.csr_matrix((np.ones(len(rows)), (rows, dest)), shape=h0.shape)
        term = (sparse.eye(len(rows)) - swap)*(gain/2)
        if bond == 7:
            center, flip = term, unlike
            np.testing.assert_array_equal(abs(flux[dest]-flux), unlike)
        else:
            np.testing.assert_array_equal(flux[dest], flux)
            h0 += term
    for op in (h0, center):
        if (op - op[reflection][:, reflection]).nnz or (op - op.T).nnz:
            raise ValueError("Broken reflection or self-adjointness")
    return codes, flux, flip, reflection, h0, center


def exit_bound(gain, q, unlike, fraction=1):
    """One record from any sharp cut sector, using only two endpoint readings."""
    t = gain*fraction/2
    commutator = 2*gain + (2*abs(q)+1)/4
    return (t/3 * max(0., np.sqrt(unlike)-(commutator+t)/6))**2


def panel(gain, fraction=1):
    if not 0 < gain <= 1 or not 0 < fraction <= 1:
        raise ValueError("Choose positive gains and a contact fraction up to one")
    _, flux, flip, reflection, h0, center = chain(gain)
    h = h0 + fraction*center
    sectors, initial = [], []
    for q in (-1, 0, 1):
        ids = np.flatnonzero(flux == q)
        energy, mode = eigsh(h0[ids][:, ids], k=1, which="SA", v0=np.ones(len(ids)), tol=1e-13)
        v = np.zeros(len(flux))
        v[ids] = mode[:, 0]
        np.testing.assert_allclose(h0 @ v, energy[0]*v, atol=1e-11, rtol=0)
        np.testing.assert_allclose(v[reflection], v, atol=1e-11)
        initial.append(v)
        unlike = np.sum(v[flip]**2)
        out = expm_multiply((-1j/3)*h, v)
        prob = np.sum(abs(out[flux != q])**2)
        bound = exit_bound(gain, q, unlike, fraction)
        if prob < bound - 1e-12:
            raise ValueError("One-record comparison violates the commutator bound")
        sectors.append(dict(q=q, energy=float(energy[0]), unlike=float(unlike),
                            exit_probability=float(prob), exit_lower=float(bound)))

    # A parity-even start alone would miss a lower parity-odd state.
    seed = np.random.default_rng(1011).normal(size=len(flux))
    energy, modes = eigsh(h, k=6, which="SA", v0=seed, tol=1e-13)
    residual = np.linalg.norm(h @ modes - modes*energy, axis=0).max()
    if residual > 1e-10 or min(np.diff(energy)) < 1e-9:
        raise ValueError("Unresolved low lines")
    ground = modes[:, 0]
    mean = ground**2 @ flux
    probe = (flux-mean)*ground
    variance = probe @ probe
    lines = []
    for i, v in enumerate(modes.T):
        sign = 1 if v @ v[reflection] > 0 else -1
        np.testing.assert_allclose(v[reflection], sign*v, atol=1e-10, rtol=0)
        probs = [float(v[flux == q] @ v[flux == q]) for q in (-1, 0, 1)]
        other = v[abs(flux) > 1]
        lines.append(dict(gap=float(energy[i]-energy[0]), parity=sign,
                          cut_weights=probs, remaining=float(other @ other),
                          flux_strength=float((v @ probe)**2/variance),
                          closed_overlaps=[float((v @ u)**2) for u in initial]))
    return dict(gain=gain, fraction=fraction, closed=sectors, ground=float(energy[0]),
                mean=float(mean), variance=float(variance), lines=lines,
                residual=float(residual))


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps([panel(1), panel(0.5)], indent=2, allow_nan=False))
