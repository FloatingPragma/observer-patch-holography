"""Joint terminal detection of two separated neutral colour determinants."""

from itertools import combinations
import sympy as sp
import numpy as np

from ...research.common_source import motion as m
from ...research.free_records.box import cli

N = 12


def projection():
    # The determinant on each side is the simultaneous -1 space
    # for the four adjacent transpositions within the two triples.
    swaps = m.colour()
    h = sum(np.eye(5) + swaps[i] for i in (0, 1, 3, 4))
    a, b = np.linalg.eigh(h)
    assert abs(a[0]) < 1e-13 and a[1] > 1
    assert abs(b[0, 0] ** 2 - 1 / 3) < 1e-13
    # Fix the relative phase against the declared launch tensor.
    return swaps, -np.sign(b[0, 0]) * b[:, 0]


def setup(data, spaces, ids):
    w, _, _, cuts = data
    loc = np.arange(1, 11)
    initial = np.flatnonzero((spaces == loc).all(axis=1)).item()
    v = np.zeros((len(w), 5, 6), complex)
    v[ids[initial].reshape(6, 27), 0, np.arange(6)[:, None]] = np.array(
        [(-1) ** sum(a) for a in m.LAYOUTS]
    ) / np.sqrt(27)
    gap = (w[:, 5] == 0) & (w[:, 6] == 0)
    price = (cuts.astype(float) ** 2).sum(axis=1)
    floor = gap & (price == 12)
    assert price.min() == 12 and floor.sum() == 16
    for left in (w[floor, :5], w[floor, 7:]):
        assert all(
            ((left == label).sum(axis=1) == n).all()
            for label, n in [(1, 3), (4, 1), (5, 1)]
        )
    assert (cuts[floor, 4:7] == 0).all()
    return v, price, gap, floor


def analyse(x):
    z = x.reshape(-1, 6)
    gram = z.conj().T @ z
    eig = np.linalg.eigvalsh(gram)
    out = dict(extremes=[float(eig[0]), float(eig[-1])])
    for i, name in enumerate(("N", "P")):
        b = gram[3 * i : 3 * i + 3, 3 * i : 3 * i + 3]
        out[name] = {k: float((a @ b @ a).real) for k, a in m.ARMS.items()}
    return out


def tomography(x):
    # One binary outcome. Establish the form on six launch columns.
    basis = np.eye(6)
    probes = [*basis]
    for i, j in combinations(range(6), 2):
        probes.extend((basis[i] + z * basis[j]) / np.sqrt(2) for z in (1, 1j))
    p = (abs(x @ np.array(probes).T) ** 2).sum(0)
    return np.rint(p * 10**12).astype(int).tolist()


def certify(bank, threshold):
    if len(bank) != 36 or not all(type(x) is int and 0 <= x <= 10**12 for x in bank):
        raise ValueError("Invalid frequencies")
    mtx = sp.diag(*[2 * x for x in bank[:6]])
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        b = bank[i] + bank[j]
        mtx[i, j] = 2 * bank[6 + 2 * k] - b + sp.I * (b - 2 * bank[7 + 2 * k])
        mtx[j, i] = sp.conjugate(mtx[i, j])
    residual = mtx - 2 * threshold * sp.eye(6)
    for j in range(1, 7):
        if residual[:j, :j].det(method="domain-ge") <= 0:
            raise ValueError("No uniform lower bound")
    return np.array(mtx, complex) / (2 * 10**12)


def matrices(z):
    return dict(real=z.real.tolist(), imag=z.imag.tolist())


def decode(x):
    return np.array(x["real"]) + 1j * np.array(x["imag"])


def stops(mounted, control, counts):
    chart = m.route(N, mounted)
    layers = chart["layers"]
    assert layers == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    data, spaces, ids = m.sector(N)
    w, _, _, cuts = data
    v, price, gap, floor = setup(data, spaces, ids)
    launch = v.copy().reshape(-1, 6)
    support = np.flatnonzero((abs(launch) ** 2).sum(1))
    swaps, d = projection()
    transforms = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    raw = data if control != "no_field" else (*data[:3], np.zeros_like(cuts))
    gates = [m.gate(k, raw, transforms) for k in range(N - 1)]
    phase = np.exp(-1j * price * (0 if control == "no_field" else 1 / 108))[
        :, None, None
    ]
    for t in range(1, max(counts) + 1):
        v *= phase
        for k in layers[(t - 1) % 4]:
            if control == "blocked" and k in (4, 6):
                continue
            gates[k](v)
        if t in counts:
            flat = v.reshape(-1, 6)
            np.testing.assert_allclose(
                flat.conj().T @ flat, np.eye(6), rtol=0, atol=1e-12
            )
            yield t, w, v, gap, floor, d, launch[support].conj().T @ flat[support]


def run(mounted=False, control="release", counts=(4, 8, 10, 11, 12, 16, 20)):
    results = []
    for t, _, v, gap, floor, d, recovered in stops(mounted, control, counts):
        x = np.einsum("nak,a->nk", v[floor], d)
        results.append(
            dict(
                count=t,
                gap=analyse(v[gap]),
                at_floor=analyse(v[floor]),
                both=analyse(x),
            )
        )
        if control == "release":
            if t % 4 == 0:
                results[-1].update(
                    return_block=matrices(recovered),
                    fragment_block=matrices(x),
                )
            if t in (12, 20):
                cutoff = {12: 170000, 20: 37000000}[t]
                bank = tomography(x)
                gram = certify(bank, cutoff)
                np.testing.assert_allclose(gram, x.conj().T @ x, atol=1.5e-12, rtol=0)
                results[-1].update(trillionths=bank, certified_above_trillionths=cutoff)
        if control == "no_field":
            results[-1].update(fragment_block=matrices(x))
        if t < 11 or control == "blocked":
            assert not np.any(v[gap])
    return results


def kernels(rows):
    a = [np.eye(6)]
    b = [np.zeros((16, 6))]
    ks = []
    ls = []
    summary = []
    for row in rows:
        if "return_block" not in row:
            continue
        a.append(decode(row["return_block"]))
        b.append(decode(row["fragment_block"]))
        n = len(a) - 1
        k = a[n] - sum(t @ a[n - j] for j, t in enumerate(ks, 1))
        outgoing = b[n] - sum(t @ a[n - j] for j, t in enumerate(ls, 1))
        ks.append(k)
        ls.append(outgoing)
        reset = np.linalg.matrix_power(a[1], n)
        summary.append(
            dict(
                sweep=n,
                return_kernel_norm=float(np.linalg.norm(k, 2)),
                outgoing_kernel_norm=float(np.linalg.norm(outgoing, 2)),
                memoryless_error=float(np.linalg.norm(a[n] - reset, 2)),
                returned=analyse(a[n]),
                reset=analyse(reset),
            )
        )
    return summary


def read(mounted=False):
    chart, _ = m.source(mounted)
    result = run(mounted)
    assert result[2]["count"] == 10 and result[3]["count"] == 11
    assert result[3]["both"]["extremes"][0] > 0
    comparison = run(False, "no_field", (12, 20))
    shifts = []
    for row in comparison:
        y = decode(row["fragment_block"])
        match = next(r for r in result if r["count"] == row["count"])
        x = decode(match["fragment_block"])
        diff = y.conj().T @ y - x.conj().T @ x
        shifts.append(
            dict(count=row["count"], spectrum=np.linalg.eigvalsh(diff).tolist())
        )
    return dict(
        price_removal=shifts,
        manifest=chart["manifest_sha256"],
        **m.route(N, mounted),
        release=result,
        memory=kernels(result),
        no_field=comparison,
        blocked=run(False, "blocked", (12, 20)),
    )


if __name__ == "__main__":
    cli(read, __file__)
