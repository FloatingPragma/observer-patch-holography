"""A local contrast that excludes every exact stationary price increase."""

from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import eye, kron
from . import rim_price as rim, slot_floor as sf, steady_floor as floor

s = sf.s
UNIT = 10**12
PICKS = {"N": 5114, "P": 3535}


def chart(side):
    g, Q = sf.complementary(side)
    if side == "P":
        w = g.data[0].copy()
        w[w == 0] = 4
        _, ix = np.unique(w, axis=0, return_inverse=True)
        Q = kron(eye(840, format="csr")[ix.ravel()], eye(5), format="csr") / np.sqrt(3)
    return g, Q


def selected(g, slots, side):
    """Reconstruct a single high column of the existing real symmetric proposal."""
    d = s.drift(0.5 * g.y)
    r = g.layer(range(0, 9, 2), 0.5) @ d
    mid = d @ g.layer(range(1, 9, 2)) @ d
    i = PICKS[side]
    if side == "N":
        minus, plus = s.Guide().reflection()
        slots = slots @ plus
        i -= minus.shape[1]
    b = (r.T @ slots).tocsr()
    n = b.shape[1]
    h = np.empty((n, n), order="F")
    for j in range(0, n, 96):
        v = (b.T @ (mid @ b[:, j : j + 96])).toarray()
        h[:, j : j + 96] = v.real + 0.271 * v.imag
    y = eigh(h, subset_by_index=[i, i], overwrite_a=True, check_finite=False)[1]
    return g.undo(b.conj() @ y).ravel()


def check_mode(g, x):
    """Bound distance to an actual high eigenline using the nearest phase."""
    x = x / np.linalg.norm(x)
    y = x
    price = 0
    for layer in s.LAYERS:
        price += np.vdot(y, g.generator(layer) @ y).real
        y = g.layer(layer) @ y
    z = np.vdot(x, y)
    assert np.linalg.norm(y - z * x / abs(z)) < 9e-12
    return round(UNIT * price)


def contrast(g, columns, label=0):
    """One question on the low copy then swap sign against a high copy."""
    readings = []
    cols = columns.reshape(-1, 3).copy()
    assert np.linalg.norm(cols.conj().T @ cols - np.eye(3)) < 1e-9
    vacant = g.data[0] == label
    for layer in s.LAYERS:
        a = cols.reshape(-1, 5, 3)
        c = np.einsum("lm,lba,lb->ma", vacant, a[:, :, :2].conj(), a[:, :, 2])
        passed = vacant.T @ (abs(a[:, :, :2]) ** 2).sum(1)
        rates = (passed[:, :, None] + abs(c[:, :, None]) ** 2 * np.array([1, -1])) / 2
        readings.append(np.rint(UNIT * rates).astype(int).tolist())
        cols = g.layer(layer) @ cols
    return readings


def header():
    raw = Path(rim.__file__).with_suffix(".json").read_bytes()
    assert json.loads(raw)["source"] == rim.source()
    return dict(source=sha256(raw).hexdigest(), unit=UNIT)


def panel(side, columns):
    g, slots = chart(side)
    top = selected(g, slots, side)
    price = check_mode(g, top)
    counts = contrast(g, np.column_stack((columns.reshape(-1, 2), top)))
    return dict(high=price, rates=counts)


def neutral_charge():
    """Symmetric N control. In the reduced basis 4 includes U and vacancy."""
    g = s.Guide()
    d = s.drift(0.5 * g.y)
    r = g.layer(range(0, 9, 2), 0.5) @ d
    mid = d @ g.layer(range(1, 9, 2)) @ d
    b = (r.T @ next(g.reflection())).tocsr()
    v = (b.T @ (mid @ b)).toarray()
    h = v.real + 0.271 * v.imag
    del v
    y = eigh(h, subset_by_index=[1338, 1338], overwrite_a=True, check_finite=False)[1]
    x = g.undo(b.conj() @ y).ravel()
    data, low = s.source()
    assert np.array_equal(data[0], g.data[0])
    return dict(high=check_mode(g, x), rates=contrast(g, np.column_stack([low, x]), 4))


def read():
    n = panel("N", sf.c.mobile.lift()[1])
    keep = sf.c.basis()[-1][:2]
    p = panel("P", sf.c.lift(np.column_stack([v for _, _, v in keep]))[1])
    return dict(**header(), N=n, P=p, N_charge=neutral_charge())


def ceiling(p, ratio, side, uniform):
    count = {
        ("N", True): 6300,
        ("P", True): 4200,
        ("N", False): 6300,
        ("P", False): 8400,
    }
    assert len(p) == len(ratio) == count[side, uniform]
    assert np.max(ratio) < 0.01
    # Outward ceiling in hundredths, using each line's own residual.
    return int(np.ceil(100 * np.max(p + 80 * ratio + 1e-8)))


def ceilings():
    """Independent slow replay of all four upper bounds."""
    _, _, p, e, gap = floor.full()
    n = ceiling(p, (e + 1.1e-10) / gap, "N", True)
    p, _, _, _, ratio, _ = sf.c.basis()
    out = {"N": [n], "P": [ceiling(p, ratio, "P", True)]}
    for side in "NP":
        p, e, gap = sf.calculate(side)
        out[side].append(ceiling(p, (e + 1.1e-10) / gap, side, False))
    return out


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--spectra", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    target = Path(__file__).with_suffix(".json")
    result = read()
    if args.write:
        assert args.spectra
        target.write_text(json.dumps(dict(**result, caps=ceilings()), indent=2) + "\n")
    ref = json.loads(target.read_bytes())
    caps = ref.pop("caps")
    assert max(caps["N"]) < 1330 and max(caps["P"]) < 1279
    s.replay("N", "P", "N_charge")(result, ref)
    if args.spectra and not args.write:
        for side, entries in ceilings().items():
            assert max(entries) < (1330 if side == "N" else 1279)
    print("One-holder vacancy comparisons verified.")
