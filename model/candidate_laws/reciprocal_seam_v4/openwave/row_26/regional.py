"""Compare one conserved source with conditional entropy on nested instruments."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from . import first_replies as f

OUT = Path(__file__).with_suffix(".json")
# Three radii in a proposed chart. Integer tickets use six times the flat kernel.
TICKETS = np.array([[0, 0, 6, 0, 0], [0, 9, 12, 9, 0], [10, 16, 18, 16, 10]])
MULT = np.array([2, 3, 3, 3, 2])
COUNT = TICKETS @ MULT
BUDGET = COUNT.max()


def channels(rho):
    """A-origin terminal measurements with no earlier stops on these copies."""
    gate = np.eye(9) - (1 + 1j) * f.st.src.o.patch.a.ODD
    basis = f.sign_basis()

    def meter(pair):
        return np.diag(basis @ pair @ basis.T).real

    region = f.st.src.o.region

    def pair(r, side):
        if side:
            return np.trace(r.reshape(3, 9, 3, 9), axis1=0, axis2=2)
        return np.trace(r.reshape(9, 3, 9, 3), axis1=1, axis2=3)

    hist = [meter(region(rho, 0, 2))]
    for j in range(3):
        a = j % 2
        triple = region(rho, j, 3)
        g = np.kron(np.eye(3), gate) if a else np.kron(gate, np.eye(3))
        hist.append(meter(pair(triple, a)))
        hist.append(meter(pair(g @ triple @ g.conj().T, 1 - a)))
    hist.append(meter(region(rho, 3, 2)))
    return np.array(hist)


def entropy(hist):
    return -np.sum(hist * np.log(np.maximum(hist, 1e-300)), axis=1)


def tickets():
    return TICKETS[:, [0, 1, 1, 2, 2, 3, 3, 4]] * np.array([2, 1, 2, 1, 2, 1, 2, 2])


def read():
    first = json.loads(f.OUT.read_bytes())
    states, _ = f.st.src.inputs()
    hist0 = channels(states["reference"])
    p0 = hist0[0, -3:].sum()
    assert abs(hist0 - np.array([(1 - p0) / 6] * 6 + [p0 / 3] * 3)).max() < 1e-12
    slope = np.log((1 - p0) / (2 * p0))
    gain = slope * (1 + 3 * p0) ** 2 / 24
    lots = tickets()
    ref, u, h = (
        f.price(states[n]).sum() for n in ("reference", "uniform", "second_harmonic")
    )
    fraction = (ref - h) / (u - h)
    assert 0 < fraction < 1

    def rates(key):
        return np.array(first["cases"][key]["blank_tag"]) / first["scale"]

    rows = {}
    states["matched"] = (
        fraction * states["uniform"] + (1 - fraction) * states["second_harmonic"]
    )
    for name, rho in {**states, **f.st.arrivals()}.items():
        hist = channels(rho)
        assert np.max(abs(hist.sum(axis=1) - 1)) < 1e-12 and hist.min() > -1e-12
        signals = (
            (fraction * rates("uniform") + (1 - fraction) * rates("second_harmonic"))
            if name == "matched"
            else rates(name)
        )
        q = f.decode(signals[:3])[0]
        if name == "matched":
            assert abs(f.price(rho).sum() - ref) < 1e-12
        source = TICKETS @ q
        odd = hist[:, -3:].sum(axis=1)
        assert np.max(abs(lots @ odd - source)) < 1e-6
        p = lots @ odd / COUNT
        dh = lots @ (entropy(hist) - entropy(hist0)) / BUDGET
        ds = lots @ (-(hist - hist0) * np.log(hist0)).sum(axis=1) / BUDGET
        prediction = slope * (source - COUNT * p0) / BUDGET
        assert abs(ds - prediction).max() < 1e-8
        via = (
            COUNT
            / BUDGET
            * gain
            * 8
            * (1 / (1 + 3 * source / COUNT) - 1 / (1 + 3 * p0))
        )
        cap = -(2 - 3 * slope) * (p - p0) ** 2 * COUNT / BUDGET
        assert np.max(dh + via - cap) < 1e-8
        rows[name] = dict(
            channels=f.pack(hist),
            source=f.pack(source),
            slope=f.pack(ds),
            from_replies=f.pack(prediction),
            entropy_change=f.pack(dh),
            edge_change=f.pack(via),
            residual=f.pack(dh + via),
        )
    return dict(
        first_sha256=sha256(f.OUT.read_bytes()).hexdigest(),
        chart=first["chart"],
        scale=f.UNIT,
        settings=lots.tolist(),
        budget=int(BUDGET),
        uniform_fraction=f.pack(fraction),
        cases=rows,
        proper_volume=None,
        stress_normalization=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
