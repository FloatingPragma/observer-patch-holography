"""Two unrenewed colour markers. Compare the crossed phase and their release."""

from itertools import product
from pathlib import Path
import argparse
import json
import numpy as np

from ..clock_pair.shield import drive
from ..release.mesh import C, K, U, grid, window, propagate

HERE = Path(__file__).resolve().parent
TIMES = (392, 512, 640)
DISTANCES = drive.RADII
H = 0.5  # projection of a red hop along the separation
G = 4**4 * np.pi * K**2 / (32 * C)  # two dual projections of 1/2


def meshes():
    sides = (1536, 2048, 3072, 4096)
    ind = np.fft.ifftshift(np.arange(-768, 768))
    potentials, kernels = [], []
    for n in sides:
        E, B = grid(n)
        potentials.append(E[np.ix_(ind, ind)])
        kernels.append(B[np.ix_(ind, ind)])
        del E, B

    def extrapolate(arrays, powers):
        scale = 2048 / np.array(sides[-len(powers) :], float)
        weights = np.linalg.solve(
            scale ** np.array(powers)[:, None], np.eye(len(powers))[0]
        )
        return sum(w * z for w, z in zip(weights, arrays[-len(powers) :], strict=True))

    E = extrapolate(potentials, [0, 2, 6])
    return [(E, kernels[1])] + [
        (E, extrapolate(kernels, [0, 1, 3, 5][:k])) for k in (2, 3, 4)
    ]


def envelope(t, T):
    return window(t / 120) * window((T - t) / 120)


def slots(T):
    t = np.arange(T + 1)
    f = envelope(t, T)
    early, late = np.triu_indices(T + 1, k=1)
    norm = f @ f
    return early, late, f[early] * f[late] / norm


def weight(R, T):
    t = np.arange(T + 1)
    f = envelope(t, T)
    return (f @ envelope(t + R / C, T)) / (f @ f)


def response(z, angle, t, s, weights, F):
    # Signed swaps at both ends. The two local order coherences each
    # contribute -1/sqrt(2). The phase contains the vertex factors 1/2 twice.
    u, v = angle
    x, y = 16 * z[:, t - s]
    terms = weights * np.sin(y) * F**2 / 8
    main = (terms * np.sinh(x) * np.cos(2 * s * u) * np.cos(2 * t * v)).sum()
    detuning = (terms * np.cosh(x) * np.sin(2 * s * u) * np.sin(2 * t * v)).sum()
    return main, detuning


def channels(r, T, X, F, D, timing):
    s, t, w = timing
    raw = np.zeros((2, 2, 2, 2))
    work = F / (2 * np.sqrt(2))
    prediction = np.zeros((2, 2))
    for i, j in product(range(2), repeat=2):
        q = drive.orders(i) @ X @ drive.orders(j).T
        angle = q[1, 0], q[0, 1]
        z = D[:, :, 1 + j - i]
        raw[0, i, j] = response(z, angle, t, s, w, F)
        raw[1, i, j] = response(z, angle[::-1], t, s, w, F)
        R = r + j - i
        prediction[i, j] = G * work**2 * weight(R, T) / R
    ab, ba = raw.sum(axis=-1)
    phase = ab + ba

    # The red marker in each contact acts as a choice of insertion.
    # Local velocity sees both source positions with probability 1/2.
    def motion(earlier, later):
        return H / 2 * np.array([np.diff(later.sum(1))[0], np.diff(earlier.sum(0))[0]])

    direct = motion(ab, ba)
    predicted = motion(prediction / 2, prediction / 2)
    price = motion(phase / 2, phase / 2)
    front = motion(*raw[:, :, :, 0])
    return dict(
        range=int(r),
        mixed_phase=phase.tolist(),
        arrival_prediction=prediction.tolist(),
        earlier_at_A=ab.tolist(),
        earlier_at_B=ba.tolist(),
        work=work,
        velocities=direct.tolist(),
        reciprocal_part=price.tolist(),
        from_free_wave=predicted.tolist(),
        even_only=front.tolist(),
        ratio_to_price=float(direct[0] / price[0]),
        ratio_to_wave=float(direct[0] / predicted[0]),
        axial_sum=float(direct.sum()),
        crossed_wires=[float(direct[0]), float(-direct[1])],
    )


def simulate(mesh):
    E, kernel = mesh
    _, X = drive.prices(E)
    pos = (DISTANCES[:, None] + [-1, 0, 1]).reshape(-1, 1) * U[1]
    F, _, dy = propagate(kernel, pos, max(TIMES), single=True)
    D = dy[:, :, :, 0, 0].reshape((2, max(TIMES) + 1, len(X), 3))
    out = {}
    for T in TIMES:
        timing = slots(T)
        out[str(T)] = [
            channels(r, T, x, F, D[:, :, k], timing)
            for k, (r, x) in enumerate(zip(DISTANCES, X, strict=True))
        ]
    return out


def run():
    a, b, c, d = meshes()
    return dict(
        coefficient=G,
        covariance_2048=simulate(a),
        two=simulate(b),
        three=simulate(c),
        extrapolated=simulate(d),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    result = run()
    if p.parse_args().verify:
        drive.check(result, json.loads((HERE / "action.json").read_text()))
        print("Verified crossed phases and both unrenewed marker velocities.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
