"""Infer the mode density and compare conditional and released spectral distributions."""

from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
TEMP = [0.04, 0.06, 0.08, 0.1]
GRID = 0.0001
FREQ = np.arange(0, 1.15, GRID)
WIDTH = [0.016, 0.022]


def optimum(d):
    return brentq(lambda x: d * (1 - np.exp(-x)) - x, 0.001, 5.0)


def thermal(t):
    x = FREQ / t
    return np.divide(x, np.expm1(x), out=np.ones_like(x), where=x > 0)


def band(x, left, right):
    return float(x[round(left / GRID) : round(right / GRID)].sum() * GRID)


def peak(density, t):
    return float(FREQ[(thermal(t) * density).argmax()] / t)


def bandcheck(data, width=0.016):
    # Integrate the broadened count over the bands exactly in angular frequency.
    t = np.mean(data["faces_return"], axis=0)
    n = np.arange(1, len(t))
    tail = (
        4
        / np.pi
        * data["faces"]
        * np.exp(-0.5 * (width * n[-1]) ** 2)
        / (width * n[-1]) ** 2
    )
    assert tail < 1e-4

    def bounds(a, b):
        S = (b - a) / np.pi * t[0] + np.sum(
            t[1:]
            * np.exp(-0.5 * (width * n) ** 2)
            * 2
            / np.pi
            * (np.sin(n * b) - np.sin(n * a))
            / n
        )
        # For each band, Pr[(estimate-trace)^2 > 100 * trace] <= 1/200.
        lo = S - 0.0001
        hi = S + 0.0001
        lower = lo + 50 - 10 * np.sqrt(lo + 25)
        upper = hi + 50 + 10 * np.sqrt(hi + 25)
        return [S, lower, upper]

    s = bounds(0.04, 0.08)
    q = bounds(0.08, 0.16)
    return dict(
        sigma=width,
        tail=tail,
        lower_band=s,
        upper_band=q,
        ratio=q[0] / s[0],
        simultaneous_99=[q[1] / s[2], q[2] / s[1]],
    )


def main():
    raw = (HERE / "level8.json").read_bytes()
    data = json.loads(raw)
    n = np.arange(data["ticks"] + 1)
    # Positive-frequency counting measure. Gaussian response of fixed width.
    detector = np.cos(np.outer(n, FREQ)) * 2 / np.pi
    detector[0] *= 0.5
    template = FREQ <= np.pi / 3
    controls = np.array([FREQ * template, FREQ**2 * template])
    impulse = np.vstack(
        [
            np.array(data["faces_return"]),
            data["electric"],
            controls @ (np.pi / 2 * GRID * detector.T),
        ]
    )
    impulse[-2:, 0] *= 2
    result = dict(
        primary_bands=bandcheck(data),
        record_sha256=sha256(raw).hexdigest(),
        continuum_x={str(d): optimum(d) for d in [2, 3]},
        resolutions=[],
    )
    for width in WIDTH:
        obs = (impulse * np.exp(-0.5 * (width * n) ** 2)) @ detector
        density = obs[:4].mean(axis=0)
        raw_energy = obs[4]
        out = dict(sigma=width, bands=[], peaks=[])
        for low in [0.04, 0.08, 0.16, 0.32]:
            # N(2w,4w)/N(w,2w) gives 2**d on the continuum comparison.
            def doubled(x):
                return band(x, 2 * low, 4 * low) / band(x, low, 2 * low)

            if low <= 0.16:
                out["bands"].append(
                    dict(
                        low=low,
                        ratio=doubled(density),
                        dimension=float(np.log2(doubled(density))),
                        probe_ratios=[doubled(x) for x in obs[:4]],
                        controls=[doubled(x) for x in obs[-2:]],
                    )
                )
        for t in TEMP:
            out["peaks"].append(
                dict(
                    tau=t,
                    x=peak(density, t),
                    probes=[peak(x, t) for x in obs[:4]],
                    controls=[peak(x, t) for x in obs[-2:]],
                )
            )
        # All electric bands are at least 0.16 radians/write from the static line.
        bands = [
            (0.16, 0.24),
            (0.24, 0.32),
            (0.32, 0.48),
            (0.48, 0.64),
            (0.64, 0.80),
            (0.80, 0.96),
        ]

        def weights(y):
            return np.array([band(y, a, b) / band(density, a, b) for a, b in bands])

        power = weights(raw_energy)
        out["raw"] = dict(
            bands=bands,
            per_mode=power.tolist(),
            relative_to_first=(power / power[0]).tolist(),
            largest_over_smallest=float(power.max() / power.min()),
            max_frequency=float(0.16 + GRID * raw_energy[1600:].argmax()),
        )
        out["thermal_relative"] = []
        for t in TEMP:
            norm = weights(density * thermal(t))
            out["thermal_relative"].append((norm / norm[0]).tolist())
        result["resolutions"].append(out)
        print(out)
    assert result["primary_bands"]["simultaneous_99"][1] < min(
        r["bands"][0]["controls"][1] for r in result["resolutions"]
    )
    assert all(
        r["peaks"][j]["x"] < 2.1 < r["peaks"][j]["controls"][1]
        for r in result["resolutions"]
        for j in range(len(TEMP))
    )
    (HERE / "modes.json").write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
