"""Two electric exposure conventions on the same ten-bond exchange clock."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
STEP = 1 / 8
LINKS = np.arange(10)


def predict(cut, bias, rate):
    n = np.arange(-cut, cut + 1)
    w, r = np.divmod(n[:, None], 10)
    m = w + (LINKS < r)
    electric = np.sum((3 * m - bias) ** 2, axis=1) / 18
    hop = np.eye(len(n), k=1) * -0.5
    e, v = np.linalg.eigh(np.diag(rate * electric) + hop + hop.T)
    p = v[:, 0] ** 2
    width = np.sqrt(p @ (n - p @ n) ** 2)
    gaps = e[1:] - e[0]
    matrix = v[:, 1:].T @ (v[:, :1] * m)
    u = np.arange(STEP / 2, 64, STEP)
    grid = STEP * np.exp(-0.2 * u) @ np.sin(np.outer(u, gaps))

    def reduction(weights):
        # Differentiate the writer price in the same convention as the
        # unperturbed energy. B's price unit cancels against the parked arm.
        return 2 * rate * (matrix.T * weights) @ matrix

    return width, gaps[0], reduction(1 / gaps), reduction(grid)


def compare():
    origin = HERE / "records.json"
    source = json.loads(origin.read_bytes())
    manifest = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    assert (
        sha256(manifest.read_bytes()).hexdigest()
        == MANIFEST
        == source["manifest_sha256"]
    )
    waves = np.exp(2j * np.pi * np.outer(np.arange(6), LINKS) / 10) / np.sqrt(10)
    prefixes = (LINKS < np.array(source["arms"])[:, None]).astype(float)
    results = []
    for rate in (1, 0.5):
        for b in (0, 1):
            values = predict(56, b, rate)
            for cut, sign in ((32, 1), (56, -1)):
                alt = predict(cut, sign * b, rate)
                for x, y in zip(values, alt, strict=True):
                    if sign == -1 and np.ndim(y) == 2:
                        y = y[::-1, ::-1]
                    np.testing.assert_allclose(x, y, atol=1e-10, rtol=0)
            width, first, static, grid = values
            row = dict(
                electric_rate=rate,
                bias=b,
                rms_hops=round(float(width), 9),
                first_gap=round(float(first), 9),
                width_bin=int(
                    np.flatnonzero(2 * width * np.sin(np.pi * np.arange(6) / 10) >= 1)[
                        0
                    ]
                ),
            )
            for key, mat in (("static", static), ("midpoint", grid)):
                trace = np.diag(waves.conj() @ mat @ waves.T).real
                assert np.all(np.diff(trace) < 0)
                row[key + "_reduction"] = trace.round(9).tolist()
                row[key + "_half_bin"] = int(np.flatnonzero(2 * trace <= trace[0])[0])
                assert row[key + "_half_bin"] == row["width_bin"]
            if rate == 1:
                # Compare against the primary signed records, including both held routes.
                gain = {}
                for h in source["histories"]:
                    if (h["bias"], h["step"], h["cut"]) != (b, STEP, 32):
                        continue
                    d = h["denominator"]
                    gain[d] = (
                        d
                        * (np.array(h["zero_drive"]) - h["with_write"])
                        / source["scale"]
                    )
                observed = 2 * gain[4000] - gain[2000]
                expected = prefixes @ (np.eye(10) - grid).T
                # A prefix sums several columns. The 3e-6 single-column
                # residual reported in the spatial comparison does not
                # bound a whole prefix at the same tolerance.
                residual = abs(observed - expected)
                assert np.all(residual < 3e-6 * prefixes.sum(axis=1)[:, None])
                row["maximum_prefix_error"] = round(float(residual.max()), 9)
            results.append(row)
    return dict(
        manifest_sha256=MANIFEST,
        records_sha256=sha256(origin.read_bytes()).hexdigest(),
        cut=56,
        duration=64,
        step=STEP,
        inverse_rise=0.2,
        predictions=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(compare(), indent=2))
