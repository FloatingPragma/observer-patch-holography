"""A one-step input-output constraint with any number of hidden modes."""

import json
import numpy as np
from . import pulse_data

TOL = 1e-9


def largest(x):
    return float(np.max(np.abs(x), initial=0))


def delta(x):
    return x - x[0]


def predict(settings, curl, rates):
    base = delta(rates[:, :, 0::2] + 1j * rates[:, :, 1::2])
    if largest(base[curl == 0]) > TOL:
        raise ValueError("zero response")
    rows = {"repeat": [], "new": [], "zero": [], "no_training": []}
    trained = 0
    one = np.array([len(k) == 1 for k in settings])
    for v in range(curl.shape[1]):
        trials = np.flatnonzero(one & (curl[:, v] != 0))
        if len(trials):
            trained += 1
            first = trials[0]
            f = curl[first, v]
            z = base[first, v]
        for j in range(1, len(settings)):
            x = curl[j, v]
            if x == 0:
                rows["zero"].append(largest(base[j, v]))
            elif not len(trials):
                rows["no_training"].append(largest(base[j, v]))
            elif j != first:

                def response(t):
                    return np.expm1(1j * t * np.array([1 / 9, -1 / 6]))

                guess = z * response(x) / response(f)
                actual = base[j, v]
                rows["repeat" if x == f else "new"].append(
                    [
                        len(settings[j]),
                        largest(guess - actual),
                        largest(z * (x / f) - actual),
                        largest(actual),
                    ]
                )
    out = dict(
        trained=trained,
        zero=len(rows["zero"]),
        zero_max=largest(rows["zero"]),
        no_training=len(rows["no_training"]),
    )
    for name in ("repeat", "new"):
        ans = np.array(rows[name]).reshape(-1, 4)
        for k in (0, 2):
            cut = ans if k == 0 else ans[ans[:, 0] == k]
            out[name + ("_double" if k else "")] = dict(
                count=len(cut),
                max_error=largest(cut[:, 1]),
                linear=largest(cut[:, 2]),
                linear_fails=int((cut[:, 2] > TOL).sum()),
                signal=largest(cut[:, 3]),
            )
    return out


def one(settings, w, opening, rates, c):
    j = w // 3 % 3 - w // 27
    d = delta(j)
    if largest(delta(opening) - d) > TOL:
        raise ValueError("immediate response")
    curl = d @ c.T
    weight = 6 / abs(c).sum(1)
    imag = (2 * rates[:, :, 1] - 3 * rates[:, :, 3]) / 5
    r = (delta(imag) * weight) @ c / 3
    matrix = d @ r.T
    i, j = np.triu_indices(len(d), 1)
    x = d[j] - d[i]
    y = r[j] - r[i]
    norm = (x * x).sum(1)
    work = (x * y).sum(1)
    ys = (y * y).sum(1)
    defect = matrix - matrix.T
    pair = int(work.argmin())

    def witness(k):
        u, v = i[k], j[k]
        active = np.flatnonzero(x[k])
        sd = np.sqrt(2 * 39 / 25) * np.linalg.norm((curl[v] - curl[u]) * weight / 3)
        return dict(
            start=list(settings[u]),
            end=list(settings[v]),
            edges=active.tolist(),
            gain=x[k, active].tolist(),
            response=y[k, active].tolist(),
            work=float(work[k]),
            sd_independent=float(sd),
        )

    a, b = np.unravel_index(np.argmax(np.abs(defect)), defect.shape)
    single = np.flatnonzero((i == 0) & (norm == 1))
    return dict(
        count=len(settings),
        pairs=len(work),
        baseline_neg=int(((i == 0) & (work < -TOL)).sum()),
        negative=int((work < -TOL).sum()),
        worst=witness(pair),
        isolated=[witness(k) for k in single],
        upper_fail=int((work > 4 * norm + TOL).sum()),
        norm_fail=int((ys > 4 * work + TOL).sum()),
        reciprocity=largest(defect),
        asymmetry=[list(settings[a]), list(settings[b])],
        first_error=largest(delta(opening) - d),
        prediction=predict(settings, curl, rates),
    )


def report():
    return {str(m): one(*data) for m, *data in pulse_data.read()}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
