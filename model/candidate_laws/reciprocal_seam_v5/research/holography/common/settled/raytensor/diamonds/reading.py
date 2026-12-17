"""Read the clock from empty intervals. Open the other observers' records only for scoring."""

import json
from math import sqrt

import numpy as np

from . import experiment as e
from ..coincidence import forecast, reader

WIDTH = sqrt(32 / (2 * e.N)) + 1e-12


def intensities(counts):
    if np.shape(counts)[-1] != 3:
        raise ValueError("Supply both service windows and the copied control")
    box = np.asarray(counts)[..., None, :] / e.N + WIDTH * np.array([1, 0, -1])[:, None]
    if not np.all((box > 0) & (box < 1)):
        raise ValueError("No resolved empty fraction")
    return -np.log(box.swapaxes(-1, -2))


def solve(target):
    """Invert the ratio of the two empty exponents. The exposure and gate cancel."""
    def ratio(u):
        return e.content(u, 2) / e.content(u, 1)

    lo, hi = 0.1, 1.3
    if not ratio(hi) <= target <= ratio(lo):
        raise ValueError("Two durations incompatible with the calibration range")
    for _ in range(48):
        m = (lo + hi) / 2
        if ratio(m) > target:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2


def decode(counts):
    """No detector marks, position, source setting or reference clock rate as inputs."""
    first, second, _ = intensities(counts)
    u = np.array([solve(k) for k in 16 * second[::-1] / first]) + np.array([-1e-11, 0, 1e-11])
    factor = 2*np.sqrt(first / (512*np.array([e.content(x, 1) for x in u[::-1]])))
    return u, factor


def relative(rows, blank):
    return np.sqrt(intensities(rows) / intensities(blank)[..., ::-1])


def difference(box):
    return box[1] - box[0, ..., ::-1]


def contains(left, right):
    return np.all((left[..., 0] <= right[..., 2]) & (left[..., 2] >= right[..., 0]))


def data():
    report = json.loads(e.OUTPUT.read_bytes())
    assert report["trials"] == e.N
    return np.asarray(report["empty"]).reshape(-1, 2, 3)


def matched(counts):
    # The five shuffles leave the single marginals fair at all settings.
    blank = counts[55:60]
    ratios = np.array([relative(row, blank[i % 5]) for i, row in enumerate(counts[:55])])
    return ratios.reshape(11, 5, 2, 3, 3)


def compare():
    ratios = matched(data()).reshape(55, 2, 3, 3)
    other = forecast.load("centred.json")
    assert other["reference"] == json.loads(e.OUTPUT.read_bytes())["reference"]
    scores = []
    for i, box in enumerate(ratios):
        k, j = divmod(i, 5)
        s2 = 1 - reader.APERTURES[j] @ reader.APERTURES[j]
        for arm, setting in enumerate(other["sharp"][k][j]):
            angle = 2 * forecast.aperture(setting, s2, "angle")
            elapsed = forecast.costbox(setting["clock"]["pairs"])
            clock = 4 * elapsed**2 / s2
            scores.append([contains(box[arm, :2], a) for a in (angle, clock)])
    return np.asarray(scores)


def projection(row, s):
    """Only for the source fit, use complementary drives to remove the common proposal rate."""
    roots = np.sqrt(intensities(row)[:, 0])
    a, b = roots[1], roots[0, ::-1]
    w = (a - b) / (a + b) / (2 * sqrt(2) * e.beta() * s)
    if np.max(abs(w)) >= 0.001:
        raise ValueError("Check the projection branch")
    return 28 * 36 / float(reader.equal.D)**2 * (2*w / (1 + np.sqrt(1 - 16*w*w)))


def normal(row):
    return sum(projection(row[j], 0.6) for j in (1, 2, 3)) / 0.64


def predict(first_ten):
    if len(first_ten) != 10:
        raise ValueError("Keep the last filter out of the fit")
    values = np.array([normal(row) for row in first_ten])
    decoder, held = reader.panel.decoder()
    t, *spatial = map(float, reader.panel.settings()[-1].normal)
    a = np.array(spatial)
    y = reader.APERTURES[-1]
    v = np.r_[a @ y, y + a * (a @ y) / (1 + t)]
    oblique = [v[i] * v[j] * (1 + (i != j)) for i, j in reader.panel.interval.MONOMIALS]
    weights = np.array([held, oblique]) @ decoder
    result = weights @ values[:, 1]
    width = abs(weights) @ np.max(abs(values - values[:, 1:2]), axis=1)
    return result[:, None] + width[:, None] * np.array([-1, 0, 1])


def displaced(gain):
    """Independent predictions for the squared normal rates at Y, relative to the blank."""
    z = sqrt(2) * e.beta()
    x = gain**2 * 0.4**2 / (36 * 28)
    h = z * sqrt(0.75) * x / (1 + 4*x*x)
    derivative = 5 * h * (1 - 4*x*x) / (1 + 4*x*x)
    mark = 1 + np.array([-2*h, 2*h])
    reduction = 2 * derivative**2 / (0.25 - h*h)
    return mark, mark - reduction


if __name__ == "__main__":
    table = data()
    print("Angle and duration overlaps", compare().sum(axis=0))
    bank = table[:55].reshape(11, 5, 2, 3)
    print("Predicted normal and oblique", predict(bank[:10]))
    print("Held", normal(bank[-1]), projection(bank[-1, -1], sqrt(1 - 3*(7/16)**2)))
    for k, gain in ((60, 7/128), (62, 1)):
        rates = relative(table[k], table[k+1])
        print("Gain", gain, "squared normal rates", displaced(gain))
        print("Mean minus one, ppb", (rates.mean(axis=0)-1)*1e9)
        print("Difference, ppm", difference(rates)*1e6)
