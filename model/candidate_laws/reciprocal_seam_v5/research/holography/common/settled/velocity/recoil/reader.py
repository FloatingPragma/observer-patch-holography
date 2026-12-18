"""Use occupations and changes of electric readings, with the detector settings fixed."""

import json
from math import pi, sqrt

import numpy as np

from . import experiment as e

# Absolute probability allowance for grouped sampling, rounding, and the
# finite filter remainder on the constant-price runs. See SPECTRUM.md.
EPS = sqrt(16/e.TRIALS)+2e-10
LEAK = 1.2e-9


def rates(table, n):
    counts = np.asarray(table)
    if counts.shape != (e.STOPS, n) or not np.issubdtype(counts.dtype, np.integer):
        raise ValueError("Check every terminal count")
    if np.any((counts < 0) | (counts > e.TRIALS)):
        raise ValueError("Question outside its trials")
    return counts/e.TRIALS


def lag(series, error=EPS+LEAK):
    """Estimate cos(L times gap) from the first five stops at one detector."""
    d = np.diff(series[:5])
    j = 1+np.argmax(abs(d[1:3]))
    den = abs(d[j])-2*error
    if den <= 0:
        raise ValueError("No resolved beat")
    x = (d[j+1]+d[j-1])/(2*d[j])
    dx = 2*error*(1+abs(x))/den
    if abs(x)+dx >= 1:
        raise ValueError("Unresolved frequency branch")
    return x, dx


def gap(pair, n):
    x, dx = pair
    return np.arccos([x+dx, x, x-dx])/(n*n//6)


def hold(y, pair, error):
    """Test the later stops and all receivers without refitting."""
    x, dx = pair
    d = np.diff(y, axis=0)
    residual = d[2:]+d[:-2]-2*x*d[1:-1]
    bound = 4*error*(1+abs(x))+2*dx*(abs(d[1:-1])+2*error)
    return float(np.max(abs(residual)/bound))


def harmonic(p, pair):
    """Recover the spatial wave number from the first three position tables."""
    n = p.shape[1]
    a, b = np.diff(p[:3], axis=0)
    x, dx = pair
    w = a*a+b*b-2*x*a*b
    r = 2*(EPS+LEAK)
    err = 2*r*(abs(a)+abs(b)+r)*(1+abs(x))+2*dx*(abs(a)+r)*(abs(b)+r)
    # A sine of unknown phase has this invariant proportional to
    # squared amplitude. Compare *all* signed spatial harmonics.
    cos = np.cos(np.pi*np.outer(np.arange(1, n), 2*np.arange(n)+1)/n)
    mode = np.argmax(cos @ w)
    contrast = cos[mode]-cos
    diff = contrast @ w-abs(contrast) @ err
    if np.min(np.delete(diff, mode)) <= 0:
        raise ValueError("Several spatial harmonics remain tied")
    return int(mode+1), float(2*(cos[mode] @ w)/np.sum(w))


def check_panels(p, panels):
    """Predict all Q and electric questions without using their values."""
    n = p.shape[1]
    q = rates(panels["Q"], n-1)
    if np.max(abs(p[:, 1:]+p[:, :-1]-q)) > 3*EPS:
        raise ValueError("Contact comparison failed")
    if "E" in panels:
        field = rates(panels["E"], n-1)
        tails = np.cumsum(p[:, :0:-1], axis=1)[:, ::-1]
        if np.any(abs(tails-field) > EPS*np.arange(n, 1, -1)):
            raise ValueError("Changed field comparisons failed")


def read(shot):
    tables = shot["readings"]
    n = len(tables["P"][0])
    p = rates(tables["P"], n)
    pair = lag(p[:, 0])
    omega = gap(pair, n)
    mode, strength = harmonic(p, pair)
    check_panels(p, tables)
    held = {}
    for key, data in tables.items():
        multiplicity = {"P": 1, "Q": 2, "E": n-1}[key]
        y = rates(data, n if key == "P" else n-1)
        held[key] = hold(y, pair, EPS+multiplicity*LEAK)
        if held[key] > 1:
            raise ValueError("Single frequency fails the held "+key+" questions")
    # The first contact sees either of the first two positions.
    other = gap(lag(rates(tables["Q"], n-1)[:, 0], EPS+2*LEAK), n)
    if omega[2] < other[0] or other[2] < omega[0]:
        raise ValueError("Two clocks disagree")
    k = pi*mode/n
    return dict(mode=mode, contrast=strength, gap=omega, Q=other, held=held,
                coefficient=k*k/(2*omega[::-1]))


def speeds(row):
    t = np.asarray(row["services"])
    results = {}
    for key, data in row["panels"].items():
        clock = t*row["period"] if key == "P" else t
        count = np.asarray(data["moment"])
        y = count/e.SPEED
        c = clock-clock.mean()
        slope = c/(c @ c)
        n = len(data["last"])
        # The Q estimate uses signed endpoint sums. Take the inverse of
        # the sharp response as measured in the velocity experiment.
        b = e.line.v.calibrations(n)[key][1]
        w = b @ np.arange(n)
        assert count[-1] == data["last"] @ w
        radius = sqrt(16/e.SPEED)*np.linalg.norm(w)
        rounding = 2e-10*np.sum(abs(w))
        results[key] = (float(y[-1]), float(slope @ y),
                        float(radius+rounding),
                        float(radius*np.linalg.norm(slope)+rounding*np.sum(abs(slope))))
    return results


def compare_meters(shot, period):
    """Interference relative to a parked copy and calibrated exchange action."""
    counts = np.asarray(shot["reference"])
    if counts.shape != (2+e.STOPS, 3) or counts.min() < 0 or np.any(counts.sum(axis=1) != e.TRIALS):
        raise ValueError("Keep both arms and every other outcome")
    signs = np.asarray(shot["signs"])
    n = signs.shape[1]+1
    if signs.shape != (4, n-1) or signs.min() < 0 or signs.max() > e.TRIALS:
        raise ValueError("Check sign counts")
    contrast = (counts[:, 1]-counts[:, 0])/e.TRIALS
    err = 2*EPS+LEAK
    pair = lag(contrast[2:], err)
    if hold(contrast[2:], pair, err) > 1:
        raise ValueError("Held recombinations disagree")
    # Sum all independent Bernoulli signs before forming the difference.
    # A matched group has sum of probabilities at most 1/4 per lottery.
    length = n-1
    sd2 = period/2+2*length*2e-10
    noise = sqrt(64*sd2/e.TRIALS)+32/e.TRIALS+4e-10*length
    work = []
    for m in (1, 2):
        k = pi*m/n
        z = np.cos(k)
        plus, minus = signs[2*m-2:2*m].sum(axis=1)/e.TRIALS
        d = 2*n*(minus-plus+np.array([-noise, 0, noise]))
        if d[0] <= 0 or d[2] >= z or d[0] <= z/2:
            raise ValueError("Price does not resolve the lower branch")
        # Use the cosine at each selected wave number only. No temporal estimate enters.
        phase = np.arcsin(z/d[::-1]-1)
        action = (pi/2)*(1-np.sqrt(z*d[::-1]))
        work.append(dict(phase=phase, action=action, coefficient=k*k/(2*phase[::-1])))
    return dict(static=contrast[:2], frequency=gap(pair, n), work=work)


def report():
    doc = json.loads(e.OUTPUT.read_bytes())
    for name, row in doc["velocity"].items():
        print(name, speeds(row))
    for name, shot in doc["shots"].items():
        try:
            result = read(shot)
        except ValueError as exc:
            print(name, exc)
            continue
        print(name, result["mode"], result["gap"], result["coefficient"],
              max(result["held"].values()))
    for key, shot in json.loads((e.HERE / "meters.json").read_bytes())["shots"].items():
        print(key, compare_meters(shot, doc["shots"][key]["period"]))


if __name__ == "__main__":
    report()
