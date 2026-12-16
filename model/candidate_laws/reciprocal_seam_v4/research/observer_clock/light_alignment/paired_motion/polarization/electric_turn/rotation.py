"""Rotate the charge by two physical voltage directions set with a neutral probe."""

import json

import numpy as np

from ... import survey
from .. import loop, motion, supply, transport
from . import calibration, echo, pulse

AXIS = np.array([2., -3., 6.])/7
OTHER = np.array([2., 6., -3.])/7
START = np.array([3., 2., 0.])/np.sqrt(13)
CAP = .028
NAMES = ("one", "two", "three", "six", "start", "axes")
IDEAL = np.array([.25, .75, 1., 0., 0., (1-AXIS @ OTHER)/2])
# Count all exchanges, including the other arm for a comparison.
DEPTH = np.array([2, 4, 6, 12, 4, 4])


def bearings():
    side = np.cross(AXIS, START)
    third = np.cross(AXIS, OTHER)
    third /= np.linalg.norm(third)
    return np.array([START, .5*START+np.sqrt(.75)*side,
                     side, .5*side-np.sqrt(.75)*START, third, np.cross(OTHER, third)])


def slope(ports, h, direction):
    k = pulse.PITCH*direction
    return (8*pulse.matrix(ports, h, k/2)-pulse.matrix(ports, h, k))/9


def tune(ports, rng):
    """Stop using calibration data before the charge or the new bearings are queried."""
    zero = transport.hamiltonian(ports.operator(), (0., 0.))
    measured = calibration.measure([slope(ports, zero, a) for a in np.eye(3)], rng)
    g, e = calibration.decode(measured)
    values, basis = np.linalg.eigh(g)
    if values[0] <= np.linalg.norm(e, 2):
        raise ValueError("The blank does not resolve three pulse directions")
    k = (basis/np.sqrt(values)) @ basis.T
    return dict(records=measured, gram=g, radius=e, transform=k)


def bound(ports, cal):
    """Uniform bound over all unit spatial commands, including the uncorrected drive."""
    norm = np.linalg.norm(cal["transform"], 2)
    if norm*np.sin(np.pi/(2*echo.N)) >= 1:
        raise ValueError("An orientation needs a longer exchange")
    eta = np.linalg.norm(cal["radius"], 2)*norm**2
    b = pulse.error(ports)
    common = pulse.PITCH/3*b["first"]*CAP**2/6
    delta = (eta/(1+np.sqrt(1-eta)) +
             norm*((1+np.sqrt(3))*(b["slope"]+calibration.NUMERIC)+common))
    if delta >= .01:
        raise ValueError("Check calibration precision")
    angular = delta*np.sqrt(2/(1+np.sqrt(1-delta**2)))
    target = np.sin(np.pi/(2*echo.N))
    miss = np.max(abs(np.cos(echo.N*np.arcsin(target*(1+np.array([-delta, delta]))))))
    switch = 12*np.sqrt(2)*(2*miss**2+miss**3)
    omitted = 12*np.sqrt(2)*(miss**3+miss**6)
    return dict(eta=eta, amplitude=delta, angular=angular, miss=miss, switch=switch,
                omitted=omitted, width=motion.pad()+DEPTH*(angular+switch+omitted))


def settings(cal, compensate):
    k = cal["transform"]
    targets = bearings()
    applied = targets @ k.T if compensate else targets.copy()
    applied /= np.linalg.norm(applied, axis=1)[:, None]
    nominal = np.linalg.solve(k, applied.T).T
    strengths = np.linalg.norm(nominal, axis=1)
    return applied, strengths, nominal/strengths[:, None]


def forecast(directions):
    """Only real three-dimensional geometry enters this comparison."""
    a, b, c, d, e, f = directions

    def overlap(x, y, z, w):
        return (x @ y)*(z @ w)+np.cross(x, y) @ np.cross(z, w)

    step = np.arccos(np.clip(a @ b, -1., 1.))
    contrasts = [np.cos(j*step) for j in (1, 2, 3, 6)]
    contrasts.extend([overlap(a, b, c, d), overlap(a, c, e, f)])
    return (1-np.array(contrasts))/2


def difference(maps):
    a, b, c, d, e, f = maps
    r = a.conj().T @ b
    s = c.conj().T @ d
    u, v = a.conj().T @ c, e.conj().T @ f
    arms = [np.linalg.matrix_power(r, j)-np.eye(2) for j in (1, 2, 3, 6)]
    arms.extend([r-s, u-v])
    return np.array([calibration.strength(x/2)**2 for x in arms])


def trial(ports, h, cal, limit, compensate, rng):
    applied, expected, directions = settings(cal, compensate)
    prediction = forecast(directions)
    commands = [echo.match(s) for s in expected]
    maps, errors = [], []
    for v, gain, prior in zip(applied, commands, expected, strict=True):
        response = slope(ports, h, v)
        strength = calibration.strength(response)
        errors.append(abs(strength/prior-1))
        z = echo.corrected(gain*strength)
        maps.append(z/abs(z)*response/strength)
    if max(errors) > limit["amplitude"]:
        raise ValueError("Check the neutral transfer bound")
    rates = difference(maps)
    hits = motion.draw(rng, rates)
    observed = hits/motion.COPIES
    if np.any(abs(observed-prediction) > limit["width"]):
        raise ValueError("A held rotation missed its neutral prediction")
    if compensate:
        np.testing.assert_allclose(prediction, IDEAL, rtol=0, atol=1e-13)
    return dict(drive=applied, gains=commands, relative=errors, prediction=prediction,
                rates=rates, hits=hits, observed=observed)


def run():
    data = survey.recover()
    records = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                   contacts=survey.screen_patch.PIN, measurements=NAMES, ideal=IDEAL,
                   shots=motion.COPIES, homes={})
    for i, home in enumerate(data.homes):
        rng = np.random.default_rng([2026120202, home, 4])
        ports = transport.build(data, optical=i == 0)
        cal = tune(ports, rng)
        limit = bound(ports, cal)
        costs = supply.price(loop.selection()["bias"])
        if costs[0] != -costs[1] or not 0 < costs[1] < CAP:
            raise ValueError("The independent price is outside the proof domain")
        h = transport.hamiltonian(ports.operator(), costs)
        corrected = trial(ports, h, cal, limit, True, rng)
        raw = trial(ports, h, cal, limit, False, rng)
        if abs(raw["observed"][3]-IDEAL[3]) <= limit["width"][3]:
            raise ValueError("Check the six-turn control in the original metric")
        records["homes"][home] = dict(calibration=cal, bound=limit, corrected=corrected, raw=raw)
    return records


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
