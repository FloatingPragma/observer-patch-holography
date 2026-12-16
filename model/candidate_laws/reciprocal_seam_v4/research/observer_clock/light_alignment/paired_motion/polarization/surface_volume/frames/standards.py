"""Compare the electric contact ruler and two independent optical clock designs."""

import json

import numpy as np
from scipy.linalg import expm

from ........openwave.row_21 import fringes
from ........openwave.row_26 import contact_transfer
from .... import survey
from ....bulk import repeat
from .. import continuum
from . import meter

WINDINGS = (-5, -3, 3, 5)


def contact(rng):
    data = json.loads(contact_transfer.INPUT.read_text(encoding="utf-8"))
    if data["manifests"]["level202-r3000"] != survey.screen_inputs.MANIFEST:
        raise ValueError("Check first-contact registration")
    raw = []
    for trial in data["trials"][:2]:
        if trial["homes"][:2] != [contact_transfer.L, contact_transfer.D]:
            raise ValueError("Unexpected calibration guide")
        raw.append(contact_transfer.replay(data, trial, balance_centre=True)[:2])
    hits = rng.binomial(meter.TRIALS, raw)
    # The slope r is positive on these two L-centred preparations.
    low, high = hits/meter.TRIALS+meter.PAD*np.array([[[-1.]], [[1.]]])
    left = (.5-high[:, 1])/high[:, 0]
    right = (.5-low[:, 1])/low[:, 0]
    a, b = np.hypot(1., left), np.hypot(1., right)
    lo = np.max(np.arcsin(np.sqrt(low[:, 0])*a)/b)
    hi = np.min(np.arcsin(np.sqrt(high[:, 0])*b)/a)
    if lo > hi or min(left) <= 0 or left[0] <= right[1]:
        raise ValueError("Unresolved common exchange or work sensitivity")
    k = np.array([lo*(left[0]-right[1]), hi*(right[0]-left[1])])
    return dict(manifests=data["manifests"], inputs=data["source_digest"], hits=hits,
                exchange=[lo, hi], electric=k/4, predicted=3*k/4)


def clocks(length):
    out = []
    for pair in fringes.CLOCKS:
        first, second = [fringes.slopes(fringes.samples(length, mode)) for mode in pair]
        out.append(np.array([-(first+second)/2, (first-second)/2]))
    return np.stack(out)


def transfer(pattern, length, winding):
    # The move (x,-x/2,-x/2) is along X and has length sqrt(3)*x/2.
    longitudinal = 2*np.pi*winding/length
    return continuum.matrix(pattern, np.array([longitudinal*2/np.sqrt(3), 0., 0.]))


def neutral_rate(pattern, length, lab):
    q = transfer(pattern, length, 2)
    zero = np.zeros_like(q)
    wave = expm(-1j*np.block([[zero, q.conj().T], [q, zero]]))[:, 0]
    s = np.arctan2(np.linalg.norm(wave[2:]), wave[0].real)
    if not 0 < s < np.pi/2:
        raise ValueError("Unresolved optical pilot")
    return lab[0, 0]/s


def frequency(bank, s, n, rng):
    """The short observation selects the winding of the later one."""
    readings = []
    for t in (1, continuum.STOP*n):
        z = continuum.costs(bank, s, t)["returned"]
        hits = rng.binomial(meter.TRIALS, (1+np.array([z.real, -z.imag]))/2)
        x, y = 2*hits/meter.TRIALS-1
        radius = np.arcsin(2*np.sqrt(2)*meter.PAD/np.hypot(x, y))
        readings.append(dict(hits=hits, angle=np.arctan2(y, x), radius=radius))
    first, last = readings
    if first["angle"]-first["radius"] <= 0 or first["angle"]+first["radius"] >= np.pi:
        raise ValueError("Unresolved first phase")
    candidates = (last["angle"]+2*np.pi*np.arange(-1, t+1))/t
    ok = abs(candidates-first["angle"]) <= first["radius"]+last["radius"]/t
    if ok.sum() != 1:
        raise ValueError("Unresolved winding of the charged return")
    return dict(records=readings, per_count=candidates[ok][0], error=last["radius"]/t)


def invariant(panel, length, winding, n, rate, sample):
    """Convert the two phase gradients to squared rest frequency in coarse units."""
    gradient = np.array([-rate*sample["per_count"], 2*np.pi*winding/length])
    conversion = n*panel[0, 0, 0]/rate
    inverse = np.linalg.inv(panel)
    covectors = (gradient @ inverse)*conversion
    errors = rate*sample["error"]*conversion*abs(inverse[:, 0, :])
    square = covectors[:, 0]**2-covectors[:, 1]**2
    width = np.sum(errors*(2*abs(covectors)+errors), axis=1)
    return dict(squared=square, allowance=width, covectors=covectors)


def neutral(q, n, rng):
    """Measure a B to A transfer with the electric fork switched out."""
    off = np.zeros_like(q)
    step = expm(-1j*np.block([[off, q.conj().T], [q, off]]))
    t = 24*n
    wave = np.linalg.matrix_power(step, t)[:, 2]
    hits = rng.binomial(meter.TRIALS, np.linalg.norm(wave[:2])**2)
    p = hits/meter.TRIALS
    if not meter.PAD < p < 1-meter.PAD:
        raise ValueError("Neutral transfer at a turning point")
    bounds = np.arcsin(np.sqrt(p+meter.PAD*np.array([-1, 1])))/t
    return dict(hits=hits, centre=np.mean(bounds), error=np.ptp(bounds)/2)


def translated(bank, s, n, length, winding, rng):
    """Compare two delayed full-seat returns at separate paired addresses."""
    t = continuum.STOP*n
    z = continuum.costs(bank, s, t)["returned"]
    pilot = np.exp(2j*np.pi*winding*np.arange(length)/length)
    step = length//16
    shift = np.vdot(pilot, np.roll(pilot, -step))/length
    pair = z*np.array([1., shift])
    hits = rng.binomial(meter.TRIALS, (1+np.column_stack((pair.real, -pair.imag)))/2)
    return dict(step=step, hits=hits)


def read_pitch(record):
    readings = 2*np.asarray(record["hits"])/meter.TRIALS-1
    z = readings[:, 0]-1j*readings[:, 1]
    if min(abs(z)) <= 2*np.sqrt(2)*meter.PAD:
        raise ValueError("Unresolved translated phase")
    delta = np.angle(z[1]*z[0].conjugate())
    radius = np.arcsin(2*np.sqrt(2)*meter.PAD/abs(z)).sum()
    if abs(delta)+radius >= np.pi:
        raise ValueError("Unresolved spatial winding")
    return delta/record["step"], radius/record["step"]


def measured(panel, n, sample, translation, pilot, neutral_wave):
    """Use only the observer records. Neither a winding nor an electric price enters."""
    k, dk = read_pitch(translation)
    e, de = sample["per_count"], sample["error"]
    s, ds = pilot["centre"], pilot["error"]
    omega = panel[0, 0, 0]
    inverse = np.linalg.inv(panel)
    result = {}
    for name, scale, dscale in (("one", omega, 0.), ("matched", s, ds)):
        covectors = n*np.array([-omega*e, scale*k]) @ inverse
        err = n*np.array([omega*de, scale*dk+(abs(k)+dk)*dscale]) @ abs(inverse)
        allowance = np.sum(err*(2*abs(covectors)+err), axis=1)
        result[name] = dict(squared=covectors[:, 0]**2-covectors[:, 1]**2,
                            allowance=allowance)
    # A separate transfer at the unknown pitch keeps lattice dispersion.
    u, du = neutral_wave["centre"], neutral_wave["error"]
    bounds = n*n*((e+np.array([-de, de]))**2-(u+np.array([du, -du]))**2)
    if bounds[0] <= 0:
        raise ValueError("No resolved charge excess over the neutral response")
    return dict(**result, pitch=k, pitch_error=dk, transfer=np.sqrt(bounds))


def run():
    data = survey.recover()
    manifest = fringes.field.calibration()[0]
    homes = {}
    for i, home in enumerate(data.homes):
        pattern, _ = repeat.recover(data, i == 0)
        rng = np.random.default_rng([2026120202, home, 27])
        separate = np.random.default_rng([2026120202, home, 28])
        guide = contact(rng)
        results = {}
        for length in fringes.SIZES:
            n = length//fringes.SIZES[0]
            panel = clocks(length)
            rate = neutral_rate(pattern, length, panel[0])
            pilot = neutral(transfer(pattern, length, 2), n, separate)
            changed = continuum.bank(pattern, n, True)
            fixed = continuum.bank(pattern, n, False)
            tests = {}
            for winding in WINDINGS:
                q = transfer(pattern, length, winding)
                s = np.linalg.svd(q, compute_uv=False)[0]
                sample = frequency(changed, s, n, rng)
                control = frequency(fixed, s, n, rng)
                translation = translated(changed, s, n, length, winding, separate)
                other = neutral(q, n, separate)
                tests[winding] = dict(
                    changed=sample, fixed=control,
                    translation=translation, neutral=other,
                    measured=measured(panel, n, sample, translation, pilot, other),
                    one=invariant(panel, length, winding, n, 1., sample),
                    calibrated=invariant(panel, length, winding, n, rate, sample),
                    fixed_price=invariant(panel, length, winding, n, rate, control))
            results[length] = dict(clocks=panel, rate=rate, pilot=pilot, test=tests)
        homes[home] = dict(guide=guide, panels=results)
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, optical_manifest=manifest,
                shots=meter.TRIALS, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
