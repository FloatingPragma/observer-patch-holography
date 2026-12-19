"""Confront two conditional observer readings with temperature and distance data."""
import json
import numpy as np
from scipy.special import eval_legendre

from . import growing_view as view
from .clock import HERE

DATA = HERE.parents[2]/'code'/'cosmology'
LOW = HERE/'planck_large_angles.txt'
HIGH = DATA/'cold_dilution'/'native_boundary'/'planck_tt.dat'
BAO = DATA/'paid_trail_bao'
PINS = {
    LOW: 'be381c0c0d95cfbce648d469cedccf271bfe0f822a25ca49436462dccb31aa6c',
    HIGH: 'ed2b8b51b033e668e661f6cf4eb7705f15bcaf358189dfc4a4481cc7020130cd',
    BAO/'desi_gaussian_bao_ALL_GCcomb_mean.txt':
        '9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585',
    BAO/'desi_gaussian_bao_ALL_GCcomb_cov.txt':
        '252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509',
}


def transfers(z):
    """Seam lookback for a clock rate proportional to k or k squared."""
    return [1-(1+z)**(-1/p) for p in (1, 2)]


def acoustic_data():
    means = BAO/'desi_gaussian_bao_ALL_GCcomb_mean.txt'
    matrix = BAO/'desi_gaussian_bao_ALL_GCcomb_cov.txt'
    if any(view.trial_booking.digest(p) != PINS[p] for p in (means, matrix)):
        raise ValueError('unexpected acoustic measurements')
    z, d = np.loadtxt(means, usecols=(0, 1), unpack=True)
    label = np.loadtxt(means, usecols=2, dtype=str, skiprows=1)
    cov = np.loadtxt(matrix)
    m, h = (np.flatnonzero(label == key) for key in ('DM_over_rs', 'DH_over_rs'))
    np.testing.assert_array_equal(z[m], z[h])
    return z, d, cov, m, h


def distances():
    z, d, cov, m, h = acoustic_data()
    i, j = m[0], m[-1]
    # A flat distance chart with the same ruler in every direction.
    # Predict transverse differences from the radial data alone.
    dz = np.diff(z[m])
    transverse, radial = np.eye(len(d))[m], np.eye(len(d))[h]
    integrate = (radial[1:]+radial[:-1])*dz[:, None]/2
    compare = np.diff(transverse, axis=0)-integrate
    residual, noise = compare@d, compare@cov@compare.T
    vol = d[m]**2*d[h]
    grad = 2*(d[m]*d[h])[:, None]*transverse+d[m, None]**2*radial
    empirical = dict(z=z[m].tolist(), transverse=d[m].tolist(), radial=d[h].tolist(),
                     per_sr_per_z=vol.tolist(), se=np.sqrt(np.diag(grad@cov@grad.T)).tolist(),
                     increment=(integrate@d).tolist(), residual=residual.tolist(),
                     covariance=noise.tolist(), chi2=float(residual@np.linalg.solve(noise, residual)))
    assert z[i] == .51 and z[j] == 2.33
    ratio = d[j]/d[i]
    lower, upper = np.divide(transfers(z[j]), transfers(z[i]))

    def error(slope):
        return float(np.sqrt(cov[j,j]+slope**2*cov[i,i]-2*slope*cov[i,j]))

    return dict(empirical=empirical, at=z[[i,j]].tolist(), measured=d[[i,j]].tolist(),
                ratio=ratio, ratio_se=error(ratio)/d[i], first=lower, repeats=upper,
                contrast=d[j]-upper*d[i], contrast_se=error(upper))


def potential(ell):
    """Squared angular transfer of 1/r on a unit shell, in D_ell units."""
    return 1-1/(2*ell+1)**2


def shape(ell, measured, template):
    """Exploratory marginal sky approximation. One fitted gain."""
    weights = .86*(2*ell+1)
    gain = float(np.average(measured/template, weights=weights))
    ratio = measured/(gain*template)
    dev = float(weights@(ratio-1-np.log(ratio)))
    rng = np.random.default_rng(20261219)
    simulated = rng.chisquare(weights, size=(20000, len(ell)))/weights
    x = simulated/np.average(simulated, axis=1, weights=weights)[:, None]
    tail = int(np.count_nonzero((x-1-np.log(x))@weights >= dev))
    return dict(gain=gain, deviance=dev, tail=tail, simulations=len(x))


def angular_power(info, ell):
    """Use measured home contrasts, including net changes over the whole settlement."""
    incidence, _ = view.carrier.oriented(info)
    directions = view.spread.unit(view.carrier.spatial(incidence)[0])
    sky = view.spread.unit(directions[np.asarray(info['faces'])].sum(axis=1))
    opening = np.asarray(info['initial_loads'], float)-1
    final = np.asarray(info['final_loads'], float)-1
    fields = np.stack([opening, opening-final, final])
    if abs((opening-final).sum()) > 0:
        raise ValueError('gain is not compensated')
    gram = np.clip(sky@sky.T, -1., 1.)
    result = []
    for l in ell:
        result.append((fields*(fields@eval_legendre(l, gram))).sum(1)/(len(sky)*2/7))
    return dict(zip(('opening', 'moved', 'final'), np.array(result).T.tolist(), strict=True))


def samples(ell):
    result = {}
    for part, pin in view.PINS.items():
        base = HERE if part == 'fit' else HERE/'clock_replica'
        manifest = base/'manifest.json'
        if view.trial_booking.digest(manifest) != pin:
            raise ValueError('archive changed')
        for key, row in json.loads(manifest.read_bytes()).items():
            if key.startswith('L2-'):
                info, _, _ = view.clock_trial.read(base, key, row)
                result[key] = angular_power(info, ell)
    return result


def report():
    if any(view.trial_booking.digest(p) != pin for p, pin in PINS.items()):
        raise ValueError('different sky or distance data')
    ell, temperature = np.loadtxt(LOW, unpack=True)
    np.testing.assert_array_equal(ell, np.arange(2, 30))
    flat = potential(ell)
    models = dict(potential=flat, raw=ell*(ell+1), steeper=1/(ell*(ell+1)))
    low = {key: shape(ell, temperature, curve) for key, curve in models.items()}
    l, measured, minus, plus = np.loadtxt(HIGH, usecols=(0, 1, 2, 3), unpack=True)
    pick = np.array([np.argmin(abs(l-target)) for target in (225, 405)])
    amplitude = low['potential']['gain']
    predicted = amplitude*potential(l[pick])
    high = dict(ell=l[pick].tolist(), observed=measured[pick].tolist(),
                errors=np.stack([minus[pick], plus[pick]]).tolist(),
                forecast=predicted.tolist(), observed_ratio=measured[pick[0]]/measured[pick[1]],
                forecast_ratio=predicted[0]/predicted[1])
    small = ell <= 8
    histories = samples(ell[small])
    finite = {}
    for name in ('opening', 'moved', 'final'):
        powers = np.array([r[name] for r in histories.values()])
        level = powers.mean(0)
        finite[name] = dict(mean=level.tolist(), se=(powers.std(0, ddof=1)/len(powers)**.5).tolist(),
                            shape=shape(ell[small], temperature[small], level*flat[small]))
    return dict(sources={k.name: v for k, v in PINS.items()}, distances=distances(),
                sky=low, acoustic=high, ell=ell[small].tolist(), finite=finite, histories=histories)


if __name__ == '__main__':
    result = report()
    (HERE/'early_sky.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['distances'], result['sky'], result['acoustic'])
