"""Independent scalar normal equations and error checks for the two large bookings."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import estimate as est, study


def coefficients(x, variance):
    precision = 1/variance
    average = precision/precision.sum()
    center = x@average
    residual = x-center
    slope = precision*residual/((residual**2)@precision)
    return average-center*slope, slope


def check(values, w, variance, scale, shift=0.):
    contrast = est.Contrast(float(values@w+shift), float((w*w)@variance),
                            float(scale*np.max(abs(w))))
    return dict(**contrast.report(), family12=float(contrast.radius(.05/12)),
                family24=float(contrast.radius(.05/24)))


def sensitivity(rows):
    x, y, v = (rows[k] for k in ('x', 'y', 'v'))
    m2 = 4*(1-v)
    mean = np.exp(-m2/12)/2
    var = np.exp(-2*m2/21)/np.sqrt(7)-mean**2
    a, b = coefficients(mean-est.rim.H0, var)
    noise = (162+36*m2)/16
    c, d = coefficients(v-est.W, noise)
    p = x+y/np.sqrt(2)
    q = x-np.sqrt(2)*y
    h = np.exp(-p*p/3)
    z = (13-q*q)/4
    hs = np.exp(-(x-y/np.sqrt(2))**2/3)
    zs = (13-(x+np.sqrt(2)*y)**2)/4
    # In the original survey weights, change only the source of the noise.
    nz = (2*4.5**2+18*m2)/16
    zp = (8.5-p*p)/4
    mean_q = np.exp(-m2/21)/np.sqrt(7)
    var_q = np.exp(-2*m2/39)/np.sqrt(13)-mean_q**2
    _, response_q = coefficients(mean_q-np.exp(-4*(1-est.W)/21)/np.sqrt(7), var_q)
    f = est.EXCHANGE
    dh = 1/(est.S*est.rim.H0)
    return dict(
        h_gain=check(h, b, var, 1/3), z_gain=check(z, d, noise, 4.5),
        openness_loss=check(h, f*(dh*a-est.DELTA*b), var, 1/3, -f*est.rim.OFFSET*dh),
        area_loss=check(z, c-est.DELTA*d, noise, 4.5),
        reflected_h=check(hs, b, var, 1/3), reflected_z=check(zs, d, noise, 4.5),
        other_h=check(np.exp(-q*q/3), response_q, var_q, 1/3),
        other_z=check(zp, d, nz, 2.25))


def run(folder):
    frozen = json.loads(Path(__file__).with_name('study.json').read_bytes())
    groups, metadata = study.collect(folder)
    for name in metadata:
        if metadata[name]['manifests'] != frozen['parts'][name]['manifests']:
            raise ValueError('different matched responses')
    groups['pooled'] = np.concatenate((groups['0'], groups['1']))
    out = {}
    for key in ('0', '1', 'pooled'):
        rows = groups[key]
        accepted = rows[rows['accept']]
        first = accepted['label'] == 1
        panel = dict(opening=sensitivity(accepted[first]), later=sensitivity(accepted[~first]),
                     all=sensitivity(accepted))
        for window in ('opening', 'all'):
            initial = frozen['panels'][key][window]
            for k in ('h_gain', 'z_gain', 'openness_loss', 'area_loss'):
                for stat in ('value', 'se', 'radius95'):
                    np.testing.assert_allclose(panel[window][k][stat], initial[k][stat],
                                               rtol=0., atol=1.e-10)
        out[key] = panel
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    body = json.dumps(run(args.folder), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
