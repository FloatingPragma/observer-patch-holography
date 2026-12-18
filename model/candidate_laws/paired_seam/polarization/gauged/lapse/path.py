"""All five moving occupations on the 0, A, C path, one spin per component."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from .....reciprocal_seam_v6.geometry import load_sphere
from ....reader import Band
from ...law import Law, hopping
from ..contact import panel
from ..law import ORDER, charges, prices
from ..timing.reader import local_advance, ratio
from .reader import infer_mixing, network, reconstruct, relative, return_ratio


HOMES = (0, 16, 12)
RADIUS = 1e-10


@dataclass(frozen=True)
class Train:
    tilt: tuple[float, ...]
    loss: tuple[float, ...]

    def read(self, error):
        return return_ratio(self.tilt, self.loss, error)


def system(t, strength):
    """Solve Gauss on the two links for each of the 6**5 physical words."""
    if (t.shape != (3, 3) or abs(t[0, 2]) > 1e-14 or not np.allclose(t, t.conj().T)
            or not np.isfinite(strength) or strength < 0):
        raise ValueError("Need an open three-home path and a nonnegative response")
    # Order by component, then site, then parity. One fermion per component.
    words = np.indices((6,)*5).reshape(5, -1)
    sites = words//2
    charge = np.asarray(charges("electric"))
    e = np.stack((-(charge @ (sites == 0)), charge @ (sites == 2))) % ORDER
    if not np.all((e[0]-e[1]-charge @ (sites == 1)) % ORDER == 0):
        raise ArithmeticError("Inconsistent middle divergence")
    f = prices()[e]
    lapse = 1/(1+strength*np.vstack((f[0], f.sum(axis=0), f[1])))
    identifier = np.arange(words.shape[1])
    diagonal = f.sum(axis=0).astype(complex)
    data, rows, columns = [], [], []
    for j, (site, word) in enumerate(zip(sites, words, strict=True)):
        sign = 1-2*(word % 2)
        step = 6**(4-j)
        here = lapse[site, identifier]
        diagonal += sign*t[site, site]*here
        block = "colour" if j < 3 else "weak"
        data.append(2*Law().blocks()[block][0]*here)
        rows.append(identifier+sign*step)
        columns.append(identifier)
        for x in (0, 1):
            ix = identifier[site == x]
            iy = ix+2*step
            # A hop shifts its own electric flux. Average the two orderings.
            phase = np.sqrt(lapse[x]*lapse[x+1])
            hop = sign[ix]*t[x+1, x]*(phase[ix]+phase[iy])/2
            data.extend([hop, hop.conj()])
            rows.extend([iy, ix])
            columns.extend([ix, iy])
    h = coo_matrix((np.concatenate([diagonal, *data]),
                    (np.concatenate([identifier, *rows]), np.concatenate([identifier, *columns]))))
    return h.tocsr()


def launch(x, split, charge_index=0):
    """All four source occupations at 0, or move one of them to A."""
    starts = [0]*4
    if split:
        starts[charge_index] = 2
    return np.ravel_multi_index((*starts, 2*x), (6,)*5)


def evolve(h, x, split, tick, charge_index=0):
    # A path detector has Frobenius norm sqrt(2592). The stricter phase
    # bound covers this factor in both of the 15/20 order stencils.
    if not (0 < 2*tick*abs(h).sum(axis=1).max() <= .3):
        raise ValueError("Shorten the tick on this path")
    start = np.zeros(h.shape[0], complex)
    start[launch(x, split, charge_index)] = 1.
    return expm_multiply(-1j*tick*h, start, start=0, stop=40, num=41)


def detector(paths, component, x, destination=None):
    modes = paths.reshape((41,)+(6,)*5)
    modes = np.moveaxis(modes, 1+component, -1).reshape(41, -1, 3, 2)
    local = modes[:, :, x, :]
    # Measure -Y with zero payoff if the neutral occupation is elsewhere.
    tilt = -2*np.sum(local[:, :, 0].conj()*local[:, :, 1], axis=1).imag
    loss = 1-np.sum(abs(local)**2, axis=(1, 2))
    if destination is not None:
        loss = np.sum(abs(modes[:, :, destination, :])**2, axis=(1, 2))
    return Train(tuple(tilt[1:30:2].tolist()), tuple(loss[2::2].tolist()))


def observe(h, x, split, tick, charge_index=0):
    return detector(evolve(h, x, split, tick, charge_index), 4, x)


def instruments(h, tick, error):
    """Two initially co-located clocks and transfer to the same contact."""
    paths = evolve(h, 1, True, tick)
    colour = detector(paths, 0, 1, 0)
    neutral = detector(paths, 4, 1, 0)
    phase = ratio(local_advance(neutral.tilt, error), local_advance(colour.tilt, error))
    return {"tick_for_emitter": tick, "colour": colour, "neutral": neutral,
            "weak_over_colour": phase,
            "relative_transfer_per_squared_tilt": ratio(colour.read(error), neutral.read(error))}


def energy_control(h, x=2, duration=.5):
    """Same initial electric word. Reverse all four X preparations at 0."""
    starts = np.zeros((h.shape[0], 2), complex)
    for parity in product(range(2), repeat=4):
        i = np.ravel_multi_index((*parity, 2*x), (6,)*5)
        starts[i] = [(-1)**sum(parity)/4, .25]
    energy = np.sum(starts.conj()*(h @ starts), axis=0).real

    def tilt(u):
        local = u.reshape(-1, 3, 2, 2)[:, x]
        return -2*np.sum(local[:, 0].conj()*local[:, 1], axis=0).imag

    derivative = -1j*(h @ starts)
    slope = (tilt(starts+derivative)-tilt(starts-derivative))/2
    outgoing = np.delete(derivative.reshape(-1, 3, 2, 2), x, axis=1)
    coefficient = np.sum(abs(outgoing)**2, axis=(0, 1, 2))
    after = tilt(expm_multiply(-1j*duration*h, starts))
    return {"probe": HOMES[x], "duration": duration, "energy": energy.tolist(),
            "initial_tilt_slope": slope.tolist(), "early_loss": coefficient.tolist(),
            "later_tilt": after.tolist()}


def predict_source(endpoint):
    """C has only one neighbour. Infer the strength without the charge-three trial."""
    if not 0 < endpoint.low <= 1:
        raise ValueError("No compatible nonnegative electric response")
    f = prices()
    s = Band(max(0., 1/endpoint.high-1)/f[1], (1/endpoint.low-1)/f[1])
    return s, Band(1/(1+s.high*f[3]), 1/(1+s.low*f[3]))


def compare(strength, radius=RADIUS):
    t = panel(hopping(load_sphere(1)), HOMES, 1)
    p, total = network(t, 1)
    h = system(t, strength)
    ticks = ((.0016, .0019, .0017), (.0018, .0017, .0019))
    records = [[observe(h, x, split, tick) for x, tick in enumerate(batch)]
               for split, batch in enumerate(ticks)]
    baseline, changed = ([row.read(2*radius) for row in batch] for batch in records)
    ratios = relative(changed, baseline)
    rates, predicted = reconstruct(p, ratios[1:])
    if predicted.low > ratios[0].high or predicted.high < ratios[0].low:
        raise ValueError("Withheld return rules out the common rate law")
    inferred, forecast = predict_source(ratios[2])
    third = observe(h, 2, True, .00165, charge_index=3)
    observed = ratio(third.read(2*radius), baseline[2])
    if observed.high < forecast.low or observed.low > forecast.high:
        raise ValueError("New source excludes the electric response")
    return {"homes": HOMES, "strength": strength, "ticks_for_emitter": ticks,
            "inferred_strength": inferred, "weak_source_prediction": forecast,
            "weak_source_tick": .00165, "weak_source_counts": third,
            "weak_source_reading": observed,
            "zero_flux_energy_control": energy_control(h),
            "same_home_comparison": instruments(h, .0017, 2*radius),
            "radius": radius, "records": records, "comparisons": ratios,
            "single_preparation_mixing": infer_mixing(p, total, changed),
            "relative_to_zero": rates, "held_zero": predicted}
