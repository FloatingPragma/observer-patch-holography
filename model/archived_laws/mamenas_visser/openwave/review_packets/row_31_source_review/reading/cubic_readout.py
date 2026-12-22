"""Acquire step histories and stationary work on independent copies of each test wave."""
import numpy as np
from scipy.stats import beta

from ...row_20.comparison_green.instrument import one_contact


def histories(guides, radius, field):
    # Matchings choose a physical directed edge with probability 1/6 at each current address.
    tab = one_contact((0, 1), 1, 0, 'retained')[:, [2, 1]].reshape(-1)
    np.testing.assert_allclose(tab, .25, atol=1e-14)
    menu = [(1, 0, 0), (3, 3, 0), (radius//3, 0, 0)]
    banks = []
    for index, point in enumerate(menu):
        seed = 332209 + radius + index
        rng = np.random.default_rng(seed)
        trials = 1200
        ids = np.arange(trials)
        coord = np.tile(point, (trials, 1))
        hits = escapes = holds = ticks = 0
        first = []
        while len(ids):
            offers = rng.integers(6, size=len(ids))
            axes = offers // 2
            step = np.where(offers % 2, 1, -1)
            signs_and_destination = np.searchsorted(np.cumsum(tab), rng.random(len(ids)))
            moving = signs_and_destination % 2
            if ids[0] == 0 and len(first) < 12:
                axis, sign, d = axes[0], signs_and_destination[0]//2, step[0]
                source = coord[0, axis]+radius
                first.append([int(axis), int(guides[axis][source]), int(guides[axis][source+d]),
                              1 if sign == 0 else -1, int(moving[0])])
            coord[np.arange(len(ids)), axes] += step*moving
            holds += int(np.count_nonzero(moving == 0))
            ticks += len(ids)
            terminal = np.any(abs(coord) == radius, axis=1)
            arrival = np.all(coord == 0, axis=1)
            hits += int(arrival.sum())
            escapes += int(terminal.sum())
            live = ~(arrival | terminal)
            ids, coord = ids[live], coord[live]
        assert hits+escapes == trials
        tail = .01/(2*len(menu)*2)
        lo = float(beta.ppf(tail, hits, trials-hits+1)) if hits else 0.
        hi = float(beta.isf(tail, hits+1, trials-hits)) if hits < trials else 1.
        pred = float(field[tuple(np.asarray(point)+radius-1)])
        banks.append(dict(start=list(point), seed=seed, starts=trials, hits=hits, boundary_exits=escapes,
                          offered=ticks, holds=holds, hit_interval=[lo, hi], exact=pred, covered=lo <= pred <= hi,
                          first_launch_observed_offers=first))
    return banks


def work_banks(laplacian, wave, voltage, angle):
    """A block aperture preserves left/right coherence before the local odd-sign reading."""
    max_turn = float(voltage.max())
    rows = []
    for j, ray in enumerate(wave.T):
        probability = abs(ray)**2
        kinetic = float(ray @ (laplacian @ ray)) / 12
        objective = 6*angle*kinetic - voltage @ probability
        stations = []
        starts = 2**35
        width = (6*angle+max_turn)*np.sqrt(np.log(2*96/.01)/(2*starts))
        for seed in (337129, 337151):
            rng = np.random.default_rng(seed + j)
            odd = int(rng.binomial(starts, kinetic))
            counts = rng.multinomial(starts, probability/probability.sum())
            voltage_sum = float(voltage @ counts)
            estimate = (6*angle*odd-voltage_sum)/starts
            stations.append(dict(seed=seed+j, starts_each=starts, odd=odd, even=starts-odd,
                                 observed_position_total=int(counts.sum()), turn_sum=voltage_sum,
                                 work=estimate, covered=bool(abs(estimate-objective) <= width)))
        rows.append(dict(ideal_diagonal_work=float(objective), family_half_width=float(width), stations=stations))
    return rows
