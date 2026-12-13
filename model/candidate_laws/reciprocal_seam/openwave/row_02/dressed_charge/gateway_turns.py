"""Operate two stationary charge patterns inside the same two-cell energy line."""
import json
from math import atan, log, pi, sqrt

import numpy as np

from . import frame_turns, gateway_pair as meter

# The slow-frame vertex turn and the half-turn about the north direction.
GENERATORS = (2, 112)
N = 2**26
ERROR = sqrt(log(2*160/.01)/(2*N))+1e-10


def channels(gate):
    """Four usable antipodal pairs in each cell. Each column has norm one."""
    _, a, h, i, j = gate
    adjacency = np.zeros((12, 12), dtype=int)
    for u, v in meter.CELL_SEAMS:
        adjacency[u, v] = adjacency[v, u] = 1
    antipode = np.argmin(np.eye(12)+adjacency+adjacency@adjacency, axis=1)
    groups = []
    code = np.zeros((24, 4))
    for k, mouths, slot in [(0, a, i), (12, h, j)]:
        axes = [mouths[slot]]+[p for p in range(12) if p < antipode[p]
                                and {p, antipode[p]}.isdisjoint(mouths)]
        pairs = [(p+k, int(antipode[p])+k) for p in axes]
        for col, pair in enumerate(pairs):
            code[list(pair), col] = .5
        groups.append(pairs)
    plane = code@np.array([[1, 0], [-1, 0], [0, 1], [0, -1]])/sqrt(2)

    def odd(*bonds):
        # Use the actual matching between two antipodal pairs. Each site
        # on one pair has exactly one neighbour on the other.
        p = np.zeros((24, 24))
        for pairs in groups:
            for x, y in bonds:
                for u in pairs[x]:
                    v, = [v for v in pairs[y] if adjacency[u % 12, v % 12]]
                    p[u, u] = p[v, v] = .5
                    p[u, v] = p[v, u] = -.5
        return p

    z = odd((0, 1)), odd((2, 3))
    x = odd((0, 3), (1, 2)), odd((0, 2), (1, 3))
    return plane, z, x


def pulse(axis, angle, gain=1):
    """Both contact banks use positive durations, modulo one calibrated cycle."""
    out = np.eye(24, dtype=complex)
    for p, sign in zip(axis, (1, -1), strict=True):
        t = (sign*angle/2) % (2*pi)
        out = (np.eye(24)+(np.exp(-1j*gain*t)-1)*p)@out
    return out


def chart_words():
    prod = frame_turns.group().prod
    words = {0: ()}
    queue = [0]
    for current in queue:
        for step in GENERATORS:
            new = int(prod[step, current])
            if new not in words:
                words[new] = words[current]+(step,)
                queue.append(new)
    if len(words) != 120:
        raise ArithmeticError("Incomplete turn group")
    return [words[j] for j in range(120)]


def compile_turns(z, x, *, diagonal=False, gain=1):
    a = atan(2/(1+sqrt(5)))-pi
    side = pulse(z, a, gain)
    centre = pulse(z if diagonal else x, pi/5, gain)
    pulses = {2: side@centre@side, 112: pulse(z, pi, gain)}
    table = []
    for word in chart_words():
        turn = np.eye(24)
        for step in word:
            turn = pulses[step]@turn
        table.append(turn)
    return np.array(table)


def chamber_swaps(gate, plane):
    """Keep both patterns aligned, including their signs, during field recovery."""
    return meter.exchange_route(gate, plane@np.array([1., 2.]))


def compare(gate, opening):
    h, _, _, _ = meter.apparatus(gate, opening, 12, 11 if opening == 0 else 13)
    plane, z, x = channels(gate)
    w = meter.compact_word(gate)/sqrt(48)
    chosen = z[0]@w
    keep = float(np.linalg.norm(chosen)**2)
    u = chosen/sqrt(keep)
    ops = compile_turns(z, x)
    control = compile_turns(z, x, diagonal=True)
    half = compile_turns(z, x, gain=.5)

    def minus(t):
        return float(np.linalg.norm((t[32]@t[86]-t[86]@t[32])@u)**2/4)

    r = [np.linalg.matrix_power(ops[2], n)@u for n in (1, 2)]
    rates = [float(np.linalg.norm(z[1]@v)**2) for v in r]
    residual = float(np.max(abs((h/48-3*np.eye(24))@ops@plane)))
    # A mere permutation with phases preserves the number of occupied bins.
    # Look at the eight least frequent bins of the 16-port support.
    support = np.any(plane != 0, axis=1)
    tail = float(np.sort(abs(r[0][support])**2)[:8].sum())
    return dict(keep=keep, opposite=rates, outside_best_eight=tail, minus=minus(ops),
                diagonal=minus(control), half=minus(half),
                exchanges=len(chamber_swaps(gate, plane)),
                max_energy_residual=residual)


def run():
    leads = meter.leads()
    rng = np.random.default_rng(meter.route.LEAD+6)
    result = {}
    for gate in meter.GATES:
        key = gate[0]
        row = compare(gate, leads[key]["birthThirds"])
        rates = row["opposite"]+[row["minus"], row["diagonal"], row["half"]]
        counts = rng.binomial(N, np.clip(rates, 0, 1))
        first, second = counts[:2]/N
        if first <= ERROR:
            raise ValueError("Unresolved turn")
        ratio = [(second+s*ERROR)/(first-s*ERROR) for s in (-1, 1)]
        plane, z, x = channels(gate)
        p = abs(compile_turns(z, x)[2]@plane[:, 0])**2
        bins = rng.multinomial(N, p/p.sum())
        retained = (len(rates)+1)*N
        missed = int(rng.negative_binomial(retained, row["keep"]))
        missed_gate = int(rng.negative_binomial(retained+missed, 3/16))
        result[key] = dict(**row, counts=counts.tolist(), ratio=ratio, bins=bins.tolist(),
                           resolved=int(np.count_nonzero(bins/N > ERROR)),
                           missed_turn=missed, missed_capture=missed_gate)
    return result


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
