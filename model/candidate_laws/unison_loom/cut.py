"""Compare D's log multiplicity with the central AB electric reading."""
import json

import numpy as np

from ..chime import sphere
from ..unison_dwell.read import receive
from ..unison_weave import gate
from ..unison_weave.continuity import endpoints
from .balance import ALPHA, S, design, loops, H
from .law import BOOKINGS, HERE


def measurement(info, tape):
    """Inputs for the meter exclude the transaction outcomes."""
    c = loops(info, design(info)[0])
    b = c*(6*H/abs(c).sum(axis=0))
    y = (2*tape['rate'][:, :, 1] - 3*tape['rate'][:, :, 3])/5
    step = tape["close"] - (tape["lo"]+tape["hi"])/2
    return step+y@b.T, b


def contrasts(info, tape):
    j, b = measurement(info, tape)
    rows = list(gate.rows(info['partners']))
    slots, _ = endpoints(info)
    count = np.zeros(4, int)
    coeff = np.zeros_like(j)
    sign = np.zeros_like(j)
    before = np.zeros_like(j)
    far = np.zeros_like(j)
    start = np.array(info["initial_loads"])
    words = sphere._codes(info).reshape(len(start), info["passes"], 3)
    for t in range(info['passes']):
        for c, a, v, d in rows:
            if start[c] != 1 or start[d] != 1 or (start[a] == 1) == (start[v] == 1):
                continue
            edge = slots[a, 0]
            excess = int(start[a])+int(start[v])-2
            before[t, edge] = int(start[a] != 1)
            coeff[t, edge] = excess
            sign[t, edge] = excess*np.sign(tape['lo'][t, edge]-tape['hi'][t, edge])
            left = gate.outside(words[c, t, 0])
            right = gate.outside(words[d, t, 0])
            count[gate.JOINT[left, right]] += 1
            far[t, edge] = int(right == 0)
            f = int(words[a, t, 0])//3 % 3 - int(start[a])
            if far[t, edge] != before[t, edge]+excess*f or 2*far[t, edge]-1 != sign[t, edge]:
                raise ValueError('central impulse or split fails to predict D')
        start = words[:, t, 2]//3 % 3
    if not np.array_equal(count, gate.seats(info)[1].sum(axis=0)):
        raise ValueError('inconsistent gate selection')

    def totals(weight):
        w = weight*coeff
        # Count each shared loop just once in the conditional variance.
        variance = (2*np.sum(w*w) + ALPHA*np.sum((w@b)**2))/S
        return np.array([np.sum(weight*far), np.sum(weight*(before+coeff*j)),
                         np.sum(weight*before), variance])
    return count, np.array([totals(np.ones_like(sign)), totals(sign)])


def panel(trials):
    seats = sum(row[0] for row in trials)
    result = dict(gate=gate.score(seats))
    scale = np.log(2)/seats.sum()
    for name, row in zip(('openness', 'split_derivative'), sum(r[1] for r in trials)):
        d, meter, frozen = row[:3]*scale
        se = np.sqrt(row[3])*scale
        result[name] = dict(D=d, meter=meter, no_current=frozen, meter_se=se,
                            z_residual=(meter-d)/se, z_without_current=(meter-frozen)/se)
    return result


def run():
    out = {}
    for l in (1, 2):
        data = {}
        for level, seed in BOOKINGS:
            if level == l:
                key = f"L{level}-{seed}"
                info, tape, _, _ = receive(HERE/'records'/key)
                data[key] = (info['passes'], contrasts(info, tape))
        longest = max(data, key=lambda k: data[k][0])
        out[str(l)] = dict(seats={k: a.tolist() for k, (_, (a, _)) in data.items()},
                           total=panel([x for _, x in data.values()]), omit=longest,
                           shorter=panel([x for k, (_, x) in data.items() if k != longest]))
    return out


if __name__ == "__main__":
    (HERE/'cut.json').write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
