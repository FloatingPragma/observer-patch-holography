"""Read the hand interval covering the sender's last detector report."""
import json

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import reader
from . import clock, law, round_trip as rt, seal
from .clock import HERE, LOW, RHO


def last_read(key, v, info, tape, signs, home):
    n, m = len(info['faces']), reader.layout(info)
    triggers = np.flatnonzero(signs[:, home])+1
    last = max(triggers[triggers < rt.END], default=0)
    after = triggers[triggers >= rt.END]
    contrast = tape['lo']-tape['hi']
    if len(after):
        end = int(after[0])
        links = reader.replay(info, dict(lo=contrast/2, hi=-contrast/2),
                              signs, report=True, stop=end)['U'][-1]
    else:
        private, _, delay = seal.read(key, v)
        end = int(len(signs)+delay[home])
    words = sphere._codes(info).reshape(n, -1, 3).astype(int)
    hands = np.stack([reader.RESET, reader.RESET])
    who = home
    for k in range(last, end):
        hands[0] = law.STEP @ hands[0]
        if k >= rt.END:
            hands[1] = law.STEP @ hands[1]
        if k >= len(signs):
            continue
        turns = reader.pulses(ports.H[m.port], contrast[k]/np.sqrt(12))
        for edges in m.visits:
            active = edges[(m.pair[edges] == who).any(axis=1)]
            if not len(active):
                continue
            edge, = active
            i, j = m.pair[edge]
            code = words[i, k, m.slot[edge, 0]]
            lower = who == i
            pulse = turns[edge] if lower else turns[edge].conj().T
            hands = hands @ pulse.T
            if code//27 != code//3 % 3 and (code//27+code//9 % 3) % 2:
                if not len(after) or k+1 != end:
                    raise ArithmeticError('unobserved movement')
                link = links[edge] if lower else links[edge].conj().T
                hands = hands @ link.T
                who = j if lower else i
    chance = abs(hands[:, 0]+(-1j if who % 2 else 1)*hands[:, 3])**2/2
    if len(after):
        sign = int(signs[end-1, who])
    else:
        sign = 1 if private[home]['plus'] else -1
        predicted = clock.chance(private[[home]], LOW, LOW*RHO)[0]
        if abs(predicted-(chance[0] if sign == 1 else 1-chance[0])) > 1.e-9:
            raise ArithmeticError('terminal read mismatch')
    if sign not in (1, -1):
        raise ValueError('missing sign')
    p = chance if sign == 1 else 1-chance
    return dict(home=home, last=int(last), end=end, receiver=int(who), private=not len(after),
                covered=int(rt.END-last), sign=sign, plus=chance.tolist(),
                gain=float(np.log(p[0]/p[1])))


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    records = {}
    for key, v in book.items():
        info, tape, signs = rt.receive(key, v['receipts'])
        _, p = rt.prepare(info, tape['lo']-tape['hi'])
        if p:
            records[key] = last_read(key, v, info, tape, signs, p['home'])
    return dict(histories=records, last_gain=sum(r['gain'] for r in records.values()))


if __name__ == '__main__':
    out = report()
    (HERE/'sender_hand.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print(out)
