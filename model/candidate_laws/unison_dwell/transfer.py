"""Use only measured rates at L1 to calibrate, then predict hand outcomes at L2."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..unison import reader
from ..unison.round_screen import geometry
from .action import BOOKINGS
from .law import busy
from .read import clock, likelihood, matrices, receive

GRID = np.arange(20)/20


def run(root):
    tests = []
    training = []
    calibration = np.zeros(len(GRID))
    counts = 0
    for level, seed in BOOKINGS:
        key = f'L{level}-{seed}'
        log, data, signs, receipts = receive(root/key)
        surface = geometry.chart(log['faces'])
        r = data['rate'][:, :, 1]
        n = len(r)//2
        bits = np.zeros_like(r)
        bits[1:] = busy(r[:-1])
        digest = receipts[0]['active_sha256']
        if not np.array_equal(bits[:, log['faces']], data['lab']):
            raise ValueError('feedback disagreement')
        if level == 1:
            G, m2 = matrices(surface)
            drive = reader.verify(log, dict(lo=data['lo'], hi=data['hi'], rate=r,
                                            close=data['close']))[0]@G
            scores = np.array([likelihood(r[:n], drive[:n], G, m2, 1-a*bits[:n],
                                          surface.edges, action=True)[:, 0].sum() for a in GRID])
            calibration += scores
            training.append(dict(key=key, active=digest, train_writes=n, log_score=scores.tolist()))
        else:
            def losses(sites):
                amount = bits[:, sites].mean(axis=2)
                return [float(clock(signs, 1-a*amount)[:, 1].sum()) for a in GRID]
            count = int(np.count_nonzero(signs))
            counts += count
            tests.append(dict(key=key, active=digest, signs=count, local=losses(log['faces']),
                opposite=losses(surface.opposite[np.array(log['faces'])]),
                constant=[float(clock(signs, np.full_like(signs, v, dtype=float))[:, 1].sum())
                          for v in np.arange(21)/20]))
    winner = int(calibration.argmax())
    means = {name:(np.sum([row[name] for row in tests], axis=0)/counts).tolist()
             for name in ('local','opposite','constant')}
    return dict(reserve_grid=GRID.tolist(), train=training, test=tests,
                train_total=calibration.tolist(), frozen=float(GRID[winner]),
                count=counts, brier=means, chosen_loss=means['local'][winner],
                opposite_loss=means['opposite'][winner], fixed_loss=means['constant'][-1],
                best_constant=min(means['constant']), best_constant_rate=np.argmin(means['constant']).item()/20,
                best_sign_reserve=float(GRID[np.argmin(means['local'])]))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path)
    result = run(ap.parse_args().root)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print({k:v for k,v in result.items() if not isinstance(v, (list, dict))})
