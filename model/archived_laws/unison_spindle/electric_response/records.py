"""Tests on the delivered words. Seeds and simulator state stay outside the reader."""
from dataclasses import dataclass

import numpy as np

from ...chime import sphere
from ...unison_loom import balance, reader


@dataclass
class Panel:
    info: dict
    tape: dict
    signs: np.ndarray

    def __post_init__(self):
        self.mesh = reader.layout(self.info)
        m = self.mesh
        if self.info['passes'] < 2:
            raise ValueError('no second opening')
        self.words = sphere._codes(self.info).reshape(m.n, -1, 3).astype(int)
        left = self.words[m.pair[:, 0], :, m.slot[:, 0]].T
        right = self.words[m.pair[:, 1], :, m.slot[:, 1]].T
        x, y = left//27, left//9 % 3
        u, v = left//3 % 3, left % 3
        self.mark = x+y-2
        self.flux = u-x
        self.winner = u-v
        self.odd = abs(x-y) == 1
        self.close = self.tape['close']
        self.opening = (self.tape['lo']+self.tape['hi'])/2
        self.contrast = (self.tape['lo']-self.tape['hi'])/2
        if (np.any(right != 27*y+9*x+3*v+u) or np.any(x+y != u+v)
                or np.any((self.expected_winner(x, y) != self.winner) & self.odd)):
            raise ValueError('incompatible contact records')

    def expected_winner(self, x, y):
        return np.sign(self.contrast)

    def drive(self):
        D = balance.design(self.info)[0]
        drive = balance.loops(self.info, D).sum(axis=1).astype(int)
        if np.any(D@drive) or not np.any(drive):
            raise ValueError('expected a nonzero circulation')
        return drive

    def undisturbed(self):
        """Neither endpoint exchanges loads between successive visits.

        Also exclude meetings of identical nonzero marks. Exclusions depend
        only on appointments strictly preceding the second choice.
        """
        m, w = self.mesh, self.words
        unsafe = (w//27 != w//3 % 3) | ((w//27 == w//9 % 3) & (w//27 != 1))
        clear = self.odd[:-1] & (self.flux[:-1] != 0) & self.odd[1:]
        for homes, slots in zip(m.pair.T, m.slot.T, strict=True):
            for i in range(3):
                clear &= ~(unsafe[homes, :-1, i].T & (slots < i))
                clear &= ~(unsafe[homes, 1:, i].T & (slots > i))
        if np.any(clear & (self.mark[1:] != self.mark[:-1])):
            raise ValueError('lost the marked load')
        return clear


def same(x, y):
    np.testing.assert_allclose(x, y, rtol=0., atol=1.e-12)


def pairs(panel):
    """Common-noise intervention. Count one trial per address, never per arm."""
    ref = panel['native-quiet']
    m = ref.mesh
    j = ref.drive()
    first = np.all(m.slot == 0, axis=1)
    eligible = first & ref.odd[1] & (j != 0)
    flip = eligible & (abs(ref.close[0]) < abs(j))
    if np.any(eligible & (abs(ref.close[0]) == abs(j))):
        raise ValueError('unresolved drive threshold')
    for key, p in panel.items():
        name, arm = key.split('-')
        drive = {'plus': j, 'minus': -j, 'quiet': 0}[arm]
        for field in ('ballots', 'partners', 'faces', 'initial_loads'):
            if p.info[field] != ref.info[field]:
                raise ValueError('different preparation')
        for col in ('lo', 'hi', 'rate'):
            same(p.tape[col][0], ref.tape[col][0])
        same(p.signs[0], ref.signs[0])
        same(p.words[:, 0], ref.words[:, 0])
        same(p.close[0], ref.close[0]+drive)
        same(p.opening[1], ref.opening[1]+drive)
        same(p.words[:, 1, 0]//27, ref.words[:, 1, 0]//27)
        if name == 'native':
            if p.info != ref.info:
                raise ValueError('native pulse changed the load history')
            same(p.contrast, ref.contrast)
        else:
            same(p.contrast[1]+np.sign(p.close[0]), ref.contrast[1])

    def effect(name):
        return -np.sign(j)*(panel[name+'-plus'].flux[1]-panel[name+'-minus'].flux[1])

    same(effect('native'), 0)
    change = effect('feedback')
    same(change[eligible], (flip & (abs(ref.contrast[1]) < 1))[eligible])
    events = []
    for edge in np.flatnonzero(flip & (change == 1)):
        a, b = m.pair[edge]
        events.append([int(a), int(b), int(ref.mark[1, edge]), int(j[edge])])
    return dict(pulse_norm_sq=int(j@j), native_contacts=int(ref.flux.size),
                eligible=int(eligible.sum()), events=events, marks=[
                    [int(np.sum(mask)), int(np.sum(change[mask]))]
                    for mask in (flip & (ref.mark[1] == q) for q in (-1, 1))])


def counts(panel):
    """All odd choices after the first write. Report both signed marks separately."""
    sign = np.sign(panel.close[:-1])
    if not np.all(abs(sign) == 1):
        raise ValueError('a zero close has no feedback sign')
    witness = np.sign(panel.opening[1:])
    if not np.all(abs(witness) == 1):
        raise ValueError('unresolved opening')
    win, prev = panel.winner[1:], panel.flux[:-1]
    clean = panel.undisturbed()
    rows = []
    for mark in (-1, 1):
        use = panel.odd[1:] & (panel.mark[1:] == mark)
        hits = -win*sign
        triple = [int(np.sum(use)), int(np.sum(use & (hits > 0))),
                  int(np.sum((-win*witness)[use])), int(np.sum((sign*witness)[use]))]
        for z in (-1, 1):
            pick = use & clean & (prev*sign == z)
            triple.extend([int(np.sum(pick)), int(np.sum(pick & (prev*win > 0)))])
        rows.append(triple)
    return rows
