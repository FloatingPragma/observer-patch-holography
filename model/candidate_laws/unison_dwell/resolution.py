"""An external SI sensitivity check. No constant here enters the repair or forecast."""
import argparse
import json
from math import pi
from pathlib import Path

import numpy as np

from ..unison.round_screen import geometry
from . import counter, read

# SI inputs from the 2022 CODATA table. Central values for scale comparisons.
PLANCK_TIME = 5.391247e-44
H_SI = 6.62607015e-34
ELECTRON_J = 8.1871057880e-14
RATIOS = dict(electron=1., muon=206.7682827, proton=1836.152673426)


def sensitivity(steps, energy):
    per_tick = energy*PLANCK_TIME/H_SI
    phase = 2*pi*steps*per_tick
    return dict(cycles_per_tick=per_tick, ticks_per_cycle=1/per_tick,
                phase_radians=phase, single_probe_tv_upper=min(1.,phase/2))


def clock(folder):
    log,tape,signs,receipts = read.receive(folder)
    c = geometry.chart(log['faces'])
    T = log["passes"]
    if tape['rate'][:,:,3].any() or (0 in log["final_loads"] and 2 in log["final_loads"]):
        raise ValueError('unexpected preparation')
    d = counter.replay(c,tape['rate'][:,:,1])
    observers = []
    for receipt in receipts:
        i = receipt['receiver']
        if receipt['last_repair']!=T:
            raise ValueError("wrong clock")
        exposure = d[:,log["faces"][i]].mean(axis=1)
        observed = np.flatnonzero(signs[:,i])+1
        longest = int(np.diff(np.r_[0,observed,T]).max())
        observers.append(dict(receiver=i, active_sha256=receipt["active_sha256"], writes=T,
                              resets=len(observed), longest_uninterrupted_writes=longest,
                              summed_programmed_share=float(exposure.sum())))
    return dict(key=folder.name, observers=observers)


def report(root):
    runs = [clock(root/f'L{l}-{s}') for l,s in counter.FRESH]
    clocks = [r for trial in runs for r in trial["observers"]]
    T = max(r['writes'] for r in clocks)
    return dict(runs=runs, longest_writes=T, assigned_seconds=T*PLANCK_TIME,
                longest_hand_window=max(r['longest_uninterrupted_writes'] for r in clocks),
                summed_home_writes=sum(r['writes'] for r in clocks),
                targets={name:sensitivity(T,m*ELECTRON_J) for name,m in RATIOS.items()})


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path)
    print(json.dumps(report(ap.parse_args().root),indent=2,allow_nan=False))
