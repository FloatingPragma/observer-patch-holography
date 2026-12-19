"""Reconstruct the conditional drive from disclosures, without a seed or meter answers."""
import json
from pathlib import Path
import subprocess

import numpy as np

from ...chime import sphere
from ...unison_loom import relativity as kg
from ..paired_signals import standalone


def verify(ldc):
    head = subprocess.check_output(['git', '-C', ldc, 'rev-parse', 'HEAD'], text=True).strip()
    if head != standalone.KERNEL or subprocess.check_output(['git', '-C', ldc, 'status', '--porcelain']):
        raise ValueError('different standalone Collider')


def current(info, mesh):
    code = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    start = code[mesh.pair[:, 0], :, mesh.slot[:, 0]].T
    return start//3 % 3-start//27


def disclosed(info, contrast, stop):
    """Only these inputs go to the Collider's deterministic part."""
    layout = {key:info[key] for key in ('level', 'faces', 'neighbors', 'partners', 'ballots')}
    flux = current(info, kg.layout(info))[:stop]
    return dict(layout=layout, contrast=contrast.tolist(), current=flux.tolist())


def source(ldc, info, contrast, inst, stop):
    packet = disclosed(info, contrast, stop)
    path = Path(__file__).with_name('drive.mjs')
    raw = subprocess.check_output(['node', path, ldc], input=json.dumps(packet), text=True)
    loop, electric = map(np.array, zip(*json.loads(raw), strict=True))
    z = np.sqrt(kg.S)*contrast/2
    field = loop*inst['sgn']
    phase = z+kg.H*np.vstack([np.zeros_like(z), electric[:-1].cumsum(axis=0)])
    data = dict(x0=z@inst['P'], j=np.array(packet['current'])@inst['P'],
                m=(field-phase@inst['C'])@inst['V'])
    check = kg.propagate(**data, k=inst['k'])
    direct = np.stack([np.vstack([np.zeros_like(z), electric[:-1]])@inst['P'],
                       field@inst['V'], electric@inst['P']], axis=1).reshape(-1, 24)
    discrepancy = float(abs(check-direct).max())
    if not discrepancy < 1.e-7:
        raise ArithmeticError('failed drive reconstruction')
    return data, discrepancy
