"""Cross-check the common gateway word independently of its integer certificate."""

from pathlib import Path
from runpy import run_path

import numpy as np


ROOT = Path(__file__).parent / "experiments" / "spectrometer" / "symmetry"


def test_installed_loop_and_weak_inversion():
    loop = run_path(str(ROOT / "loop.py"))
    assert loop["verify"]()
    # Independent spectral exponentials and complex projector pulses, without
    # scaling, Taylor, or realification. Check the printed centre, not the root.
    face = run_path(str(ROOT.parents[1] / "particle_identification" / "propagation"
                         / "paid_returns" / "sign" / "face.py"))
    weak = list(map(face["weak"], face["axes"](-1/np.sqrt(5))))
    commands = [face["PORTS"]["response"](np.eye(12)[i]) for i in face["GATE"]]
    times = list(map(float, loop["TIMES"].split()))
    u, w = np.eye(13), np.eye(2)
    for k, t in enumerate(times):
        lam, vec = np.linalg.eigh(-1j*commands[k % 3])
        u = ((vec*np.exp(1j*t*lam)) @ vec.conj().T) @ u
        w = (np.eye(2)+np.expm1(-1j*t)*weak[k % 3]) @ w
    assert np.linalg.norm(u-np.eye(13)) < 1e-10
    assert abs(w[0, 0]) < 1e-10 and abs(abs(w[1, 0])-1) < 1e-10
    assert abs(sum(times) - 2*np.pi/np.sqrt(12)) < 1e-10
    assert abs(np.linalg.det(w)-np.exp(-2j*np.pi/np.sqrt(12))) < 1e-10
    assert abs(np.linalg.det(w)-1) > 1.5
