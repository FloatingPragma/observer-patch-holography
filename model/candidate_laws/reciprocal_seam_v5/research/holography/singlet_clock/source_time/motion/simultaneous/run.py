"""Run the material continuously, including every reset visit of the counter."""

import numpy as np

from .... import records, replay
from ....dimer import branches, guides, prepare, trees
from .. import experiment as prior
from . import apparatus as app


def targets(tree):
    guide = tree.path
    n = len(guide.homes)
    x, y = guides.placements(n)
    size = app.WINDOWS[guide.level][0]
    moments, signed = prior.response_inputs(tree)
    initial = np.column_stack((prepare.flight(guide)[:, 0], signed))
    meters = np.stack((x/(n-1), y/(n-1), branches.questions(tree)["together"]))
    paths = []
    for field in prior.FIELDS:
        gates = tree.release(field).gates(guide)
        signals = []
        u = initial
        for t in range(1, 2*size+2):
            u = gates[(t-1) % len(gates)] @ u
            p = abs(u)**2
            assert np.max(abs(p.sum(axis=0)-1)) < 1e-8
            rates = meters @ p
            if t > 1:
                signals.append(np.r_[rates[:2].T.ravel(), rates[2, 0]])
        paths.append(np.stack(signals))
    # Position and joint hit on the stopped count, then one visit later.
    matrix = np.column_stack(paths)
    return moments, np.round(np.column_stack((matrix[::2], matrix[1::2])), 9)


def terminal(m, omega, law, answers):
    # Every active source comparison pays both idle prices on HY.
    step = round(np.pi/(2*omega))
    terminal = np.arange(5)*step
    a, b = m[1]*m[:, 0]
    cal = np.array([0, step, prior.GAIN*step, 2, prior.GAIN*2])
    frequency = abs(a+b*np.exp(-1j*omega*(cal[:, None]+terminal)))**2
    holds = 2*np.arange(1, len(law)+1)
    response = abs(a+b*np.exp(-1j*omega*(holds[:, None]+terminal[:4])))**2
    weighted = response*law[:, None]
    return frequency, np.vstack((weighted.sum(axis=0), answers.T @ weighted))


def run(tree):
    level = tree.path.level
    rng = np.random.default_rng(9071611+level)
    moments, answers = targets(tree)
    law = app.dates(level)
    settings = list(app.oscillators())
    # No field labels or magnitudes are needed to decode the bank.
    series = [terminal(*settings[i], law, answers) for i in rng.permutation(len(settings))]
    other = np.stack([x[1] for x in series])
    cal = np.stack([x[0] for x in series])
    m = settings[0][0]
    copied = np.vdot(m[1]*m[:, 0], m[1]*m[:, 0]).real
    return dict(level=level, manifest=guides.route.lens.stream.PIN,
                version=replay.VERSION, arm=app.enrollment(tree.path),
                copies=prior.N, pairs=len(law), missed=prior.draw(rng, 1-law.sum()),
                calibration=prior.draw(rng, cal), scans=prior.draw(rng, other),
                copied=prior.draw(rng, np.full((5, 5), copied)),
                moments=prior.draw(rng, moments))


if __name__ == "__main__":
    for template in trees.trees():
        records.save(f"source_time/motion/simultaneous/L{template.path.level}.json",
                     run(template.line()))
