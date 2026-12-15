"""Print independent work, motion and terminal records and the changed-law controls."""

import json

import numpy as np

from ..charged_tip import tip
from ..chart_links import source
from . import balance, contacts, controls, delay, local, prediction, push, terminals


def replay():
    current = push.sample()
    battery = prediction.colour()
    local_plan = prediction.predict(current, battery)
    cases = [(f, j) for f in push.FIELDS for j in (4, 5)]
    return dict(preparation=source.prepare()[1], delay=delay.replay(),
                filters=[tip.cool(f=f)[1] for f in push.FIELDS],
                terminals=[terminals.census(f, j) for f, j in cases],
                signs=[contacts.reading(np.r_[tip.cool(f=f)[0], np.zeros(contacts.N)], f=f) for f in push.FIELDS],
                spectra=[contacts.audit(p, f, j) for f, j in cases
                         for p in (contacts.ORIGIN, (.125, .25, -.375))],
                current=current, prediction=push.forecast(current),
                balance=balance.sample(), colour=battery, local_prediction=local_plan,
                local=local.sample(local_plan), controls=controls.audit())


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
