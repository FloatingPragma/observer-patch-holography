"""Emit an input and outcome replay, including failed transfers and counted flags."""

import json

from ..internal_charge.balance import clock
from . import background, fringes, identity, impulse, local, meter, response, work
from .bank import Bank
from .release import Release
from .source import Source


def run():
    records, stores = Source(fork=True).survey()
    s = Release(fork=True)
    b = Bank(s)
    full = Bank(Release(fork=True, full=True))
    return dict(clock=clock(), sites=records.tolist(), parking=stores.tolist(),
                alternatives=identity.alternatives(), turns=full.turns(),
                scales=[full.weigh(i) for i in range(2)],
                exchange=[full.exchange(j) for j in range(3)], packet=b.spread(),
                returns=fringes.sample(s), background=background.compare(2),
                prediction=background.transfer(), impulse=impulse.sample(),
                local=local.sample(b), response=response.sample(),
                addition=work.measure(meter.Contact(b)),
                withdrawal=work.measure(meter.Contact(b, hole=True)))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, sort_keys=True))
