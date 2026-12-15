"""Emit the full source, work, charge, motion and exchange records."""

import json

from . import audit, balance, exchange, flight, orientation, receiver, return_line, source


def replay():
    account = balance.sample()
    angular = orientation.forecast()
    return dict(account=account, independent=receiver.sample(account),
                reduction=[audit.reduction(source.Pair(**changes), 0)
                           for changes in ({}, {"sign": -1}, {"graded": False})],
                rotations=audit.sample(account), motion=flight.sample(account),
                reversal=return_line.sample(account), ties=return_line.controls(),
                orientation=angular, exchange=exchange.sample(angular))


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
