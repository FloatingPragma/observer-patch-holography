"""Emit calibrated detector counts and the independent site and supply tests."""

import json

from . import balance, cell, law, many, motion, prepare, sites, store, vertex, wires


def replay():
    transfer = store.sample()
    paid = {name: balance.audit(name, row["peak"]["range"])
            for name, row in transfer["rows"].items()}
    prediction = motion.sample()
    return dict(ports=vertex.audit(), difference=vertex.sample(), bands=law.survey(),
                occupancy=many.check(), wires=wires.census(),
                frame=prepare.survey(), small=prepare.occupied_replay(),
                transfer=transfer, balances=paid, offset=store.sample(offset=1/36),
                motion=prediction, held=sites.test_forecast(prediction),
                diagonal=motion.spin(), reversed_diagonal=motion.spin(-1),
                cell=cell.audit())


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
