"""Replay both source orientations, work banks and joint receiver tests."""

import json

from . import banks, joint, predict, read


def replay():
    data = banks.sample()
    fitted = read.analyse(data)
    plans = predict.forecast(fitted)
    control = banks.sample(even=1/108, seed=967)
    return dict(records=data, fitted=fitted, predictions=plans, observed=joint.sample(plans),
                added_cost=dict(records=control, fitted=read.analyse(control)))


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
