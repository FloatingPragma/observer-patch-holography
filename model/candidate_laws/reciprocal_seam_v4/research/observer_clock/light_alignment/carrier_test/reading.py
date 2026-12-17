"""Print the predictions, synthetic signs, calibration and control readings."""

import json

from ..joint_price import bath, ground
from . import controls, flight, records


def compare():
    data = bath.field()
    contacts = []
    for side, (root, tip) in enumerate(bath.LINKS):
        b = bath.booking(data, (side,))
        line = ground.solve(b, 10, 5)
        bound = flight.forecast(line)
        route = flight.route(line, root)
        slow = flight.route(ground.solve(b, 10, 5, bath.G/2), tip)
        contacts.append(dict(address=[root, tip], lower=bound.tolist(), standard=route,
                             half_rate=slow, signs=records.replay(route, root)))
    return dict(manifest_sha256=bath.source.waves.step.PIN, contacts=contacts,
                stored_ceilings=controls.limits(), separate=controls.parallel(),
                count_errors=[records.HOME_ERROR, records.CUT_ERROR])


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
