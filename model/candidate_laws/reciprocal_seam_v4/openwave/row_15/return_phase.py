"""What happens when the same phase reader also asks for a return?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import phase_price as p

SOURCE = Path(p.__file__).with_suffix(".json")
UNIT = 10**7


def moments():
    tape = json.loads(SOURCE.read_bytes())
    assert tape["unit"] == UNIT
    x, y = (2 * np.array(tape["sweep_ports"]) - UNIT).transpose(1, 0, 2, 3)
    return x, y


def read():
    x, y = moments()
    banks = []
    for wait in (3, 12):
        entries = {}
        for tag, j in (("N_A", 0), ("S", 6)):
            a, b = x[wait - 1, :, j], y[wait - 1, :, j]
            c, d = x[wait + 7, :, j], y[wait + 7, :, j]
            # Complete and returned rates at arm multipliers 1, -1, -i, i.
            rates = []
            for component in (x, y):
                for sign in (1, -1):
                    u, v = a + sign * c, b + sign * d
                    full = 2 * UNIT * (UNIT + sign * component[7, j, j])
                    rates.append([int(full), int(u @ u + v @ v)])
                c, d = d, -c
            entries[tag] = rates
        banks.append(dict(wait=wait, rates=entries))

    flat = {}
    for tag, j in (("P_C", 5), ("S", 6)):
        flat[tag] = []
        for k in (19, 6):
            a, b = x[k - 1, :, j], y[k - 1, :, j]
            flat[tag].append(int(2 * (a @ a + b @ b)))
    return dict(
        phase_price_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        unit=4 * UNIT**2,
        interference=banks,
        flat_returns=flat,
    )


if __name__ == "__main__":
    target = Path(__file__).with_suffix(".json")
    assert read() == json.loads(target.read_bytes())
    print(target.name, "verified")
