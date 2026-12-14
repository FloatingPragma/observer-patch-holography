"""Do localized action responses change when the measured currents coincide?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import shell_signs as ss
from . import stress_balance as sb

OUT = Path(__file__).with_suffix(".json")
pack = sb.pack


def probe(layers, origin, sign):
    v = np.zeros(243)
    v[81], v[3] = 1, sign
    if origin:
        v = layers[0].conj().T @ v[sb.MIRROR]
    rho = np.outer(v, v.conj()) / 2
    if origin:
        rho = layers[0] @ rho @ layers[0].conj().T
    rows = []
    controls = []
    for h in (origin, 1 - origin):
        raw, r, q, p, hist = sb.readouts(rho, layers, h)
        slots = hist[:, -3:].sum(axis=1)
        # Slots are ordered from the active end. Recover the five readings
        # independently of first replies and the central odd via its sign.
        direct = np.array(
            [
                2 * slots[0],
                slots[1] + 2 * slots[2],
                slots[3] + 2 * slots[4],
                slots[5] + 2 * slots[6],
                2 * slots[7],
            ]
        )
        assert abs(q[:: 1 - 2 * h] - direct).max() < 1e-12
        d = p[2 - h]
        assert abs(d - slots[3]) < 1e-12
        controls.append((direct[3] + direct[4]) / 2 - 3 * d / 4)
        rows.append(
            dict(replies=pack(raw), repeat=pack(r[2 - h]), slots=pack(slots), q=pack(q))
        )
        if h == origin:
            _, currents, forces, _ = sb.step(q, p, h)
            before = q
        else:
            assert abs(q - before + np.diff(currents)).max() < 1e-12
        rho = layers[h] @ rho @ layers[h].conj().T
    return dict(
        stops=rows,
        flow=pack(currents),
        force=pack(forces),
        control=pack(np.mean(controls)),
    )


def read():
    _, layers = sb.r.f.st.src.inputs()
    data = json.loads(ss.OUT.read_bytes())
    assert data["chart"] == sb.r.f.st.src.shared_relays.preparation(4)
    return dict(
        unit=sb.UNIT,
        chart=data["chart"],
        shell_signs_sha256=sha256(ss.OUT.read_bytes()).hexdigest(),
        phases={
            name: {
                k: probe(layers, h, sign) for k, sign in (("plus", 1), ("minus", -1))
            }
            for h, name in enumerate(["A", "B"])
        },
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
