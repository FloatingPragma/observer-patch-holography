"""One unannounced pairing among five on the ten and on the mobile vacancy."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from . import spare_rank as r

s, m = r.s, r.m
ROUND = ("123456", "132546", "142635", "152436", "162345")
END = 40


def pairs(code):
    return [
        (int(i) - 1, int(j) - 1) for i, j in zip(code[::2], code[1::2], strict=True)
    ]


def detector(swaps):
    a = np.eye(5)
    total = np.zeros_like(a)
    for entry in ROUND:
        b = a.copy()
        for i, j in pairs(entry):
            t = swaps[i]
            for k in range(i + 1, j):
                t = swaps[k] @ t @ swaps[k]
            b = b @ ((a + t) / 2)
        total += b
    return total / 5


def record(v, effect):
    x = v.reshape(-1, 5, 4)
    y = (effect @ x).reshape(-1, 4)
    return r.rates(x.reshape(-1, 4).conj().T @ y)


def read(mounted=False):
    g = s.Guide()
    effect = detector(g.signs)
    frames = r.f.four()
    ten = s.wiring(mounted)
    route = m.route(11, mounted)
    assert route["holders"][1:] == ten["holders"]
    assert route["priorities"][1:] == ten["priorities"]
    data = m.sector(11)[0]
    w, _, _, cuts = data
    np.testing.assert_array_equal(w[w[:, 0] == 0, 1:], g.data[0])
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    eye = np.eye(5)
    tr = [(eye + t - 1j * (eye - t)) / 2 for t in g.signs]
    gates = [m.gate(k, data, tr) for k in range(10)]
    v = np.zeros((len(w), 5, 4), complex)
    v[w[:, 0] == 0] = frames[0].reshape(-1, 5, 4)
    moved = w[:, 0] != 0
    release = []
    for n in range(END + 1):
        release.append(
            dict(
                count=n,
                even=record(v, effect),
                filled=r.rates(r.gram(v[moved])),
                both=record(v[moved], effect),
            )
        )
        if n < END:
            v *= phase
            for k in route["layers"][n % len(route["layers"])]:
                gates[k](v)
    return dict(
        ten=ten,
        eleven=route,
        floor_sha256=sha256(
            Path(r.f.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        unit=s.UNIT,
        matchings=list(ROUND),
        occupied=[record(v, effect) for v in frames],
        spare=release,
    )


verify = s.replay("occupied", "spare")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
