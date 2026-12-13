"""Which reversal signs occur on C after the proper calendar change?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import clock_alias as clock
from ..row_13 import filtered_split as f
from ..row_13 import protected_split as p
from ..row_13.joint_rates import replay
from ..transfer import calendar


def support(w):
    """Trace of reversal after the two layers requires this intermediate word."""
    rev = w[:, ::-1]
    y = np.empty_like(w)
    y[:, 0] = rev[:, 0]
    ok = np.ones(len(w), bool)
    for j in range(11):
        s = rev if j % 2 else w
        y[:, j + 1] = s[:, j] + s[:, j + 1] - y[:, j]
        ok &= (y[:, j] == s[:, j]) | (y[:, j] == s[:, j + 1])
    return ok & (y[:, -1] == rev[:, -1])


def mirror(data):
    w, stride, words, cuts = data
    ix = words.searchsorted(w[:, ::-1] @ stride)
    np.testing.assert_array_equal(w[ix], w[:, ::-1])
    np.testing.assert_array_equal(cuts[ix, :-1], -cuts[:, -2::-1])
    turns = p.e.m.colour()
    r = np.eye(5)
    for stop in range(5, 0, -1):
        for turn in turns[:stop]:
            r = turn @ r
    np.testing.assert_allclose(r @ r, np.eye(5), atol=1e-13, rtol=0)
    for a, b in zip(turns, turns[::-1], strict=True):
        np.testing.assert_allclose(r @ a, b @ r, atol=1e-13, rtol=0)
    return lambda x: r @ x[ix]


def read(mounted=False):
    route = p.e.m.route(12, mounted)
    raw = Path(clock.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    assert all(ref[k] == value for k, value in route.items())
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    assert route["layers"] == list(map(list, p.LAYERS))
    data, launch = p.layout()
    a = p.prepare(data, launch)[0]
    c = f.fourth_frame(data, f.filter_frame(data, a))
    cal = calendar.signed_calendar(data, p.LAYERS)
    reverse = mirror(data)
    step = p.advance(data)

    def plus(v, aligned):
        x = v.reshape(-1, 5, 6)
        if aligned:
            x = cal.transform(x)
        y = ((x + reverse(x)) / 2).reshape(-1, 6)
        return clock.encode(p.measure((y.conj().T @ y)[None])[0])

    live = c.copy()
    for j in range(4):
        step(live, j)
    np.testing.assert_allclose(
        cal.transform(live.reshape(-1, 5, 6)),
        cal.sweep(cal.transform(c.reshape(-1, 5, 6))),
        rtol=0,
        atol=1e-13,
    )
    return dict(
        **route,
        manifest=ref["manifest"],
        clock_sha256=sha256(raw).hexdigest(),
        unit=p.UNIT,
        aligned=plus(c, True),
        repeated=plus(live, True),
        bare=plus(c, False),
        bare_repeated=plus(live, False),
    )


verify = replay("aligned", "repeated", "bare", "bare_repeated")

if __name__ == "__main__":
    p.e.cli(read, __file__, verify=verify)
