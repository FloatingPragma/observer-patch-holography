"""Single-holder test of price transfer and recovery on the two mobile lines."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from . import frozen_end as f

s = f.m.s
UNIT = 10**9


def source(mounted=False):
    return dict(
        **f.m.header(mounted),
        mobile_charge_sha256=sha256(
            Path(f.m.c.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
    )


def readings(data, columns):
    """Vacancy observations on fresh copies at the four matched offsets."""
    g = f.m.c.Positive(data)
    vacant = (g.data[0] == 0).T
    assert np.all(vacant.sum(0) == 1)
    result = []
    states = columns.reshape(-1, 2)
    for links in s.LAYERS:
        v = states @ s.probes()
        p = (abs(v.reshape(-1, 5, 4)) ** 2).sum(1)
        rates = vacant @ p
        assert abs(rates.sum(0) - 1).max() < 1e-9
        result.append(np.rint(UNIT * rates).astype(int).tolist())
        states = g.layer(links) @ states
    return result


def high(p, ratio):
    """Guard the eighth and later prices and the first seven individual P intervals."""
    ids = np.argsort(p)
    assert len(ids) == 4200 and max(ratio) < 0.001
    assert max(80 * ratio[ids[:7]] + 1e-8) < 0.0004
    assert min((p - 80 * ratio - 1e-8)[ids[7:]]) > 4.233
    return np.rint(UNIT * p[ids[:8]]).astype(int).tolist()


def read(mounted=False):
    n = readings(*f.m.c.mobile.lift()[:2])
    p, _, err, gap, ratio, keep = f.m.c.basis()
    assert max(err) < 1e-6 and min(gap) > 3e-5
    assert [k for _, k, _ in keep[:2]] == np.argsort(p)[:2].tolist()
    first = high(p, ratio)
    y = readings(*f.m.c.lift(np.column_stack([v for _, _, v in keep[:2]])))
    return dict(source=source(mounted), unit=UNIT, N=n, P=y, P_uniform=first)


verify = s.replay("N", "P", "P_uniform")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
