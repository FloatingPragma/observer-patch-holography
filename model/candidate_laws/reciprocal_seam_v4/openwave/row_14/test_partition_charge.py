"""Distinguish a sharp outside label and a partial signal from sharp species."""

import json
from pathlib import Path

import numpy as np

from . import partition_charge as p


BANK = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())


def test_all_charge_readers():
    p.verify(p.read(), BANK)
    assert len(BANK["stops"]) == 4
    for row in BANK["stops"]:
        d = {k: np.asarray(v) / BANK["unit"] for k, v in row.items()}
        assert (d["min_amplitude"] - 1e-5) ** 2 > 1e-7 and d["min_amplitude"] > 1e-5
        assert d["max_subset"] + 1e-5 < 0.855
        assert 1 - (d["common_subset"] - 13e-5) / 2 < 0.852
        assert 0.5 + d["signal_norm"] / np.sqrt(8) + 1e-5 < 0.929
        assert d["lower"][0] > 0.030 + 1e-5 and d["upper"][0] > 0.035 + 1e-5
        assert sum([d["lower"][1], 1e-5]) < 0.438 and d["upper"][1] + 1e-5 < 0.370


def test_partial_signal_and_external_control():
    w = p.s.p.e.m.sector(10)[0][0]
    assert len(w) == 1260
    q = np.asarray(p.s.p.e.m.Q)[w]
    assert not q.sum(1).any()
    assert set(q[:, :9].sum(1)) == {-1, 0, 3}
    # Different sharp layouts with the same colour preparation give
    # certainty about the charge on the first nine.
    assert set(q[w[:, 9] == 5, :9].sum(1)) == {3}
    assert set(q[w[:, 9] == 4, :9].sum(1)) == {0}
    # In-band orthogonal launches maximize the contrast for one end bit.
    x = p.f.four()[0]
    y = x[np.repeat(w[:, 9] == 1, 5)]
    lo, _, _, hi = np.linalg.eigvalsh(y.conj().T @ y)
    assert (1 + hi - lo) / 2 - 1e-5 > 0.638
