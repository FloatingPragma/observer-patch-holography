"""Cross-check a complete nominal prefix with the law's own matrix conventions."""

import json
import numpy as np

from ...unison_loom import connection
from ...unison_spindle.law import STEP
from ...unison_weave.law import PLUS, TEST
from .. import response
from . import read


def test_scores():
    result = json.loads((read.HERE / "scores.json").read_bytes())
    rows = list(result["cases"].values())
    assert len(rows) == 12
    assert sum(r["all"]["signs"] for r in rows) == 17229
    assert sum(r["moved"]["signs"] for r in rows) == 16775
    for row in rows:
        assert row["alias_error"] < 1e-12
        assert abs(row["all"]["z"]) < 1.60
        for name in read.NAMES[1:-1]:
            assert row["all"]["advantage"][name] > result["threshold"]


def test_matrix_convention():
    key = "shuttle/L2-240191/quiet"
    pin = json.loads((read.ROOT / "manifest.json").read_bytes())["cases"][key]
    info, tape, hands, _ = read.records.receive(read.ROOT, key, pin)
    width = read.WIDTH
    contrast = tape["lo"][:width] - tape["hi"][:width]
    p, mask, _ = read.predict(info, tape["lab"], contrast)
    start, _, gains, mesh = response.observed(info, tape)
    field = connection.Mesh(info)
    np.testing.assert_array_equal(field.ends, mesh.pair)
    order = response.schedules(info, tape, mesh, start)[1]
    groups = response.layers(mesh.pair, order[:width], mesh.n)
    word = np.tile(PLUS, (mesh.n, 1))
    values = []
    codes = read.records.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    for t, delta in enumerate(contrast):
        word = word @ STEP.T
        c = np.expm1(1j * np.sqrt(connection.S) * delta / 2)[:, None, None]
        pulse = (
            np.eye(5) + c * read.ports.P[mesh.port] + c.conj() * read.ports.Q[mesh.port]
        )
        if t == 0:
            u = pulse.copy()
            electric = np.zeros_like(u)
        for tick, edge in groups:
            e = edge[tick == t]
            i, j = mesh.pair[e].T
            word[i] = (pulse[e] @ word[i, :, None])[..., 0]
            word[j] = (connection.adj(pulse[e]) @ word[j, :, None])[..., 0]
            slot = (tape["lab"][t, i] == j[:, None]).argmax(1)
            code = codes[i, t, slot]
            moving = e[(gains[t, e] != 0) & ((code // 27 + code // 9 % 3) % 2 == 1)]
            a, b = mesh.pair[moving].T
            word[a], word[b] = (
                (connection.adj(u[moving]) @ word[b, :, None])[..., 0],
                (u[moving] @ word[a, :, None])[..., 0],
            )
        chosen = np.flatnonzero(hands[t])
        values.extend(abs((TEST[chosen % 2].conj() * word[chosen]).sum(1)) ** 2)
        word[chosen] = PLUS
        u, electric = field.step(u, electric, gains[t])
    np.testing.assert_array_equal(mask, hands[:width] != 0)
    np.testing.assert_allclose(values, p[:, 0], rtol=0, atol=1e-9)
