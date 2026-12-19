"""Re-score the sealed extracts and check that the forecast never sees the answer."""

import base64
import hashlib
import json
import zlib
import numpy as np
import pytest
from . import audit, packet, read, run, wait


def check(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            check(x[k], y[k])
    elif isinstance(x, list):
        for i, j in zip(x, y, strict=True):
            check(i, j)
    elif isinstance(x, float):
        assert x == pytest.approx(y, rel=1.0e-6, abs=1.0e-6)
    else:
        assert x == y


@pytest.mark.parametrize(
    "mod,file", [(read, "result"), (wait, "wait"), (audit, "audit")]
)
def test_reports(mod, file):
    expected = json.loads((run.HERE / (file + ".json")).read_bytes())
    check(mod.report(), expected)


def test_blind_inputs():
    # Erase both home copies of each fork transaction and drop all later writes.
    info, tape, _ = packet.receive("AXW2")
    words = read.response.sphere._codes(info).reshape(320, -1, 3)[:, :14].copy()
    for i, j in ((53, 61), (53, 134), (61, 53), (134, 53)):
        (slot,) = np.flatnonzero(tape["lab"][13, i] == j)
        words[i, 13, slot] = 255
    raw = words.tobytes()
    prefix = {
        k: info[k] for k in ("level", "faces", "neighbors", "ballots", "partners")
    }
    prefix.update(
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=hashlib.sha256(raw).hexdigest(),
    )
    truncated = dict(lo=tape["lo"][:1], hi=tape["hi"][:1], lab=tape["lab"][:14])
    ref = read.source(prefix, truncated)
    for arm in ("A", "AX", "A2", "AX2", "AW2", "AXW2"):
        trial = read.source(*packet.receive(arm)[:2])
        assert ref[0] == trial[0]
        for x, y in zip(ref[1:], trial[1:], strict=True):
            np.testing.assert_array_equal(x, y)
    ref[-1][-1, 222] = -1
    with pytest.raises(ValueError, match="revealed fork"):
        read.predict(*ref, 222)


def test_wrong_priority_fails():
    info, tape, hands = packet.receive("A2")
    tape["close"][[0, 1]] = tape["close"][[1, 0]]
    with pytest.raises(AssertionError):
        audit.validate("A2", info, tape, hands)
