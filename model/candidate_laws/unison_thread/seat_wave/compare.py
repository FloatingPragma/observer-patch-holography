"""Can switching the hand trigger back to Shuttle change these readings?"""

import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from ...unison_shuttle import records, law as shuttle
from ...unison import versions
from ..local_signal.feedback import full_digest
from . import settle as s

KEYS = ("1892001", "1932001", "1932004", "1942002")


def case(job):
    kernel, _, key, seed = job
    older = shuttle.simulate(2, seed, 0, late=True)
    if kernel is not None:
        run = shuttle.settle(2, seed, kernel)
        s.s.check_replay(run, older)
        older = run
    versions.audit(*older)
    newer = s.s.law.simulate(2, seed, late=True)
    paths = [s.settle.VIEW / "manifest.json", s.FUTURE, s.FILTER]
    target = next(
        data[key]
        for data in (json.loads(p.read_bytes())["cases"] for p in paths)
        if key in data
    )
    if full_digest(newer) != target["full"]:
        raise ValueError("Thread settlement")
    seals = []
    for i, v in enumerate([0, 319]):
        a, t, z, receipt = records.deliver(*older, v)
        b, u, y, check = s.s.law.deliver(*newer, v)
        if a != b or "seed" in a or check != target["seals"][i] or t.keys() != u.keys():
            raise ValueError("different load delivery")
        for name in t:
            np.testing.assert_array_equal(t[name], u[name], strict=True)
        if np.array_equal(y, z) or receipt["active_sha256"] == check["active_sha256"]:
            raise ValueError("inactive control")
        seals.append(receipt)
    if seals[0]["active_sha256"] != seals[1]["active_sha256"]:
        raise ValueError("different active records")
    return key, dict(
        full=full_digest(older),
        seals=seals,
        writes=a["passes"],
        shuttle_reads=int(np.count_nonzero(z)),
        thread_reads=int(np.count_nonzero(y)),
        changed=int(np.count_nonzero(y != z)),
    )


def generate(repo):
    with TemporaryDirectory() as tmp:
        root = Path(tmp) / "shuttle"
        pin = s.filter_pin() | {
            "check": "Shuttle on the four rejected openings",
            "implementation": s.s.digest(Path(shuttle.__file__)),
        }
        s.s.repeat.generate(repo, root, {k: int(k) for k in KEYS}, pin, task=case)
        print((root / "manifest.json").read_text(), end="")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
