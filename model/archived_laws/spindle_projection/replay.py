"""Independent full Python replay for the modified memory and receipt checks."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from model.candidate_laws.unison_shuttle.archive_draws import Draws
from model.candidate_laws.unison_loom import archive_math, law as loom
from model.candidate_laws.unison_spindle import law as spindle
from model.candidate_laws.unison_spindle.relative_orientation import panel
from model.candidate_laws.unison_weave.law import TEST
from .generate import ARMS, KEYS


def update(word, axis, sign):
    """Apply the spectral projections, using the analyzer ray for plus."""
    remain = word - (word * axis.conj()).sum(axis=1, keepdims=True) * axis
    keep = np.where((sign > 0)[:, None], axis, remain)
    norms = np.linalg.norm(keep, axis=1, keepdims=True)
    if not (np.isfinite(norms) & (norms > 0)).all():
        raise ValueError("impossible sign")
    return keep / norms


class Retain(spindle.Spindle):
    def read(self, ask):
        before = self.word[ask]
        signs = super().read(ask)
        self.word[ask] = update(before, TEST[self.basis[ask].astype(int)], signs[ask])
        return signs


def independent(root, key):
    """Only this audit accesses the preparation seed."""
    folder = root / "projection" / "records" / key
    seed = int(key.split("-")[1])
    log, tape, versions = loom.simulate(
        2, seed, exchange=Retain, hand_stream=638, draws=Draws(np.random.PCG64(seed))
    )
    if log != json.loads((folder / "home.json").read_bytes()):
        raise ValueError("different Python settlement")
    for name, obj in (("pass", tape), ("versions", versions)):
        with np.load(folder / (name + ".npz")) as stored:
            if set(stored.files) != set(obj):
                raise ValueError("packet fields")
            for k, v in obj.items():
                np.testing.assert_array_equal(
                    v, stored[k], strict=True, err_msg=key + " " + k
                )
    loom.versions.audit(log, tape, versions)


def matched(root, key):
    packets = {}
    rows = {}
    for arm in ARMS:
        rows[arm], packets[arm] = panel.receive(root / arm, key)
    info, tape, signs = packets["projection"]
    if "seed" in info or set(info["final_loads"]) >= {0, 2}:
        raise ValueError("seed leak or absent consent")
    for arm in ARMS[1:]:
        other, data, marks = packets[arm]
        if info != other or tape.keys() != data.keys():
            raise ValueError("different ordinary histories")
        for field in tape:
            np.testing.assert_array_equal(tape[field], data[field], strict=True)
        np.testing.assert_array_equal(signs != 0, marks != 0)
    np.testing.assert_array_equal(signs[:1], packets["spindle"][2][:1])
    return rows, packets


def manifests(rows, root=None):
    if list(rows) != KEYS:
        raise ValueError("incomplete panel")
    pins = {}
    for arm in ARMS:
        payload = (
            json.dumps(
                {key: r[arm] for key, r in rows.items()}, sort_keys=True, indent=2
            )
            + "\n"
        ).encode()
        pins[arm] = sha256(payload).hexdigest()
        if root is not None:
            (root / arm / "manifest.json").write_bytes(payload)
    return pins


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("ldc", type=Path)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    with archive_math.arithmetic(opt.ldc / "docs/kernel"):
        rows = {}
        for key in KEYS:
            independent(opt.root, key)
            rows[key], _ = matched(opt.root, key)
            print(key, flush=True)
        print(manifests(rows, opt.root))
