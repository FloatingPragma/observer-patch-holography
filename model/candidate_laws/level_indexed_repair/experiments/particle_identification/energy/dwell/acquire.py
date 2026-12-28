"""Propagate the commissioned radial source and replay the funded resident encoder."""

import json
from pathlib import Path
import sys
import zlib
from base64 import b64decode

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from read import HERE, LAW, chamber, opening

sys.path.insert(0, str(HERE.parent))
from meter import original_radial

sys.path.insert(0, str(LAW / "experiments/outer_binding"))
from carrier import capture


def prepare(angular):
    r, d, link = original_radial(angular)
    off = np.full(len(r) - 1, link)
    _, v = eigh_tridiagonal(d, off, select="i", select_range=(0, 0))
    return r, diags((off, d, off), (-1, 0, 1), format="csr"), v[:, 0]


def signal(H, state, t, shift=0):
    evolved = expm_multiply(
        (-1j * t) * (H + shift * diags([np.ones(len(state))], [0])), state
    )
    return float(-chamber.GAIN * np.vdot(state, evolved).imag)


def run():
    old = opening()
    r, Hp, mode = prepare(1)
    _, Hs, _ = prepare(0)
    raw = []
    for setting in old["settings"]:
        kind, number = setting.split("/")
        q = int(number)
        if kind == "bound":
            H, state = Hp, mode * np.exp(1j * q * r)
        else:
            H = Hs
            state = np.zeros(len(r), dtype=complex)
            if kind == "pair":
                state[31:33] = 1 / np.sqrt(2)
                state *= np.exp(1j * q * r)
            else:
                assert kind == "site"
                state[q - 1] = 1
        raw.append([signal(H, state, t) for t in (chamber.T, chamber.T / 2)])
    absolute = json.loads((HERE / "branches.json").read_bytes())
    words = chamber.decode(old["books"]["Bea"])
    c = np.cos(np.array([chamber.T, chamber.T / 2]) / 2)
    for name, scale in (("one", 1), ("two", c), ("three", c * c)):
        value = (np.array(raw) * scale).ravel()
        assert np.array_equal(np.rint(value), words)
        assert float(np.min(0.5 - abs(value - words))) > 0.001
        assert np.isclose(
            np.min(0.5 - abs(value - words)),
            absolute["shortDelay"][name]["minCodeMargin"],
            atol=1e-7,
        )
    fresh = json.loads((HERE / "dwell-books.json").read_bytes())
    design = {
        "blank": (),
        "one": ((0, 1),),
        "two": ((-0.5, 0.5), (0.5, 0.5)),
        "three": ((-1, 0.25), (0, 0.5), (1, 0.25)),
    }
    for label, sectors in design.items():
        value = sum(
            w * signal(Hp, mode.astype(complex), 4, shift) for shift, w in sectors
        )
        word = int(np.rint(value))
        measured = capture(202, [word], old["books"])
        expected = fresh["exposures"][label]
        assert word == expected["signedWord"]
        acquired = expected["acquisition"]
        assert measured["nativeJournalSHA256"] == acquired["nativeJournalSHA256"]
        assert measured["paid"] == acquired["paid"]
        for who in ("Ada", "Bea"):
            assert zlib.decompress(
                b64decode(measured["books"][who]["compactBook"])
            ) == zlib.decompress(b64decode(acquired["books"][who]["compactBook"]))
    print(
        "Dwell: source, 28 short words, four native journals and both receiver pages replayed."
    )


if __name__ == "__main__":
    run()
