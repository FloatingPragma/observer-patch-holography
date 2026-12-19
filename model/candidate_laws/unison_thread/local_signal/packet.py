"""Verify receipts and reciprocal words before scoring any local prediction."""

from io import BytesIO
import json
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo

import numpy as np
from . import settle as s


def pack(folder, view, book=s.BOOK):
    view.mkdir(exist_ok=False)
    (view / "manifest.json").write_bytes((folder / "manifest.json").read_bytes())
    with ZipFile(view / "recordings.zip", "w") as dest:
        for k in book:
            name = k + ".npz"
            dest.writestr(ZipInfo(name), (folder / name).read_bytes())


def contact(labels, words, partner):
    hit = labels == np.asarray(partner)[..., None]
    if np.any(hit.sum(-1) != 1):
        raise ValueError("missing slot")
    idx = hit.argmax(-1)
    return idx, np.take_along_axis(words, idx[..., None], axis=-1)[..., 0]


def verify(homes, word, lab, offers):
    if (
        word.shape != lab.shape
        or word.shape[:-1] != offers.shape[:-1]
        or np.any(word > 80)
        or not np.isfinite(offers).all()
    ):
        raise ValueError("shape or value")
    if np.any(offers[..., 0] == offers[..., 1]):
        raise ValueError("tie")
    old, peer, new, other = [(word // n) % 3 for n in [27, 9, 3, 1]]
    np.testing.assert_array_equal(old[..., 1:], new[..., :-1])
    np.testing.assert_array_equal(old + peer, new + other)
    _, raw = contact(lab, word, np.roll(homes, -1, axis=-1))
    _, back = contact(lab, word, np.roll(homes, 1, axis=-1))
    a, b, c, d = [raw // n % 3 for n in [27, 9, 3, 1]]
    win = (offers[..., 0] > offers[..., 1]) ^ (homes > np.roll(homes, -1, axis=-1))
    np.testing.assert_array_equal(c, (a + b + win) // 2)
    np.testing.assert_array_equal(
        27 * b + 9 * a + 3 * d + c, np.roll(back, -1, axis=-1)
    )


def load(view=s.ROOT):
    meta = json.loads((view / "manifest.json").read_bytes())
    if list(meta["cases"]) != list(s.BOOK) or any(
        meta[k] != v for k, v in s.pin().items() if k != "numpy"
    ):
        raise ValueError("changed booking")
    with ZipFile(view / "recordings.zip") as archive:
        if archive.namelist() != [k + ".npz" for k in s.BOOK]:
            raise ValueError("different trial list")
        for name, (level, _) in s.BOOK.items():
            info = meta["cases"][name]
            a, b = info["seals"]
            t = info["writes"]
            raw = archive.read(name + ".npz")
            if (
                s.sha256(raw).hexdigest() != info["file"]
                or a["active_sha256"] != b["active_sha256"]
                or [a["receiver"], b["receiver"]] != [0, 20 * 4**level - 1]
                or a["last_repair"] != t
                or b["last_repair"] != t
            ):
                raise ValueError("bad delivery")
            with np.load(BytesIO(raw)) as z:
                p = dict(z)
            if (
                len(p["word"]) != t
                or p["readings"].shape != (min(1, t), 12, 4)
                or not np.isfinite(p["readings"]).all()
            ):
                raise ValueError("changed length")
            homes = s.rings(level)[0]
            verify(homes[0], p["word"], p["lab"], p["offers"])
            verify(homes, p["first_word"], p["first_lab"], p["first"])
            for small, big in [
                ("word", "first_word"),
                ("lab", "first_lab"),
                ("offers", "first"),
            ]:
                np.testing.assert_array_equal(p[small][:1], p[big][:, 0])
            yield level, info, p


if __name__ == "__main__":
    pack(*map(Path, sys.argv[1:]))
