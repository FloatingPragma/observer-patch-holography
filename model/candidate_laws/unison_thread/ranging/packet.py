"""Compact signed contacts from the two certified 157 deliveries, no simulated arms."""

import json
from pathlib import Path
import sys

import numpy as np
from ...chime import sphere
from ...unison.candidate import appointments
from ..compass import archive, late

HERE = Path(__file__).parent
VIEW = HERE / "view"


def keys():
    return [k for k in archive.cases() if k.startswith("L3-")]


def pins():
    return dict(
        manifest=archive.digest(archive.ROOT / "manifest.json"),
        labels=archive.digest(archive.HERE / "late.json"),
        plan=archive.digest(HERE / "PLAN.md"),
        receivers=[0, 1279],
    )


def extract(head, info, tape):
    if len(info["faces"]) != 1280 or any(
        info[k] != head[k] for k in ("faces", "partners", "neighbors", "initial_loads")
    ):
        raise ValueError("different sphere")
    if not (
        np.isfinite(tape["lo"]) & np.isfinite(tape["hi"]) & (tape["lo"] != tape["hi"])
    ).all():
        raise ValueError("bad offers")
    return dict(
        words=sphere._codes(info).reshape(1280, -1, 3).transpose(1, 0, 2).copy(),
        peers=tape["lab"].astype("<u2"),
        first=np.packbits(tape["lo"] > tape["hi"], axis=1),
    )


def export(root, dest):
    meta = pins()
    if archive.digest(root / "manifest.json") != meta["manifest"]:
        raise ValueError("wrong archive")
    dest.mkdir(parents=True, exist_ok=False)
    files = {}
    for key in keys():
        head, _ = archive.inputs(key)
        for i, (info, tape) in enumerate(late.deliveries(key, root)):
            block = extract(head, info, tape)
            if not i:
                data = block
            else:
                for k, x in data.items():
                    np.testing.assert_array_equal(block[k], x, strict=True)
            del info, tape
        if i != 1:
            raise ValueError("missing receiver")
        path = dest / (key + ".npz")
        np.savez_compressed(path, **data)
        files[key] = archive.digest(path)
        print(key, path.stat().st_size, flush=True)
    (dest / "hashes.json").write_text(
        json.dumps(dict(**meta, files=files), indent=1) + "\n"
    )


def read(key, view=VIEW):
    """Check both endpoint copies, load continuity and every measured split."""
    hashes = json.loads((view / "hashes.json").read_bytes())
    files = hashes.pop("files")
    path = view / (key + ".npz")
    if hashes != pins() or list(files) != keys() or archive.digest(path) != files[key]:
        raise ValueError("changed extract")
    info, short = archive.inputs(key)
    with np.load(path) as f:
        words, peers = f["words"], f["peers"]
        first = np.unpackbits(f["first"], axis=1).astype(bool)
    t = archive.cases()[key]["writes"]
    if (
        words.shape != peers.shape
        or words.shape != (t, 1280, 3)
        or first.shape != (t, 1920)
    ):
        raise ValueError("wrong dimensions")
    np.testing.assert_array_equal(
        words[:22].transpose(1, 0, 2).reshape(1280, -1), sphere._codes(info)
    )
    np.testing.assert_array_equal(peers[:22], short["lab"])
    np.testing.assert_array_equal(first[:22], short["lo"] > short["hi"])
    np.testing.assert_array_equal(words[0, :, 0] // 27, info["initial_loads"])
    np.testing.assert_array_equal(words[:-1, :, -1] // 3 % 3, words[1:, :, 0] // 27)
    np.testing.assert_array_equal(words[:, :, :-1] // 3 % 3, words[:, :, 1:] // 27)
    base = appointments(info)
    a, b = np.asarray(base[1])[np.argsort(base[2])].T
    address = np.full((1280, 1280), -1, dtype=int)
    address[a, b] = address[b, a] = np.arange(len(a))
    if (a >= b).any() or (words > 80).any():
        raise ValueError("bad orientation or digits")
    for lab, codes, winners in zip(peers, words, first, strict=True):
        i = (lab[a] == b[:, None]).argmax(1)
        j = (lab[b] == a[:, None]).argmax(1)
        if not ((lab[a, i] == b) & (lab[b, j] == a)).all():
            raise ValueError("missing contact")
        c = codes[a, i]
        left, right = c // 27, c // 9 % 3
        total = left + right
        x = total // 2 + (total % 2) * winners
        y = total - x
        if not (
            (c % 9 == 3 * x + y) & (codes[b, j] == 27 * right + 9 * left + 3 * y + x)
        ).all():
            raise ValueError("bad paired contact or offer")
    return words, peers, first, address


if __name__ == "__main__":
    export(Path(sys.argv[1]), Path(sys.argv[2]))
