"""Extract an auxiliary threshold measured on the same opening as the dipole."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import csr_matrix
from ...chime import sphere
from ...unison_weave.continuity import endpoints
from ..compass import archive, late, diamond
from ..radial import project

HERE = Path(__file__).parent
VIEW = HERE / "view"


def commitments():
    return dict(
        plan=archive.digest(HERE / "PLAN.md"),
        manifest=archive.digest(archive.ROOT / "manifest.json"),
        dipoles=archive.digest(late.ROOT / "hashes.json"),
        labels=archive.digest(archive.HERE / "late.json"),
    )


def cases():
    return [k for k in archive.cases() if k.startswith("L3-")]


def sample(key):
    src = late.ROOT / (key + ".npz")
    pins = json.loads((late.ROOT / "hashes.json").read_bytes())
    groups = json.loads((archive.HERE / "late.json").read_bytes())
    if (
        groups["archive"] != commitments()["dipoles"]
        or pins["view"] != archive.digest(archive.ROOT / "hashes.json")
        or pins["plan"] != archive.digest(archive.HERE / "LATE_PLAN.md")
        or archive.digest(src) != pins["reports"][src.name]
    ):
        raise ValueError("unverified dipoles")
    with np.load(src) as z:
        return z["signal"], z["meters"], groups["starts"][key]


def residual(x, y, raw, change, k):
    variance = 3 * (3 - k @ k)
    if not variance > 0:
        raise ValueError("no independent direction")
    return (raw - change - (y - x) @ k) / np.sqrt(variance)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-10)


def export(root, dest):
    meta = commitments()
    if archive.digest(root / "manifest.json") != meta["manifest"]:
        raise ValueError("unexpected manifest")
    dest.mkdir(exist_ok=False)
    files = {}
    for key in cases():
        x, y, _ = sample(key)
        (info, tape), (copy, other) = late.deliveries(key, root)
        if info != copy:
            raise ValueError("different contact records")
        for k in ("lo", "hi"):
            np.testing.assert_array_equal(tape[k], other[k], strict=True)
        # Home 0's copy, gradient construction and previous closing words.
        frame = project.frame(info)
        s, g = diamond.band(info, frame)
        avg = (tape["lo"][late.FIRST :] + tape["hi"][late.FIRST :]) / 2
        s = s[late.FIRST - 1 :]
        a, b = frame[2].T
        row = (a == 0).astype(int) - (b == 0).astype(int)
        if row @ row != 3:
            raise ValueError("bad incidence")
        u, vals, v = np.linalg.svd(s.T @ x)
        if vals.min() < 1e-6:
            raise ValueError("insufficient frame alignment")
        r = u @ v
        close(s @ r, x)
        close(avg @ g @ r, y)
        raw = avg @ row
        k = row @ g @ r
        change = sphere._codes(info)[0, 2::3].astype(int) // 3 % 3
        change = change[late.FIRST - 1 : -1] - info["initial_loads"][0]
        z = residual(x, y, raw, change, k)
        # Home 1279's copy, local incidence and incoming opening words.
        slots, signs = endpoints(copy)
        n = len(slots)
        d = csr_matrix(
            (signs.ravel(), (np.repeat(np.arange(n), 3), slots.ravel())),
            shape=(n, len(a)),
            dtype=float,
        )
        lam, w = np.linalg.eigh((d @ d.T).toarray())
        if not lam[4] > lam[3] > 1e-6:
            raise ValueError("missing gap")
        h = d.T @ (w[:, 1:4] / np.sqrt(lam[1:4]))
        axis = d.getrow(0).toarray()[0]
        orth = axis - h @ (h.T @ axis)
        reads = (other["lo"][late.FIRST :] + other["hi"][late.FIRST :]) / 2
        delta = (
            sphere._codes(copy)[:, 3 * late.FIRST :: 3].T.astype(int) // 27
            - copy["initial_loads"]
        )
        close(delta[:, 0], change)
        close(reads @ axis, raw)
        close(orth @ h, np.zeros(3))
        prior = delta @ (w[:, 1:4] / np.sqrt(lam[1:4]))
        independent = (reads @ orth - delta[:, 0] + prior @ (h.T @ axis)) / (
            np.sqrt(3) * np.linalg.norm(orth)
        )
        close(independent, z)
        path = dest / (key + ".npz")
        np.savez_compressed(path, opening=raw, origin=change, projection=k)
        files[path.name] = archive.digest(path)
        print(key, len(z), flush=True)
    (dest / "hashes.json").write_text(
        json.dumps(dict(**meta, files=files), indent=1) + "\n"
    )


def inputs(view=VIEW):
    hashes = json.loads((view / "hashes.json").read_bytes())
    files = hashes.pop("files")
    if hashes != commitments() or list(files) != [k + ".npz" for k in cases()]:
        raise ValueError("wrong openings or groups")
    for key in cases():
        x, y, ref = sample(key)
        path = view / (key + ".npz")
        if archive.digest(path) != files[path.name]:
            raise ValueError("changed auxiliary readings")
        with np.load(path) as src:
            z = residual(x, y, src["opening"], src["origin"], src["projection"])
        if not len(z) == ref["last"] - ref["first"] + 1 or not np.isfinite(z).all():
            raise ValueError("wrong report")
        yield key, x, y, z, ref


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
