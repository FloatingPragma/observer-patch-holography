"""Extract only prior local readings and separate answers from verified receipts."""

from functools import lru_cache
from pathlib import Path
import json
import sys

import numpy as np

from ..first_move.settings import isolated, appointments
from ..local_signal import one_home, settle
from .. import law, run

HERE = Path(__file__).parent
PLAN = "d3d60bdb948a1a6d9507defa1a4d9c2580599dc86ac3c3b054fafc23a091ca91"
digest = settle.digest


@lru_cache(None)
def chart():
    faces = settle.reader.sphere.sphere(3).tolist()
    adj = settle.reader.sphere.adjacency(faces)
    mesh = settle.reader.layout(
        dict(level=3, faces=faces, partners=list(map(sorted, adj)))
    )
    edges = np.argsort(mesh.pair.ravel(), kind="stable").reshape(-1, 3) // 2
    partners = mesh.pair[edges].sum(2) - np.arange(len(faces))[:, None]
    signs = np.where(partners > np.arange(len(faces))[:, None], 1, -1)
    coeff = {}
    for corners, group, neg in mesh.rings:
        for v, row, rev in zip(corners, group, neg, strict=True):
            for e, backwards in zip(row, rev, strict=True):
                coeff[e, v] = (2 if backwards else -2) / len(row)
    matrix = (
        np.array(
            [
                [[coeff.get((e, c), 0.0) for c in face] for e in row]
                for row, face in zip(edges, faces, strict=True)
            ]
        )
        * signs[:, :, None]
    )
    np.testing.assert_allclose(matrix.sum(1), 0, atol=1e-14)
    return edges, np.asarray(faces), partners, signs, matrix


def select(head, loads):
    """Only previous loads and announced static ballot and chart."""
    faces = head["faces"]
    ballot = appointments(head)[1]
    rows = []
    eligible = 0
    for t in range(2, len(loads), 2):
        seen = set()
        for h in isolated(loads[t - 1], head["neighbors"], ballot):
            eligible += 1
            if seen.isdisjoint(faces[h]):
                rows.append((t, h, int(loads[t - 1, h]) - 1))
                seen.update(faces[h])
    return np.asarray(rows, dtype="<i2"), eligible


def extract(head, tape):
    n = head["passes"]
    words = settle.reader.sphere._codes(head).reshape(1280, n, 3).transpose(1, 0, 2)
    rows, eligible = select(head, words[:, :, 2] // 3 % 3)
    edges, corners, peers, signs, matrix = chart()
    t, h, _ = rows.T
    k = np.maximum(t[:, None] - [3, 2, 1], 0)[:, :, None]
    edge = edges[h, None]
    a = (tape["lo"][k, edge] + tape["hi"][k, edge]) * signs[h, None] / 2
    r = tape["rate"][k, corners[h, None]]
    kick = ((2 * r[..., 1] - 3 * r[..., 3]) / 5) @ matrix[h].transpose(0, 2, 1)
    old = words[k[..., 0], h[:, None]]
    lab = tape["lab"][k[..., 0], h[:, None]]
    matched = lab[:, :, None, :] == peers[h, None, :, None]
    np.testing.assert_array_equal(matched.sum(-1), 1)
    gain = np.take_along_axis(
        old // 3 % 3 - (old // 27).astype("i1"), matched.argmax(-1), 2
    )
    for x in (a, kick, gain):
        x[t == 2, 0] = 0
    # Only the separate answer arrays use write t+1.
    return eligible, dict(
        rows=rows,
        opening=a,
        kick=kick,
        gain=gain.astype("i1"),
        outcome=words[t, h],
        labels=tape["lab"][t, h].astype("<i2"),
    )


def export(root, key, dest):
    pin = one_home.PINS[key] / "manifest.json"
    ref = json.loads(pin.read_bytes())["cases"][key]
    folder = root / key
    if ref["files"] != {name: digest(folder / name) for name in run.booking.FILES}:
        raise ValueError("unverified history")
    log = json.loads((folder / "home.json").read_text())
    with np.load(folder / "pass.npz") as a, np.load(folder / "versions.npz") as b:
        tape, book = dict(a), dict(b)
    law.audit(log, tape, book)
    for i, home in enumerate([0, 1279]):
        head, seen, _, seal = law.deliver(log, tape, book, home)
        if seal != ref["seals"][i] or seal["receiver"] != home or "seed" in head:
            raise ValueError("receipt")
        if not i:
            eligible, data = extract(head, seen)
        else:
            other, copy = extract(head, seen)
            if other != eligible:
                raise ValueError("different eligible count")
            for k in data:
                np.testing.assert_array_equal(data[k], copy[k], strict=True)
        del seen, head
    file = dest / (key + ".npz")
    np.savez_compressed(file, **data)
    print(key, eligible, len(data["rows"]), file.stat().st_size, flush=True)
    return dict(
        source=digest(pin), eligible=eligible, kept=len(data["rows"]), file=digest(file)
    )


def prepare(confirm, clock, dest):
    if digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("wrong plan")
    dest.mkdir(exist_ok=False)
    cases = {
        k: export(root, k, dest)
        for k, root in zip(
            one_home.PINS, (HERE.parent / "phase", confirm, clock), strict=True
        )
    }
    (dest / "hashes.json").write_text(
        json.dumps(dict(plan=PLAN, cases=cases), indent=1) + "\n"
    )


def load(root=HERE / "view"):
    meta = json.loads((root / "hashes.json").read_text())
    if (
        meta["plan"] != PLAN
        or digest(HERE / "PLAN.md") != PLAN
        or list(meta["cases"]) != list(one_home.PINS)
    ):
        raise ValueError("selection")
    for key, folder in one_home.PINS.items():
        ref = meta["cases"][key]
        pin = folder / "manifest.json"
        file = root / (key + ".npz")
        if digest(pin) != ref["source"] or digest(file) != ref["file"]:
            raise ValueError("bad packet")
        with np.load(file) as f:
            data = dict(f)
        t, h, q = data["rows"].T
        n = json.loads(pin.read_bytes())["cases"][key]["writes"]
        if (
            len(t) != ref["kept"]
            or np.any(
                (t < 2)
                | (t % 2 != 0)
                | (t >= n)
                | (h < 0)
                | (h >= 1280)
                | (abs(q) != 1)
            )
            or not np.all(np.diff(1280 * t.astype(int) + h) > 0)
        ):
            raise ValueError("bad rows")
        yield key, data


if __name__ == "__main__":
    prepare(*map(Path, sys.argv[1:]))
