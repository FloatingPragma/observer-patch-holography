"""Receive each complete archive, check common preparation and retain six labels."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
from . import settle
from ..one_write import ordinary, read
from ...unison_loom import reader
from ...chime import sphere

HERE = settle.HERE
VIEW = HERE / "view"
s = settle.s
FIRST, LAST = 52, 57
OLD = {
    "large": ["original"],
    "large-mirror": ["launch", "far"],
    "fork": ["meter", "short", "shortfar"],
}
SETTINGS = {**OLD, "manifest": list(settle.CHANGES)}


def layout():
    return reader.layout(json.loads((VIEW / "chart.json").read_bytes()))


def check_draws(log, tape, swaps, renew):
    # Custody only. Detector errors and the seed are never exported to the reader.
    rng = np.random.default_rng(1643001)
    loads = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=1280)]
    np.testing.assert_array_equal(loads, log["initial_loads"])
    np.testing.assert_array_equal(rng.permutation(1280), log["ballots"])
    pairs = reader.layout(log).pair.tolist()
    diagnostics = sha256()
    worst = 0.0
    for t in range(1, LAST + 1):
        x = np.sqrt(6) * rng.normal(size=(2, 1920))
        for row, i, j in swaps:
            if row == t:
                e = pairs.index(sorted((i, j)))
                x[:, e] = x[::-1, e]
        z = tape["lo"][t - 1] - tape["hi"][t - 1] - (x[0] - x[1])
        worst = max(worst, float(np.max(abs(z))))
        ring = rng.normal(size=(642, 4))
        close = rng.normal(size=1920)
        if renew and t == 54:
            if close[906] != renew[0]:
                raise ValueError("different renewal")
            close[906] = renew[1]
        if t >= 55:
            for a in (x.mean(0), ring, close):
                diagnostics.update(a.tobytes())
    if worst > 2e-11:
        raise ValueError("wrong offer pair")
    return diagnostics.hexdigest(), worst


def extract(job):
    label, root, key, row = job
    sample = ordinary.load(root, key, row)
    if sample[0]["level"] != 3 or row["writes"] < LAST:
        raise ValueError("invalid duration or level")
    info, tape, y, se = read.delivered(sample, 394)
    seals = row["seals"] + [se]
    if se["active_sha256"] != seals[0]["active_sha256"]:
        raise ValueError("different 394 copy")
    for home in (397, 440):
        header, other, sign, receipt = read.delivered(sample, home)
        if header != info or receipt["active_sha256"] != se["active_sha256"]:
            raise ValueError("different copies")
        for name in tape:
            np.testing.assert_array_equal(tape[name], other[name], strict=True)
        np.testing.assert_array_equal(y, sign, strict=True)
        seals.append(receipt)
        del other, header, sign
    chart = {k: info[k] for k in ("level", "faces", "partners", "neighbors")}
    mesh = reader.layout(info)
    edges = mesh.pair
    w = (
        sphere._codes(info)
        .reshape(mesh.n, -1, 3)[:, FIRST - 1 : LAST]
        .transpose(1, 0, 2)
    )
    window = slice(FIRST - 1, LAST)
    data = {k: v[window].copy() for k, v in tape.items()}
    words = w.astype(int)

    def column(i, j):
        h, k = edges[:, i], edges[:, j]
        at = data["lab"][:, h] == k[None, :, None]
        if not np.all(at.sum(2) == 1):
            raise ValueError("missing contact")
        return np.take_along_axis(words[:, h], at.argmax(2)[:, :, None], axis=2)[
            :, :, 0
        ]

    left, right = column(0, 1), column(1, 0)
    np.testing.assert_array_equal(
        right, left // 9 % 3 * 27 + left // 27 * 9 + left % 3 * 3 + left // 3 % 3
    )
    data.update(
        words=w.copy(),
        gain=(left // 3 % 3 - left // 27).astype("i1"),
        sign=y[window].copy(),
    )
    prior = sha256()
    for a in (
        [np.array(info[k]) for k in ("initial_loads", "ballots")]
        + [sphere._codes(info).reshape(mesh.n, -1, 3)[:, :52], y[:52]]
        + [tape[k][:52] for k in sorted(tape)]
    ):
        prior.update(a.tobytes())
    common, worst = check_draws(
        info, tape, row.get("swaps", []), row.get("standard_errors")
    )
    rec = dict(
        key=key,
        source=row["files"],
        seals=seals,
        prefix_52=prior.hexdigest(),
        draw_digest_55_57=common,
        offer_error=worst,
        swaps=row.get("swaps", []),
    )
    print(label, row["writes"], flush=True)
    return label, rec, chart, data


def run(old, new, dest):
    jobs = []
    for key, names in SETTINGS.items():
        fresh = key == "manifest"
        root = new if fresh else old.with_name(old.name + "-" + key)
        path = (HERE if fresh else s.HERE) / (key + ".json")
        if s.digest(root / "manifest.json") != s.digest(path):
            raise ValueError("unmatched manifest")
        meta = json.loads(path.read_bytes())
        if fresh and any(meta[k] != v for k, v in settle.pin().items()):
            raise ValueError("wrong settings")
        for name in names:
            ident = settle.KEY + ("-" + name if name != "original" else "")
            row = meta["cases"][ident]
            if fresh and row["swaps"] != settle.CHANGES[name]:
                raise ValueError("wrong changes")
            jobs.append((name, root, ident, row))
    dest.mkdir(parents=True, exist_ok=False)
    records = {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for name, rec, chart, data in pool.map(extract, jobs):
            if not records:
                ref = chart
                base = data
                (dest / "chart.json").write_text(
                    json.dumps(chart, separators=(",", ":")) + "\n"
                )
            if ref != chart:
                raise ValueError("wrong addresses")
            save = dest / (name + ".npz")
            if name != "original":
                data = {
                    k: np.bitwise_xor(
                        np.ascontiguousarray(x).view("u1"),
                        np.ascontiguousarray(base[k]).view("u1"),
                    )
                    for k, x in data.items()
                }
            np.savez_compressed(save, **data)
            records[name] = dict(**rec, file=s.digest(save))
    for field in ("prefix_52", "draw_digest_55_57"):
        if len({row[field] for row in records.values()}) != 1:
            raise ValueError("changed prefixes or unpaired draws")
    meta = dict(
        chart=s.digest(dest / "chart.json"),
        manifest=s.digest(HERE / "manifest.json"),
        cases=records,
    )
    (dest / "hashes.json").write_text(json.dumps(meta, indent=1) + "\n")


def load():
    meta = json.loads((VIEW / "hashes.json").read_bytes())
    if (
        s.digest(VIEW / "chart.json") != meta["chart"]
        or s.digest(HERE / "manifest.json") != meta["manifest"]
    ):
        raise ValueError("bad corpus")
    data = {}
    base = {}
    for name, row in meta["cases"].items():
        path = VIEW / (name + ".npz")
        if s.digest(path) != row["file"]:
            raise ValueError("bad record")
        with np.load(path) as sheet:
            obs = dict(sheet)
        if name != "original":
            obs = {
                k: np.bitwise_xor(x, base[k].view("u1")).view(base[k].dtype)
                for k, x in obs.items()
            }
        else:
            base = {k: np.ascontiguousarray(v) for k, v in obs.items()}
        data[name] = obs
    return data


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
