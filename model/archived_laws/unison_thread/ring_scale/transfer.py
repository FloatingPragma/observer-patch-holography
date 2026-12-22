"""One ordinary L2, two separate interventions, conditional meter test."""

from pathlib import Path
import sys
import json
import numpy as np
from ...chime import sphere
from ...unison_loom import reader
from ..one_write import ordinary, read
from . import pack, blind
from .read import operator

HERE = pack.HERE
HOME = HERE.parent / "ordinary_fork"
PAIR = {"alt": (1, 112, 1), "next": (2, 3, 163)}
TAG = ("ordinary", "changed")


def delivered(root, name, h):
    pin = HOME / (name + ".json")
    if pin.read_bytes() != (root / "manifest.json").read_bytes():
        raise ValueError("archive mismatch")
    ((key, row),) = json.loads(pin.read_text())["cases"].items()
    archive = ordinary.load(root, key, row)
    info, x, _, seal = read.delivered(archive, h)
    mesh = reader.layout(info)
    i, j = mesh.pair.T
    w = sphere._codes(info).reshape(mesh.n, -1, 3).transpose(1, 0, 2).astype(int)

    def gain(a, b):
        m = x["lab"][:, a] == b[None, :, None]
        if not (m.sum(-1) == 1).all():
            raise ValueError("wrong contact count")
        v = w[:, a][m].reshape(len(w), -1)
        return (v // 3 % 3 - v // 27).astype(np.int8)

    g = gain(i, j)
    np.testing.assert_array_equal(g, -gain(j, i))
    return (
        {k: info[k] for k in ("level", "faces", "ballots", "neighbors", "partners")},
        x,
        g,
        seal,
    )


def export(src, dest):
    dest.mkdir(exist_ok=False, parents=True)
    receipt = {}
    for name, (t, corner, h) in PAIR.items():
        info, x, g, s = delivered(src, "ordinary", h)
        alt, y, j, z = delivered(Path(str(src) + "-" + name), name, h)
        if info != alt:
            raise ValueError("old chart")
        np.testing.assert_array_equal(g[: t - 1], j[: t - 1])
        c, _ = operator(reader.layout(info))
        if not any(
            np.array_equal(g[t - 1] - j[t - 1], sign * c[:, corner]) for sign in (-1, 1)
        ):
            raise ValueError("wrong loop")
        limit = min(t + 24, len(g), len(j))
        d = np.flatnonzero(np.any(g[t:limit] != j[t:limit], axis=1))
        last = t + 1 + int(d[0]) if len(d) else limit
        np.testing.assert_array_equal(g[t : last - 1], j[t : last - 1])
        if last <= t:
            raise ValueError("no next meter")
        data = dict(
            lo=np.stack([x["lo"][0], y["lo"][0]]),
            hi=np.stack([x["hi"][0], y["hi"][0]]),
            gain=np.stack([g[: last - 1], j[: last - 1]]),
        )
        for tag, b in zip(TAG, [x, y], strict=True):
            data[tag + "_loop"] = b["rate"][t:last]
            data[tag + "_opening"] = (b["lo"][t:last] + b["hi"][t:last]) / 2
        same = np.array_equal(data["lo"][0], data["lo"][1]) and np.array_equal(
            data["hi"][0], data["hi"][1]
        )
        if same != (t > 1):
            raise ValueError("changed initial conditions")
        path = dest / (name + ".npz")
        np.savez_compressed(path, **data)
        receipt[name] = dict(
            seals=[s, z],
            first=t + 1,
            last=last,
            common_pulse=same,
            file=pack.s.digest(path),
        )
    (dest / "chart.json").write_text(json.dumps(info, separators=(",", ":")) + "\n")
    receipt["chart"] = pack.s.digest(dest / "chart.json")
    (dest / "receipts.json").write_text(json.dumps(receipt, indent=1) + "\n")


def compare(info, data, setting):
    t, corner, h = setting
    mesh = reader.layout(info)
    homes = np.unique(mesh.pair[data["gain"][0, t - 1] != data["gain"][1, t - 1]])

    def mask(a, outside=False):
        return dict(
            loop=np.isin(np.arange(mesh.corners), np.array(info["faces"])[a]) ^ outside,
            opening=np.any(np.isin(mesh.pair, a), axis=1) ^ outside,
        )

    masks = dict(local=mask([h]), whole=mask([], True), outside=mask([h, *homes], True))

    def forecasts(second):
        return [
            blind.predict(
                info,
                dict(lo=data["lo"][i], hi=data["hi"][i]),
                gain,
                second,
                first=t + 1,
            )
            for i, gain in enumerate(data["gain"])
        ]

    p = forecasts(False)
    check = forecasts(True)
    out = dict(detector=h, write=t, corner=corner, changed_homes=homes.tolist())
    for arm in TAG:
        out[arm] = {}
        obs = {k: data[arm + "_" + k] for k in p[0]}
        for label, m in masks.items():
            ref = blind.score(p, obs, m)
            alt = blind.score(check, obs, m)
            for k, v in ref.items():
                v["other_log_ratio"] = alt[k]["log_ratio"]
                if (
                    v["verdict"] != alt[k]["verdict"]
                    or abs(v["log_ratio"] - v["other_log_ratio"]) >= 0.1
                ):
                    v["verdict"] = "unstable"
                else:
                    v["verdict"] = {"meter": "ordinary", "short": "changed"}.get(
                        v["verdict"], v["verdict"]
                    )
            out[arm][label] = ref
    return out


def report(root=HERE / "fresh"):
    rec = json.loads((root / "receipts.json").read_text())
    if pack.s.digest(root / "chart.json") != rec["chart"]:
        raise ValueError("wrong chart")
    info = json.loads((root / "chart.json").read_text())
    result = {}
    for name, setting in PAIR.items():
        path = root / (name + ".npz")
        if pack.s.digest(path) != rec[name]["file"]:
            raise ValueError("wrong delivery")
        with np.load(path) as x:
            result[name] = compare(info, dict(x), setting)
    return result


if __name__ == "__main__":
    if len(sys.argv) > 1:
        export(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
