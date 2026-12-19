"""Compare a single early drive with independently evaluated alternatives."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from ...chime import sphere
from ...unison_loom import reader
from ..cycles import paths
from ..transit import surveys, audit_phase
from . import beacon, drive

HERE = drive.HERE
MODELS = (*drive.VARIANTS, "reverse")
N = 64
ALPHA = 0.01 / 10400
Z = norm.isf(ALPHA / 2)


def read(root, receiver):
    info, tape, manifest = surveys.open_survey(root, receiver)
    if receiver == 0:
        layout, a, b, u, v, x = paths.arrangements(info, tape["lab"])
        f = x - u
        last = (a == 2) & (b == 2) & ((u + v) % 2 == 1)
    elif receiver == 1279:
        layout = reader.layout(info)
        _, f, _, last = audit_phase.census(info, tape)
    else:
        raise ValueError("unknown copy")
    active = (last != 0) & (f != 0)
    t, e = np.argwhere(active[1:])[0]
    label = int(t + 2)
    edge = int(e)
    assert label + N <= len(f)
    geometry = {
        k: info[k] for k in ("level", "faces", "neighbors", "partners", "ballots")
    }
    addresses = drive.addresses(geometry, edge)
    far = np.flatnonzero(active[label - 1] & (addresses[1] >= 12))
    alt = int(far[0]) if len(far) else None
    src = (
        geometry,
        (tape["lo"][0] - tape["hi"][0]).copy(),
        np.array(f[: label + N - 1], dtype="<i2"),
        edge,
    )
    i, j = layout.pair[edge]
    codes = sphere._codes(info).reshape(layout.n, -1, 3)
    old = int(codes[i, label - 1, 2])
    peer = int(codes[j, label - 1, 2])
    a0, b0, c0, d0 = [old // p % 3 for p in (27, 9, 3, 1)]
    assert peer == 27 * b0 + 9 * a0 + 3 * d0 + c0 and c0 - a0 == f[label - 1, edge]
    details = dict(
        loads=[a0, b0, c0, d0],
        manifest=manifest,
        label=label,
        **drive.digest(src),
        pair=layout.pair[edge].tolist(),
        gain=int(f[label - 1, edge]),
        corner=addresses[0][edge].tolist(),
        other=alt,
        other_pair=layout.pair[alt].tolist() if alt is not None else None,
        electric=np.flatnonzero(addresses[3]).tolist(),
        loop=np.flatnonzero(addresses[4]).tolist(),
    )
    window = slice(label, label + N)
    readings = (
        (tape["lo"][window] + tape["hi"][window]) / 2,
        tape["rate"][window].copy(),
    )
    return src, details, addresses, readings


def controls(src, details):
    label = details["label"]
    _, _, f, edge = src
    out = {key: drive.driven(f, edge, key, label) for key in drive.VARIANTS}
    out["reverse"] = f.copy()
    out["reverse"][label - 1, edge] *= -1
    other = details["other"]
    if other is not None:
        out["omit_far"] = drive.driven(f, other, "omit", label)
        out["reverse_far"] = f.copy()
        out["reverse_far"][label - 1, other] *= -1
    return out


def predict(src, details, addresses, second):
    t = details["label"]
    p = drive.forecasts(src, second, t, t + N, drives=controls(src, details))
    check = beacon.cone_check(p, addresses, src[3], MODELS, N)
    if details["other"] is not None:
        alt = details["other"]
        check.update(
            beacon.cone_check(
                p,
                drive.addresses(src[0], alt),
                alt,
                ("recorded", "omit_far", "reverse_far"),
                N,
            )
        )
    return p, check


def success(row):
    for key in MODELS:
        if row["gap"][key] >= 0.1:
            return False
    for key in ("native", "independent"):
        method = row[key]
        if method["tail"] < ALPHA:
            return False
        for name in MODELS[1:]:
            d, z, v = method["tests"][name]
            if not d or abs(z) > Z or v <= Z:
                return False
    return True


def compare(predictors, obs, addresses):
    out = []
    for k, instrument in enumerate(("electric", "loop")):
        r = addresses[1 + k]
        home = addresses[3 + k]
        sets = [(a, (r >= a) & (r <= b)) for a, b in beacon.GROUPS] + [("home", home)]
        for j, i in enumerate(np.flatnonzero(home)):
            sets.append((f"local{j}", np.arange(len(home)) == i))
        for tag, use in sets:
            if not use.any():
                continue
            for a, b in beacon.WINDOWS[:5]:
                window = (slice(a - 1, b), use)
                y = obs[k][window]
                f = [
                    {
                        name: u[k][window]
                        for name, u in p.items()
                        if name in MODELS or tag == 12
                    }
                    for p in predictors
                ]
                gap = {
                    name: float(
                        np.linalg.norm((f[0][name] - f[1][name]).ravel()) / np.sqrt(3)
                    )
                    for name in f[0]
                }
                row = dict(
                    instrument=instrument,
                    ring=tag,
                    window=[a, b],
                    count=y.size,
                    native=beacon.test(y, f[0]),
                    independent=beacon.test(y, f[1]),
                    gap=gap,
                )
                row["resolved"] = success(row)
                out.append(row)
    return out


def one(root):
    src, details, addresses, observations = read(root, 0)
    native, check = predict(src, details, addresses, False)
    src2, details2, addr2, obs2 = read(root, 1279)
    assert details2 == details
    for a, b in zip(addresses + observations, addr2 + obs2, strict=True):
        np.testing.assert_array_equal(a, b)
    independent, again = predict(src2, details2, addr2, True)
    assert check == again
    return dict(
        **details,
        cone_checks=check,
        rows=compare([native, independent], observations, addresses),
    )


def run(*roots):
    data = dict(
        plan=sha256((HERE / "EARLY_PLAN.md").read_bytes()).hexdigest(),
        alpha=ALPHA,
        limit=float(Z),
        histories={},
    )
    with ProcessPoolExecutor(2) as pool:
        for row, (key, pin) in zip(pool.map(one, roots), surveys.ARCHIVES, strict=True):
            assert (
                row["manifest"]
                == sha256((pin / "manifest.json").read_bytes()).hexdigest()
            )
            data["histories"][key.split("-")[1].split("/")[0]] = row
    return data


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
