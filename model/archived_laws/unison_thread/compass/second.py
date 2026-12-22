"""A second electrical comparison from closing readings unused by priority."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import chi2
from ...chime import sphere
from . import archive, late, diamond
from ..radial import project

HERE = archive.HERE
ROOT = HERE / "second_view"
TAIL = 0.0001


def project_pair(quiet, g, close, opening):
    if (
        close.shape != opening.shape
        or quiet.dtype != bool
        or quiet.shape != close.shape
    ):
        raise ValueError("misaligned meters")
    gram = np.einsum("te,ei,ej->tij", quiet, g, g, optimize=True)
    vals, vec = np.linalg.eigh(gram)
    if vals.min() < 1e-6 or vals.max() > 1 + 1e-9:
        raise ValueError("missing restricted modes")
    inverse = (vec / np.sqrt(vals[:, None, :])) @ vec.transpose(0, 2, 1)

    def restrict(z):
        return np.einsum("ti,tij->tj", np.where(quiet, z, 0.0) @ g, inverse)

    both = np.where(quiet, close, opening)
    full = both @ g
    residual = np.sum((both - full @ g.T) ** 2, axis=1)
    return dict(
        first=restrict(close),
        next=restrict(opening),
        hybrid=full,
        rest=residual,
        fraction=1 - vals.mean(1),
        minimum=vals.min(1),
        count=quiet.sum(1),
    )


def extract(info, tape, frame):
    k = late.FIRST
    codes = sphere._codes(info)
    out = codes[:, 3 * k - 1 : -1 : 3].T.astype(int) // 3 % 3
    incoming = codes[:, 3 * k :: 3].T.astype(int) // 27
    np.testing.assert_array_equal(out, incoming)
    a, b = frame[2].T
    quiet = out[:, a] == out[:, b]
    _, g = diamond.band(info, frame)
    y = (tape["lo"][k:] + tape["hi"][k:]) / 2
    with np.errstate(invalid="raise"):
        return project_pair(quiet, g, tape["close"][k - 1 : -1], y)


def export(root, dest):
    dest.mkdir(parents=True, exist_ok=False)
    files = {}
    for key in late.report()["starts"]:
        info, _ = archive.inputs(key)
        frame = project.frame(info)
        data = [extract(head, tape, frame) for head, tape in late.deliveries(key, root)]
        for k, v in data[0].items():
            np.testing.assert_array_equal(v, data[1][k], strict=True)
        file = dest / (key + ".npz")
        np.savez_compressed(file, **data[0])
        files[key] = archive.digest(file)
        print("verified", key, flush=True)
    (dest / "hashes.json").write_text(
        json.dumps(
            dict(
                plan=archive.digest(HERE / "SECOND_PLAN.md"),
                late=archive.digest(HERE / "late.json"),
                files=files,
            ),
            indent=1,
        )
        + "\n"
    )


def assess(packet, ref, edges):
    n = len(packet["first"])
    if ref["last"] - late.FIRST + 1 != n or packet["count"].max() > edges:
        raise ValueError("different closes")
    result = {}
    for name in ("first", "next", "hybrid"):
        block = {}
        for group in ("low", "high"):
            ids = np.array(ref[group]["labels"]) - late.FIRST
            z = packet[name][ids]
            block[group] = late.interval(np.sum(z * z), z.size, len(z), TAIL)
            if name == "hybrid":
                block[group]["outside"] = late.interval(
                    packet["rest"][ids].sum(), (edges - 3) * len(z), len(z), TAIL
                )
        d = block["high"]["lower"] - block["low"]["upper"]
        block.update(lower=d, upper=block["high"]["upper"] - block["low"]["lower"])
        if name == "hybrid":
            penalty = block["low"]["outside"]["upper"] * 1.25
            block["penalty"] = penalty
            block["positive_below"] = min(
                1.0, (max(d, 0.0) / penalty) ** (1 / ref["exponent"])
            )
        result[name] = block
    delta = packet["first"] - packet["next"]
    v = float(np.sum(delta**2) / 6)
    df = int(delta.size)
    return dict(
        **result,
        n=n,
        coverage=float(packet["count"].mean() / edges),
        noise_shared=float(packet["fraction"].mean()),
        max_shared=float(packet["fraction"].max()),
        minimum_gram=float(packet["minimum"].min()),
        different=late.interval(
            np.sum(diamond.centered(packet["hybrid"]) ** 2), df - 3, n, TAIL
        ),
        agreement=dict(df=df, stat=v, tail=float(min(chi2.cdf(v, df), chi2.sf(v, df)))),
    )


def report():
    pin = ROOT / "hashes.json"
    manifest = json.loads(pin.read_bytes())
    earlier = json.loads((HERE / "late.json").read_bytes())
    if (
        manifest["plan"] != archive.digest(HERE / "SECOND_PLAN.md")
        or manifest["late"] != archive.digest(HERE / "late.json")
        or list(manifest["files"]) != list(earlier["starts"])
    ):
        raise ValueError("different plan")
    result = {}
    for key, sha in manifest["files"].items():
        path = ROOT / (key + ".npz")
        if archive.digest(path) != sha:
            raise ValueError("changed meters")
        _, early = archive.inputs(key)
        with np.load(path) as src:
            result[key] = assess(
                dict(src), earlier["starts"][key], early["lo"].shape[1]
            )
    return dict(tail=TAIL, records=archive.digest(pin), starts=result)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "export":
        export(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
