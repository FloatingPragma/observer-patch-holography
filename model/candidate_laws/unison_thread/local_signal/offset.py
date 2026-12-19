"""Charge forecasts permitting an arbitrary constant meter offset."""

import sys
import json
from pathlib import Path
import numpy as np
from . import one_home, local, fresh, settle as s

VIEW = s.HERE / "offset_view"
KEY = "L3-1513001"
PIN = one_home.PINS[KEY] / "manifest.json"


def export(root, view=VIEW):
    case = json.loads(PIN.read_bytes())["cases"][KEY]
    source = root / KEY
    if case["files"] != {f: s.digest(source / f) for f in s.run.booking.FILES}:
        raise ValueError("different source")
    log = json.loads((source / "home.json").read_bytes())
    with np.load(source / "pass.npz") as a, np.load(source / "versions.npz") as b:
        sample = log, dict(a), dict(b)
    if s.run.check_copies(*sample) != case["seals"]:
        raise ValueError("wrong seals")
    head, tape, _, _ = s.law.deliver(*sample, 0)
    n = head["passes"]
    words = s.reader.sphere._codes(head).reshape(1280, n, 3)
    before = (words[:, :, 0] // 27).astype(np.int64)
    exposure = n * (before**2).sum(1) - before.sum(1) ** 2
    first = int(np.argmax(before[:, 0] != 1))
    best = int(np.argmax(exposure))
    view.mkdir(exist_ok=False)
    rows = {}
    for h in dict.fromkeys([first, best]):
        info, meters, _, seal = s.law.deliver(*sample, h)
        if info != head or seal["active_sha256"] != case["seals"][0]["active_sha256"]:
            raise ValueError("wrong home")
        file = view / f"{h}.npz"
        edges, corners, peers, _ = one_home.chart(h)
        sign = np.where(h < peers, 1, -1)
        np.savez_compressed(
            file,
            word=words[h],
            lab=meters["lab"][:, h],
            lo=meters["lo"][:, edges] * sign,
            hi=meters["hi"][:, edges] * sign,
            rate=meters["rate"][:, corners],
        )
        rows[h] = dict(seal=seal, file=s.digest(file))
    (view / "manifest.json").write_text(
        json.dumps(
            dict(
                plan=s.digest(s.HERE / "OFFSET_PLAN.md"),
                source=s.digest(PIN),
                exposure=exposure.tolist(),
                initial=before[:, 0].tolist(),
                rows=rows,
            ),
            indent=1,
        )
        + "\n"
    )


def measure(h, data):
    result = fresh.report(h, **data)
    o, g, _ = local.collect(**data, home=h)
    x = g.sum(1)
    x -= x.mean()
    y = o.sum(1)
    norm = np.linalg.norm(x)
    adj = dict(exposure=float(norm**2), passes=False)
    if norm > 0:
        gain = float(x @ (y - y.mean()) / norm**2)
        se = 3 / norm
        adj.update(
            gain=gain,
            se=se,
            z0=gain / se,
            z1=(gain - 1) / se,
            passes=bool(
                gain / se >= 4
                and abs(gain - 1) / se < 4
                and result["plane"]["log_p_bound"] < np.log(0.001)
                and all(abs(a["1"]["z"]) < 4 for a in result["axes"])
            ),
        )
    result["centered"] = adj
    return result


def archive(view=VIEW):
    meta = json.loads((view / "manifest.json").read_bytes())
    case = json.loads(PIN.read_bytes())["cases"][KEY]
    first = int(np.argmax(np.array(meta["initial"]) != 1))
    best = int(np.argmax(meta["exposure"]))
    if (
        meta["source"] != s.digest(PIN)
        or meta["plan"] != s.digest(s.HERE / "OFFSET_PLAN.md")
        or set(map(int, meta["rows"])) != {first, best}
    ):
        raise ValueError("changed selection")
    for h in dict.fromkeys([first, best]):
        file = view / f"{h}.npz"
        row = meta["rows"][str(h)]
        if (
            s.digest(file) != row["file"]
            or row["seal"]["receiver"] != h
            or row["seal"]["active_sha256"] != case["seals"][0]["active_sha256"]
        ):
            raise ValueError("wrong receipt")
        with np.load(file) as z:
            data = dict(z)
        before = data["word"][:, 0].astype(int) // 27
        if (
            before[0] != meta["initial"][h]
            or len(before) != case["writes"]
            or len(before) * (before**2).sum() - before.sum() ** 2
            != meta["exposure"][h]
        ):
            raise ValueError("wrong exposure")
        yield h, data


def audit():
    out = {}
    for k in one_home.PINS:
        with np.load(one_home.ROOT / (k + ".npz")) as p:
            out[k + "-0"] = measure(0, dict(p))
    for k, h, p in fresh.packets():
        out[f"{k}-{h}"] = measure(h, p)
    for h, p in archive():
        out[f"{KEY}-{h}"] = measure(h, p)
    return out


if __name__ == "__main__":
    if len(sys.argv) > 1:
        export(Path(sys.argv[1]))
    print(json.dumps(audit(), indent=1, allow_nan=False))
