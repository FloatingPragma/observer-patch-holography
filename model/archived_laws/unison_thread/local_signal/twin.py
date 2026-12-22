"""Matched contact, transfer and closing differences at A = 8."""

from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import sys
import json
import numpy as np
from . import packet, read, settle as s, twin_run as run


def load(view):
    meta = json.loads((view / "manifest.json").read_bytes())
    if list(meta["cases"]) != list(run.BOOK) or any(
        meta[k] != v for k, v in run.pin().items() if k != "numpy"
    ):
        raise ValueError("changed protocol")
    homes = s.rings(1)[0][0]
    with ZipFile(view / "recordings.zip") as archive:
        if archive.namelist() != [k + ".npz" for k in run.BOOK]:
            raise ValueError("different cases")
        for key, info in meta["cases"].items():
            raw = archive.read(key + ".npz")
            if s.sha256(raw).hexdigest() != info["file"]:
                raise ValueError("receipt")
            with np.load(BytesIO(raw)) as z:
                data = dict(z)
            group = []
            for arm in run.ARMS:
                row = info["arms"][arm]
                seals = row["seals"]
                n = row["writes"]
                if (
                    [a["receiver"] for a in seals] != [0, 79, 8]
                    or len({a["active_sha256"] for a in seals}) != 1
                    or any(a["last_repair"] != n for a in seals)
                ):
                    raise ValueError("delivery")
                p = {
                    name.removeprefix(arm + "_"): a
                    for name, a in data.items()
                    if name.startswith(arm + "_")
                }
                if (
                    p["word"].shape != (min(n, 2), 5, 3)
                    or not np.isfinite(p["close"]).all()
                ):
                    raise ValueError("window")
                packet.verify(homes, p["word"], p["lab"], p["offer"])
                group.append(p)
            yield key, info["arms"], group


def response(p):
    """Y at B, then local readings at A, plus the post hoc order at M."""
    lab, w, o = p["lab"], p["word"], p["offer"]
    y = -int(read.bit(o[1, 0]))
    _, a = packet.contact(lab[1, 2], w[1, 2], 4)
    incoming = int(a) // 9 % 3
    gain = int(a) % 3 - incoming
    i, c = packet.contact(lab[1, 1], w[1, 1], 0)
    j, _ = packet.contact(lab[1, 1], w[1, 1], 8)
    odd = (int(c) // 27 + int(c) // 9 % 3) % 2 == 1
    return dict(
        y=y,
        incoming=incoming,
        gain=gain,
        close=float(p["close"][1, 1]),
        hand=int(p["hand"][1, 2]),
        before=bool(i < j),
        odd=odd,
        direct=bool(odd and i + 1 == j),
    )


def check(rows, group):
    a, b, f = group
    n = len(a["word"])
    for alt in (b, f):
        if len(alt["word"]) != n:
            raise ValueError("different opportunity")
        for field in a:
            expected = a[field][:1].copy()
            if n and field == "offer":
                expected[0, 0] = -expected[0, 0, ::-1].copy()
            np.testing.assert_array_equal(expected, alt[field][:1])
        np.testing.assert_array_equal(a["rate"], alt["rate"])
        np.testing.assert_array_equal(a["lab"], alt["lab"])
    for field in a:
        np.testing.assert_array_equal(a[field][1:], f[field][1:])
    if rows["original"]["writes"] != rows["frozen"]["writes"]:
        raise ValueError("frozen stop")
    if n < 2:
        return None
    expected = a["offer"][1].copy()
    expected[0] = expected[0, ::-1].copy()
    np.testing.assert_array_equal(expected, b["offer"][1])
    _, _, rev, port = s.rings(1)
    local = a["offer"][0, [0, 4]]
    h = 1 if read.local_score(port[0], rev[0], local, a["rate"][0], 2) >= 0 else -1
    k = int(np.sign(local[0].sum()))
    left, right = response(a), response(b)
    y = k * h
    if left["y"] != y or right["y"] != -y or k == 0:
        raise ValueError("unexplained winner")
    delta = y * (left["incoming"] - right["incoming"])
    if (
        delta not in (0, 1)
        or (left["direct"] and not delta)
        or (delta and not (left["before"] and left["odd"]))
    ):
        raise ValueError("transfer prediction")
    diff = left["gain"] - right["gain"]
    error = abs(left["close"] - right["close"] - diff)
    if error > 1e-12:
        raise ValueError("closing prediction")
    return dict(
        K=k,
        H=h,
        original=left,
        reflected=right,
        delta=delta,
        diff=diff,
        error=error,
        mask=abs(left["hand"]) != abs(right["hand"]),
    )


def audit(view=run.VIEW):
    entries = {}
    counts = {k: 0 for k in run.ARMS}
    for key, rows, group in load(view):
        for arm in counts:
            counts[arm] += rows[arm]["writes"]
        v = check(rows, group)
        if v is not None:
            entries[key] = v
    cases = list(entries.values())
    yes = [v for v in cases if v["delta"]]
    return dict(
        source=s.digest(view / "manifest.json"),
        starts=len(run.BOOK),
        writes=counts,
        replies=len(cases),
        direct=sum(v["original"]["direct"] for v in cases),
        response=len(yes),
        closing=sum(v["diff"] != 0 for v in cases),
        both=sum(v["diff"] != 0 for v in yes),
        mask=sum(v["mask"] for v in cases),
        max_error=max(v["error"] for v in cases),
        witnesses={
            k: v for k, v in entries.items() if v["delta"] or v["diff"] or v["mask"]
        },
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        packet.pack(Path(sys.argv[1]), run.VIEW, run.BOOK)
    print(json.dumps(audit(), indent=1, allow_nan=False))
