"""Look for the newly reset relay hand at the turnaround, before a display."""

from collections import Counter
from pathlib import Path
import json
import sys
import numpy as np
from ...chime import ports
from ...unison_weave.law import PLUS, setup
from .. import law, run
from ..caps.mixed import free
from . import read, packet

HERE = Path(__file__).parent
FOCUS = "L3-1573003"
STATIONS = (794, 817, 819)


def selection(key):
    words, peers, _, address = packet.read(key)
    labels = json.loads((packet.archive.HERE / "late.json").read_bytes())["starts"][key]
    bins = {t: g for g in ("low", "high") for t in labels[g]["labels"]}
    out = []
    for row in read.starts(key)[0]:
        if not row.get("send"):
            continue
        a, m, b, r, s = map(row.get, ("a", "m", "b", "r", "s"))
        im = int(np.flatnonzero(peers[s - 1, m] == b)[0])
        ib = int(np.flatnonzero(peers[s - 1, b] == m)[0])

        def changed(w):
            return w // 27 != w // 3 % 3

        w = words[s - 1, m, im]
        if s != r + 2 or w // 27 != 1 or w // 9 % 3 != 1 + row["q"] or not changed(w):
            raise ValueError("wrong hand transfer")
        if not law.trigger(words[r - 1, m]):
            reason = "no reset"
        elif changed(words[r, m]).any() or changed(words[s - 1, m, :im]).any():
            reason = "interrupted"
        elif (
            not law.trigger(words[s - 1, b]) or changed(words[s - 1, b, ib + 1 :]).any()
        ):
            reason = "lost at B"
        else:
            reason = "read"
        t = np.r_[[r] * 3, [r + 1] * (1 + im)]
        n = np.r_[peers[r, m], peers[r + 1, m, : im + 1]]
        out.append(
            dict(
                t=row["t"],
                group=bins.get(row["t"], "middle"),
                stations=[a, m, b],
                q=row["q"],
                reset=r,
                answer=s,
                reason=reason,
                display=bool(row.get("link")),
                take=bool(row.get("take")),
                slots=[im, ib],
                edges=address[m, n].tolist(),
                orient=np.where(m < n, 1, -1).tolist(),
                indices=t.tolist(),
            )
        )
    return out


def extract(root, key):
    case = packet.archive.cases()[key]
    dest = root / key
    if case["files"] != {f: packet.archive.digest(dest / f) for f in run.booking.FILES}:
        raise ValueError("wrong files")
    info = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as a, np.load(dest / "versions.npz") as b:
        tape, book = dict(a), dict(b)
    law.audit(info, tape, book)
    sel = selection(key)
    words, lab, _, _ = packet.read(key)
    seals = []
    receivers = [0, 1279] + (list(STATIONS) if key == FOCUS else [])
    first = None
    for h in receivers:
        head, obs, ans, label = law.deliver(info, tape, book, h)
        if (
            label["receiver"] != h
            or "seed" in head
            or label["active_sha256"] != case["seals"][0]["active_sha256"]
            or (h in (0, 1279) and label not in case["seals"])
        ):
            raise ValueError("wrong receiver")
        check = packet.extract(packet.archive.inputs(key)[0], head, obs)
        np.testing.assert_array_equal(check["words"], words)
        np.testing.assert_array_equal(check["peers"], lab)
        axes = setup(head)[-1]
        data = []
        for row in sel:
            if row["reason"] != "read":
                data.append(row)
                continue
            t = row["indices"]
            e = row["edges"]
            angles = row["orient"] * (obs["lo"][t, e] - obs["hi"][t, e]) / np.sqrt(12)
            m, b = row["stations"][1:]
            r, s = row["reset"], row["answer"]
            measured = [int(ans[r - 1, m]), int(ans[s - 1, b])]
            if any(abs(v) != 1 for v in measured) or ans[r, m] != 0:
                raise ValueError("missing marker")
            data.append(
                dict(
                    **row,
                    angles=angles.tolist(),
                    ports=axes[e].tolist(),
                    signs=measured,
                )
            )
        if first is None:
            first = data
        if data != first:
            raise ValueError("disagreement")
        seals.append(label)
    return dict(receipts=seals, emissions=first)


def export(root):
    if packet.archive.digest(root / "manifest.json") != packet.pins()["manifest"]:
        raise ValueError("unverified runs")
    return dict(
        manifest=packet.pins()["manifest"],
        plan=packet.archive.digest(HERE / "RELAY_PLAN.md"),
        starts={key: extract(root, key) for key in packet.keys()},
    )


def incoming(row, rate):
    if row["reason"] != "read":
        raise ValueError("unconfirmed marker")
    turns = np.broadcast_to(rate, (2,))
    v = PLUS.copy()
    for i, (p, x) in enumerate(zip(row["ports"], row["angles"], strict=True)):
        if i in (0, 3):
            v = free(turns[i // 3]) @ v
        v = ports.pulse(p, x) @ v
    np.testing.assert_allclose(
        [np.linalg.norm(v[:3]), np.linalg.norm(v[3:])],
        [np.sqrt(0.5)] * 2,
        rtol=0,
        atol=1e-11,
    )
    return v


def bound(row, r):
    a, b = incoming(row, 1), incoming(row, r)
    inner = [np.vdot(a[s], b[s]) for s in (slice(3), slice(3, 5))]
    return dict(
        common=float(np.sqrt(max(0.0, 1 - abs(sum(inner)) ** 2))),
        phase_aligned=float(np.sqrt(max(0.0, 1 - sum(map(abs, inner)) ** 2))),
    )


def report():
    path = HERE / "relay.json"
    meta = json.loads(path.read_bytes())
    if meta["manifest"] != packet.pins()["manifest"] or meta[
        "plan"
    ] != packet.archive.digest(HERE / "RELAY_PLAN.md"):
        raise ValueError("unverified panel")
    summary = {}
    matched = []
    for key in packet.keys():
        rows = meta["starts"][key]["emissions"]
        base = selection(key)
        if len(base) != len(rows) or any(
            any(r[k] != v for k, v in s.items())
            for s, r in zip(base, rows, strict=True)
        ):
            raise ValueError("different selection")
        held = [r for r in rows if r["reason"] == "read"]
        unique = {(r["stations"][2], r["answer"]) for r in held}
        if len(unique) != len(held):
            raise ValueError("reused answer")
        summary[key] = dict(
            emitted=len(rows),
            check=dict(Counter(r["reason"] for r in rows)),
            distinct=len(unique),
            displayed=sum(r["display"] for r in held),
            positive=sum(r["signs"][1] == 1 for r in held),
        )
        if key == FOCUS:
            for r in held:
                if tuple(r["stations"]) == STATIONS and r["group"] in ("low", "high"):
                    matched.append(
                        dict(**r, bounds={str(k): bound(r, k) for k in (0, 0.8)})
                    )
    if [r["t"] for r in matched] != [187, 1069]:
        raise ValueError("wrong match")
    return dict(source=packet.archive.digest(path), summary=summary, matched=matched)


if __name__ == "__main__":
    out = export(Path(sys.argv[1])) if len(sys.argv) > 1 else report()
    print(json.dumps(out, indent=1, allow_nan=False))
