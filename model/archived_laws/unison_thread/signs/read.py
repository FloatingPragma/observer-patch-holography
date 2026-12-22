"""Verify both complete copies. Compare loop answers with a blinded surface forecast."""

from pathlib import Path
import sys
import json
import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import sphere
from ...unison_loom import reader
from ...chime import ports
from .. import law, run
from ..compass import archive
from . import select, rerun

HERE = select.HERE
VIEW = HERE / "view"


def journal(info):
    return sphere._codes(info).reshape(len(info["faces"]), -1, 3).transpose(1, 0, 2)


def first(a, b):
    n = min(len(a), len(b))
    hits = np.flatnonzero((a[:n] != b[:n]).reshape(n, -1).any(1))
    return 1 + int(hits[0]) if len(hits) else None


def deliver(root, row):
    if row["files"] != {f: select.digest(root / f) for f in run.booking.FILES}:
        raise ValueError("changed settlement")
    log = json.loads((root / "home.json").read_bytes())
    with np.load(root / "pass.npz") as t, np.load(root / "versions.npz") as b:
        sample = log, dict(t), dict(b)
    if row["seals"] != run.check_copies(*sample):
        raise ValueError("changed receipts")
    info, tape, _, _ = law.deliver(*sample, 0)
    return info, tape


def export(ref, root, target, extended=False):
    selected = select.report()
    if selected != json.loads((HERE / "selection.json").read_bytes()):
        raise ValueError("changed selection")
    s = selected["choice"]
    pin = rerun.pin()
    if extended:
        from . import follow

        s, pin = follow.choice(), follow.pin()
    key = s["key"]
    h = s["horizon"]
    orig, tape = deliver(ref / key, archive.cases()[key])
    raw = (root / "manifest.json").read_bytes()
    manifest = json.loads(raw)
    if any(manifest[k] != v for k, v in pin.items()):
        raise ValueError("wrong experiment")
    target.mkdir(parents=True, exist_ok=False)
    (target / "manifest.json").write_bytes(raw)
    out = {}
    for name, row in manifest["cases"].items():
        info, meters = deliver(root / name, row)
        e = s[name]
        if row["edge"] != e:
            raise ValueError("wrong swap")
        for tag in ("faces", "ballots", "initial_loads", "neighbors"):
            if orig[tag] != info[tag]:
                raise ValueError("different opening")
        for a, b in (("lo", "hi"), ("hi", "lo")):
            expected = tape[a][0].copy()
            expected[e] = tape[b][0, e]
            np.testing.assert_array_equal(expected, meters[a][0])
        wins = [t["lo"] > t["hi"] for t in (tape, meters)]
        if first(wins[0][1:], wins[1][1:]) is not None:
            raise ValueError("different later winner")
        appt = first(tape["lab"], meters["lab"])
        word = first(journal(orig), journal(info))
        safe, corners = select.compare(info, meters["lab"])
        before, _ = select.compare(orig, tape["lab"])
        if name == "even":
            if (
                min(appt or h + 1, word or h + 1, len(meters["lab"]) + 1) < h + 1
                or not safe[2, e]
            ):
                raise ValueError("appointment changed")
            np.testing.assert_array_equal(before[:h], safe[:h])
            np.savez_compressed(
                target / "answers.npz",
                base=tape["rate"][:h],
                swap=meters["rate"][:h],
                opening=meters["lo"][0] - meters["hi"][0],
            )
        elif word != 1:
            raise ValueError("missing odd control")
        out[name] = dict(
            edge=e,
            corners=corners[e].tolist(),
            common=min(info["passes"], orig["passes"]),
            first_appointment=appt,
            first_word=word,
            first_close=first(tape["close"], meters["close"]),
            writes=info["passes"],
        )
    out["hashes"] = {
        n: select.digest(target / n) for n in ("manifest.json", "answers.npz")
    }
    (target / "receipts.json").write_text(json.dumps(out, indent=1) + "\n")


def predict(info, lab, opening, h, *, circulation=True):
    layout = reader.layout(info)
    a, b = layout.pair.T
    u = reader.pulses(ports.H[layout.port], opening / np.sqrt(12))
    field = np.zeros_like(u)
    means = []
    for words, peers in zip(journal(info)[:h], lab[:h], strict=True):
        lower = words[a, (peers[a] == b[:, None]).argmax(1)].astype(int)
        gain = lower // 3 % 3 - lower // 27
        loops, force = reader.loops_and_gradient(layout, u)
        means.append(loops)
        field += gain[:, None, None] * reader.Y - reader.H * force * int(circulation)
        u = u @ reader.drift(field)
    return np.stack(means)


def report(view=VIEW, choice=None):
    audit = json.loads((view / "receipts.json").read_bytes())
    if any(select.digest(view / k) != v for k, v in audit["hashes"].items()):
        raise ValueError("changed delivery")
    s = select.report()["choice"] if choice is None else choice
    h = s["horizon"]
    info, tape = archive.inputs(s["key"])
    with np.load(view / "answers.npz") as f:
        opening = tape["lo"][0] - tape["hi"][0]
        changed = opening.copy()
        changed[s["even"]] *= -1
        np.testing.assert_array_equal(changed, f["opening"])
        delta = predict(info, tape["lab"], changed, h) - predict(
            info, tape["lab"], opening, h
        )
        response = f["swap"] - f["base"]
    error = float(np.max(abs(delta - response)))
    if error > 1e-7:
        raise ArithmeticError("missed paired response")
    _, corners = select.compare(info, tape["lab"])
    adj = np.zeros((delta.shape[1],) * 2)
    adj[tuple(corners.T)] = 1
    hops = shortest_path(adj, directed=False, indices=corners[s["even"]]).min(axis=0)
    if not np.isfinite(hops).all():
        raise ValueError("missing corner")
    norms = np.array(
        [
            [np.linalg.norm(y[hops == r]) for r in range(1 + int(hops.max()))]
            for y in response
        ]
    )
    if np.triu(norms, 1).max() > 1e-7:
        raise ArithmeticError("early signal")
    return dict(
        receipt=select.digest(view / "receipts.json"),
        error=error,
        response_norm=norms.tolist(),
        external_sigma=float(np.linalg.norm(delta[:, hops > 0]) / np.sqrt(6)),
    )


if __name__ == "__main__":
    if sys.argv[1:2] == ["long"]:
        export(*map(Path, sys.argv[2:]), extended=True)
    elif len(sys.argv) > 1:
        export(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
