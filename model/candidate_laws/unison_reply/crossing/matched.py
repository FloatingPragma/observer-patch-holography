"""A paired preparation on the two actual laws with the original hand stream."""

from pathlib import Path
import json
import sys
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np

from .. import law, packet, front
from . import run, score
from .predict import HERE, SEED, ROWS

THREAD = packet.thread
SHUTTLE = THREAD.shuttle
BOOK = HERE / "matched_receipts.json"
DATA = HERE / "matched.npz"
SETTINGS = list(ROWS)[:4]


class Inputs(run.Draws):
    """The same prescribed contrasts on both laws. No refreshed hand draws."""

    def start(self, seed):
        if seed == [SEED, 638]:
            self.started.append(seed)
            return np.random.default_rng(seed)
        source = super().start(seed)
        if not self.control:
            return source
        owner = self

        class Offers:
            def __getattr__(self, name):
                return getattr(source, name)

            def normal(self, *, size):
                raw = source.normal(size=size)
                if size == (2, 30) and owner.steps[-1] == 3:
                    # Thread has no built-in exchange option. Reverse the
                    # same two incident offers before any comparator runs.
                    raw[:, [9, 10]] = raw[::-1, [9, 10]].copy()
                return raw

        return Offers()


def settle(base, name, control):
    inp = Inputs(name, 0)
    inp.control = control
    phase = (10, np.pi) if ROWS[name][0] else None
    if control:

        class Open(SHUTTLE.spindle.Spindle):
            """Only the initial preparation differs from the ordinary run."""

            def __init__(self, *args):
                super().__init__(*args)
                if phase:
                    self.word[phase[0], 3:] *= np.exp(1j * phase[1])

        with (
            patch.object(SHUTTLE, "np", inp),
            patch.object(
                SHUTTLE,
                "spindle",
                SimpleNamespace(Spindle=Open, HERE=SHUTTLE.spindle.HERE),
            ),
        ):
            meta, arr = packet.settle(base, SEED, control=True, extra=run.HOMES[2:])
    else:
        with patch.object(law, "np", inp):
            meta, arr = packet.settle(
                base, SEED, phase=phase, exchange=(3, 9, 10), extra=run.HOMES[2:]
            )
    if inp.steps != [meta["writes"]] * 2 or len(inp.started) != 4:
        raise ValueError("missing forward pass or replay")
    return meta, arr


def pins():
    return dict(
        **packet.pin(),
        source=packet.digest(run.BOOK),
        control={
            n: packet.digest(Path(p))
            for n, p in [
                ("thread", THREAD.__file__),
                ("shuttle", SHUTTLE.__file__),
                ("paired", __file__),
                ("plan", HERE / "CONTROL.md"),
            ]
        },
    )


def generate(repo):
    cases, arrays = {}, {}
    with packet.collider(repo) as base:
        for name in SETTINGS:
            for tag in ("reply", "thread"):
                key = tag + name
                cases[key], arr = settle(base, name, tag == "thread")
                arrays.update({key + "_" + k: v for k, v in arr.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=cases), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    cases = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)):
        raise ValueError("different panel")
    with np.load(DATA, allow_pickle=False) as f:
        return {key: packet.unpack(f, key) for key in cases}


def outcome(arm):
    info, tape, h = arm
    w = front._words(info)
    mesh = front.field.layout(info)
    return dict(
        hand11=int(h[1, 11]),
        order11=tape["lab"][2, 11].tolist(),
        words11=w[2, 11].tolist(),
        before12=tape["lab"][2, 12].tolist(),
        words12=w[2, 12].tolist(),
        hand12=int(h[2, 12]),
        order4=tape["lab"][3, 11].tolist(),
        rank12=score.forecast_return(info, tape),
        active=[np.flatnonzero(x).tolist() for x in h[:3]],
        gain=front._gains(mesh, w[:3], tape["lab"][:3]).tolist(),
        writes=len(h),
    )


def same_after_two(a, b):
    i, t, h = a
    j, u, k = b
    return (
        np.array_equal(front._words(i)[2:], front._words(j)[2:])
        and np.array_equal(h[2:], k[2:])
        and all(np.array_equal(t[c][2:], u[c][2:]) for c in t)
    )


def report():
    panel = load()
    meta = json.loads(BOOK.read_text())["cases"]
    out = {key: outcome(arm) for key, arm in panel.items()}
    comparisons = {}
    for key, r in out.items():
        seals = meta[key]["seals"]
        if (
            [s["receiver"] for s in seals] != run.HOMES
            or len({s["active_sha256"] for s in seals}) != 1
            or meta[key]["law"] != (law.LAW if key.startswith("reply") else THREAD.LAW)
        ):
            raise ValueError("receipt")
        family = "reply" if key.startswith("reply") else "thread"
        first = out[family + "signal0"]
        if any(r[k] != first[k] for k in ("active", "gain", "before12", "words12")):
            raise ValueError("unmatched transport within a law")
    for name in SETTINGS:
        a, b = [panel[tag + name] for tag in ("reply", "thread")]
        for col in ("lo", "hi", "rate"):
            np.testing.assert_array_equal(a[1][col][:3], b[1][col][:3])
        np.testing.assert_array_equal(a[2][:2], b[2][:2])
        left, right = out["reply" + name], out["thread" + name]
        comparisons[name] = dict(
            same_draw_address=left["active"] == right["active"],
            same_crossing=left["words12"] == right["words12"]
            and left["before12"] == right["before12"],
            different_gains=np.argwhere(
                np.array(left["gain"]) != right["gain"]
            ).tolist(),
            different_closes=np.argwhere(
                a[1]["close"][:3] != b[1]["close"][:3]
            ).tolist(),
        )
    return dict(
        cases={
            key: {k: v for k, v in row.items() if k not in ("gain", "active")}
            for key, row in out.items()
        },
        active={tag: out[tag + "signal0"]["active"] for tag in ("reply", "thread")},
        cross_law=comparisons,
        equal_after2={
            case: same_after_two(panel[case + "0"], panel[case + "Pi"])
            for case in ("replysignal", "replyquiet", "threadsignal", "threadquiet")
        },
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        generate(Path(sys.argv[1]))
    print(json.dumps(report(), indent=1))
