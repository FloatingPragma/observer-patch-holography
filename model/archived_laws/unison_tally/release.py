from pathlib import Path
import json
from hashlib import sha256
from argparse import ArgumentParser
import numpy as np
from model.candidate_laws.unison import versions, observer
from model.candidate_laws.unison_loom import law as loom
from model.candidate_laws.unison_spindle.law import Spindle
from model.candidate_laws.unison_loom.connection import Mesh
from model.candidate_laws.unison_loom.circuit_work.release import (
    collider,
    compare,
    save,
    load,
    PIN,
)
from .material import Memory
from .meters import require


def trial(name, level, seed, side, service=None, reverse=False):
    base, stream = {"spindle": (Spindle, 638), "loom": (loom.Loom, 637)}[name]

    class Loop(Mesh):
        def __init__(self, info):
            super().__init__(info)
            state["current"] = Memory(info, reverse, side)

        def step(self, u, e, flux, gradient=None):
            new = state["current"].pass_(state.pop("codes"), flux)
            return super().step(u, e, new, gradient)

    class Exchange(base):
        def interact(self, codes, turns, links, flux):
            require("codes" not in state, "uncommitted")
            state["codes"] = codes
            super().interact(codes, turns, links, flux)

        def repair(self, codes, lo, hi, rate, close, flag):
            super().repair(codes, lo, hi, rate, close, flag, state["current"].rows[-1])

    state = {}
    sample = loom.simulate(
        level,
        seed,
        exchange=Exchange,
        hand_stream=stream,
        mesh_type=Loop,
        collider=service,
    )
    current = state["current"]
    n = current.n
    sample[1]["lab"] = (
        np.stack(current.rows)
        if current.rows
        else np.zeros((0, n, 4 + n + current.steps * current.width), dtype="<i4")
    )
    versions.audit(*sample)
    require(len(current.packets) == sample[0]["strict_repairs"], "births")
    return sample


PANELS = {
    "free-pilot": [(1, 6092), (1, 7092), (2, 6093)],
    "free": [(2, s) for s in (42193, 43193, 44193, 45193)],
    "pilot": [(2, s) for s in (42193, 43193, 44193, 45193)],
    "impacts": [(2, s) for s in (46193, 47193, 48193, 49193)],
    "fresh": [(l, s + l - 2) for l in (1, 2) for s in (50193, 51193, 52193, 53193)],
}


def bookings(panel):
    for l, s in PANELS[panel]:
        for side in ((None,) if panel.startswith("free") else (0, 1)):
            yield f"L{l}-{s}" + ("" if side is None else f"-{side}"), (l, s, side)


def label(panel):
    return "Unison Tally" + ("" if panel.startswith("free") else " with impacts")


def run(root, ldc, panel):
    root.mkdir()
    with collider(ldc) as service:
        for name in ("spindle", "loom"):
            dest = root / name
            dest.mkdir()
            manifest = dict(
                law=label(panel),
                hand=name,
                kernel=PIN,
                numpy=np.__version__,
                releases=[],
            )
            for namekey, (level, seed, side) in bookings(panel):
                sample = trial(name, level, seed, side, service)
                other = trial(name, level, seed, side, reverse=True)
                compare(sample, other, hands=True)
                del other
                sha = save(sample, dest / namekey)
                read = load(dest / namekey)
                compare(sample, read, hands=True)
                receipts = [
                    observer.delivered(*read, who=person, corner_bundle=True)[-1]
                    for person in (0, len(sample[0]["faces"]) - 1)
                ]
                require(
                    receipts[0]["active_sha256"] == receipts[1]["active_sha256"],
                    "two deliveries",
                )
                manifest["releases"].append(
                    dict(name=namekey, files=sha, receipts=receipts)
                )
                print(
                    name,
                    namekey,
                    sample[0]["passes"],
                    sample[0]["strict_repairs"],
                    receipts[0]["active_sha256"],
                    flush=True,
                )
                del sample, read
            out = dest / "manifest.json"
            out.write_text(
                json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n"
            )
            print(sha256(out.read_bytes()).hexdigest())


if __name__ == "__main__":
    cmd = ArgumentParser()
    cmd.add_argument("panel", choices=list(PANELS))
    cmd.add_argument("root", type=Path)
    cmd.add_argument("collider", type=Path)
    args = cmd.parse_args()
    print(label(args.panel) + ". The final law remains open.")
    run(args.root, args.collider, args.panel)
