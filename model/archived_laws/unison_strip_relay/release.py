"""Replay a complete charged instrument and its hand control."""

from pathlib import Path
import sys
import json
from hashlib import sha256
import numpy as np
from ..unison import versions, observer
from ..unison_loom import law as loom
from ..unison_spindle.law import Spindle
from ..unison_loom.connection import Mesh
from ..unison_loom.circuit_work.release import collider, compare, save, load, PIN
from .machine import Machine, POS, NEG, SETTINGS, need
from .independent import Independent
from .stages import Channel


def trial(name, seed, choice, sign, service=None, reverse=False, *, staged=True):
    need(sign in (0, 1) and 0 <= choice < len(SETTINGS), "preparation")
    base, stream = {"spindle": (Spindle, 638), "loom": (loom.Loom, 637)}[name]
    rows = []

    class Loop(Mesh):
        def __init__(self, info):
            super().__init__(info)
            self.test = (Independent if reverse else Machine)(
                info, SETTINGS[choice], radar=staged
            )
            self.channel = Channel(self.test, info) if staged else self.test
            route = self.test.line
            labels = {tuple(ends): i for i, ends in enumerate(self.ends)}
            self.ids = [labels[tuple(sorted(pair))] for pair in zip(route, route[1:])]
            self.signs = np.sign(np.diff(route))

        def step(self, u, e, flux, gradient=None):
            lab = self.channel.visit()
            rows.append(lab)
            plus = lab[self.test.line[:-1], POS]
            minus = lab[self.test.line[1:], NEG]
            current = flux.copy()
            current[self.ids] += sign * self.signs * (minus - plus)
            return super().step(u, e, current, gradient)

    class Exchange(base):
        def repair(self, codes, lo, hi, rate, close, flag):
            super().repair(codes, lo, hi, rate, close, flag, rows[-1])

    sample = loom.simulate(
        2, seed, exchange=Exchange, hand_stream=stream, mesh_type=Loop, collider=service
    )
    sample[1]["lab"] = (
        np.stack(rows)
        if rows
        else np.zeros((0, 320, 48 if staged else 40), dtype="<i4")
    )
    versions.audit(*sample)
    if not sign and reverse:
        parent = loom.simulate(2, seed, exchange=base, hand_stream=stream)
        compare(
            (sample[0], {k: v for k, v in sample[1].items() if k != "lab"}),
            parent,
            hands=False,
        )
        need(np.array_equal(sample[2]["hand"], parent[2]["hand"]), "hand")
    return sample


def run(root, ldc, seeds, *, staged=True):
    root.mkdir()
    with collider(ldc) as service:
        for name in ("spindle", "loom"):
            dest = root / name
            dest.mkdir()
            manifest = dict(
                law="Unison Relay" if staged else "Unison Fold",
                hand=name,
                kernel=PIN,
                numpy=np.__version__,
                releases=[],
            )
            for seed in seeds:
                for choice in range(len(SETTINGS)):
                    for sign in (1, 0):
                        if staged and not sign and choice:
                            continue
                        namekey = f"{seed}_{choice}_{sign}"
                        sample = trial(name, seed, choice, sign, service, staged=staged)
                        other = trial(
                            name, seed, choice, sign, reverse=True, staged=staged
                        )
                        compare(sample, other, hands=True)
                        sha = save(sample, dest / namekey)
                        read = load(dest / namekey)
                        compare(sample, read, hands=True)
                        receipts = [
                            observer.delivered(*read, who=person, corner_bundle=True)[
                                -1
                            ]
                            for person in (0, 319)
                        ]
                        need(
                            receipts[0]["active_sha256"]
                            == receipts[1]["active_sha256"],
                            "two deliveries",
                        )
                        manifest["releases"].append(
                            dict(name=namekey, files=sha, receipts=receipts)
                        )
                        print(
                            name,
                            namekey,
                            sample[0]["passes"],
                            receipts[0]["active_sha256"],
                            flush=True,
                        )
            out = dest / "manifest.json"
            out.write_text(
                json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n"
            )
            print(sha256(out.read_bytes()).hexdigest())


LIVE = (38193, 39193, 40193, 41193)
if __name__ == "__main__":
    print("Unison Strip Relay. The final law remains open.")
    root, ldc = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True)
    for s in tuple(map(int, sys.argv[3:])) or (6093, *LIVE):
        need(s in (6093, *LIVE), "panel")
        run(root / ("pilot" if s == 6093 else "panel-" + str(s)), ldc, [s])
