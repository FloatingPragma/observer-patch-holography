"""Independent work surveys at the original two-prong impact."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BURST = run_path(str(HERE.parent / "acquire.py"))
G, LAB = BURST["G"], BURST["LAB"]
X, R, L, D = (BURST[k] for k in ("X", "R", "L", "D"))
SITES = (X, R, L, D)
# Both older campaigns import an unrelated module as "acquire".
optical_acquire = sys.modules.pop("acquire", None)
RULER = run_path(
    str(HERE.parents[3] / "recoil/equal_impulse/incoming/common_ruler/acquire.py")
)
if optical_acquire is not None:
    sys.modules["acquire"] = optical_acquire


def survey(b, ids, radius):
    core = {X}
    for _ in range(radius):
        core |= {v for u in core for v in LAB["peers"](u)}
    watched = core | {v for u in core for v in LAB["peers"](u)}
    addr = lambda j: 2 * b.a.names[int(j) // 2] + int(j) % 2
    assert all(u in ids for u in watched)
    near = {u: list(LAB["peers"](u)) for u in core}
    assert all([addr(j) for j in b.near[ids[u]]] == vs for u, vs in near.items())
    prior = {u: [addr(j) for j in b.priority[ids[u]] if j >= 0] for u in watched}
    return dict(
        ends=SITES,
        near=near,
        priority=prior,
        dose=384,
        stock={u: int(b.stock[ids[u]]) for u in watched},
        hand={u: int(b.hand[ids[u]]) for u in core},
        commissioning=RULER["commission"](b, core, watched, ids),
        rows={
            str(buyer): RULER["survey"](b, core, watched, ids, buyer, 384)
            for buyer in (None, *SITES)
        },
    )


def capture(width):
    output = {}
    for sense, exit_site in ((1, R), (-1, R), (1, L)):
        ids, openings = G["prepare"](width, sense, exit_site)
        for mode, orig in openings.items():
            b = BURST["fund"](orig, ids, [R] * 4)
            steps = []
            charts = {}
            for _ in range(4):
                steps.append(BURST["PREV"]["pay"](b, ids, R))
            for _ in range(2):
                steps.append(BURST["PREV"]["pay"](b, ids, X))
            key = f"{sense}/{exit_site}/{mode}"
            for k, state in (("opening", orig), ("products", b)):
                if mode == "optical":
                    charts[k] = {
                        str(radius): survey(state, ids, radius) for radius in (1, 2)
                    }
            output[key] = dict(
                past={u: orig.words(ids[u]).tobytes().hex() for u in BURST["W"]},
                steps=steps,
                charts=charts,
            )
    return output


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    a = {str(w): capture(w) for w in (3, 4)}
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if sys.argv[1:] and not dst.exists():
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print(
        "Native two-prong events and commissioned work columns reproduced on both collars."
    )
