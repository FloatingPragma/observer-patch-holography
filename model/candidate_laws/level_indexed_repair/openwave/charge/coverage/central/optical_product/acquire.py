"""Pay for two joined-aperture probes on the exact paired-star optical cuts."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPT = (
    HERE.parents[4]
    / "experiments/particle_identification/photon/charged_target/converted_pair"
)
RIG = run_path(str(OPT / "paired_star.py"))
LAB, DRIVE, EXP, STAR, PHASE = (
    RIG[k] for k in ("LAB", "DRIVE", "EXP", "STAR", "PHASE")
)
B, T, D, W = (RIG[k] for k in ("B", "S", "D", "W"))
SITES = (*STAR["STAR"], *(u for u in RIG["NEGATIVE_ARM"] if u not in STAR["STAR"]))
assert len(set(SITES)) == len(SITES) == 7
NAMES = dict(zip("CTMZNDW", SITES, strict=True))
assert all(NAMES[k] == DRIVE[k] for k in NAMES)


def records(width):
    paired = json.loads(gzip.decompress((OPT / "paired_star.json.gz").read_bytes()))
    out = {}
    for key, old in paired["trials"].items():
        sign, case = key.split("/")
        mesh, ids, starts = DRIVE["mount"](
            width, int(sign), "flight" if case == "bypass" else case, "V-first"
        )
        if case == "bypass":
            hand = mesh.hand.copy()
            hand[ids[B]] = LAB["peers"](B).index(D)
            mesh = replace(mesh, hand=hand)
        cold = LAB["SP"]["Settlement"](mesh).advance()
        assert cold.settled and not LAB["book"](cold)

        def probe(label, bank, dose=""):
            assert label not in out
            out[label] = {
                mode: PHASE["readout"](
                    bank,
                    ids,
                    [NAMES[c] for c in dose],
                    path=SITES,
                    pattern=(NAMES[mode],),
                    warm=0,
                    period=105,
                )
                for mode in "WD"
            }

        if key == "1/blank":
            for a in range(4):
                for b in range(3):
                    probe(f"train/{a}/{b}", cold, "T" * a + "M" * b)
            for a in range(3):
                for b in range(3):
                    probe(f"panel/{a}/{b}", cold, "D" * a + "W" * b)
            for dose in ("DDD", "WWW", "TD", "C", "N", "Z"):
                probe("test/" + dose, cold, dose)
        funds = [ids[u] for u in starts]
        assert old["start"] == (starts[0] if starts else None)
        flight = LAB["reserve"](cold, funds)
        LAB["admit"](flight, funds)
        path = (
            DRIVE["READ"]["path_of"](LAB["book"](flight), starts[0]) if starts else []
        )
        for name, ref in old["prefixes"].items():
            if name == "base":
                bank, route = cold, []
            elif name == "final":
                bank, route = flight, path
            else:
                home = dict(entry=B, at_T=T, back_B=B, at_D=D)[name]
                idx = path.index(home, path.index(B) + 1 if name == "back_B" else 0)
                bank = LAB["reserve"](cold, funds)
                LAB["admit"](bank, funds, limit=idx + starts[0] % 2)
                route = path[: idx + 1]
            assert EXP["RIG"]["serialize"](LAB["book"](bank), route) == ref
            for u in (*SITES, B):
                assay = EXP["assay"](bank, ids, u)
                assert json.loads(json.dumps(assay)) == old["prices"][name][str(u)]
            probe(f"{key}/{name}", bank)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = records(3)
    assert data == records(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(f"Identical P books on two collars for {len(data)} pairs of probes.")
