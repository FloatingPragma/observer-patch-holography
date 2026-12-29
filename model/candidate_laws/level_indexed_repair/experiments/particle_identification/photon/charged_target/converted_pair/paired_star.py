"""Read both grounded stars at successive receipts of one unpumped optical release."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
STAR = run_path(str(HERE / "star.py"))
PHASE, LAB, DRIVE, EXP = (STAR[k] for k in ("PHASE", "LAB", "DRIVE", "EXP"))
N, Z, S, B = (STAR[k] for k in ("N", "Z", "S", "B"))
D, W = DRIVE["D"], DRIVE["W"]
NEGATIVE_ARM = (N, Z, D, W)


def negative(cut, ids, extra=()):
    return PHASE["readout"](
        cut, ids, extra, path=NEGATIVE_ARM, pattern=(Z, Z, D, W), warm=72, period=72
    )


def trial(width, turn, case, standards):
    mesh, ids, starts = DRIVE["mount"](
        width, turn, "flight" if case == "bypass" else case, "V-first"
    )
    if case == "bypass":
        hand = mesh.hand.copy()
        hand[ids[B]] = LAB["peers"](B).index(D)
        mesh = replace(mesh, hand=hand)
    cold = LAB["SP"]["Settlement"](mesh).advance()
    assert cold.settled and not LAB["book"](cold)
    if case == "blank" and turn == 1:
        standards["base"] = negative(cold, ids)
        for u in (Z, D, W):
            for n in (1, 2):
                standards[f"{u}/{n}"] = negative(cold, ids, [u] * n)
        standards["D+W"] = negative(cold, ids, [D, W])
    funds = [ids[u] for u in starts]
    flight = LAB["reserve"](cold, funds)
    LAB["admit"](flight, funds)
    before = LAB["book"](flight)
    route = DRIVE["READ"]["path_of"](before, starts[0]) if starts else []
    raw = EXP["RIG"]["serialize"](before, route)
    row = {
        "start": starts[0] if starts else None,
        "books": raw,
        "cuts": {},
        "prefixes": {},
        "prices": {},
    }

    def panel(name, cut, path):
        sites = sorted(set(STAR["STAR"]) | set(NEGATIVE_ARM) | {B})
        row["prices"][name] = {u: EXP["assay"](cut, ids, u) for u in sites}
        row["cuts"][name] = [STAR["readout"](cut, ids), negative(cut, ids)]
        row["prefixes"][name] = EXP["RIG"]["serialize"](LAB["book"](cut), path)

    panel("base", cold, [])
    panel("final", flight, route)
    if case in ("blank", "miss"):
        return row
    for name, home in (("entry", B), ("at_T", S), ("back_B", B), ("at_D", D)):
        if home not in route or (name == "back_B" and route.count(B) == 1):
            continue
        idx = (
            route.index(home)
            if name != "back_B"
            else route.index(B, route.index(B) + 1)
        )
        if idx == 0:
            continue
        bank = LAB["reserve"](cold, funds)
        LAB["admit"](bank, funds, limit=idx + starts[0] % 2)
        panel(name, bank, route[: idx + 1])
    return row


def take(width):
    data = {"trials": {}, "standards": {}}
    for t in (1, -1):
        for c in ("flight", "last", "blank", "miss", "capture", "bypass"):
            data["trials"][f"{t}/{c}"] = trial(width, t, c, data["standards"])
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "paired_star.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Both receiver readings agree across collars on twelve unpumped optical trials."
    )
