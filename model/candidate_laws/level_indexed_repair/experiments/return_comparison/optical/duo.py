"""Two local clocks sharing one optical radar release. Read through settlement."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
LAB, D, N, X, peers, mount, history, S = (
    BASE[k] for k in ("LAB", "D", "N", "X", "peers", "mount", "history", "S")
)
G = run_path(str(BASE["SCAN"] / "speed/radar/guides.py"))
W, V, K, B, J = G["PILOT"]
H, M, U, C = 32670723, 32670721, 32670742, 32676879
MARK = (W, H, 32670744, 32670751, 32670746, 32670741, U, B)
RADAR = BASE["SCAN"].parents[2] / "propagation/ordinary_front/radar/acquire.py"
listen_at = run_path(str(RADAR))["listen_at"]


def exposure(width, sense, q, z, length, control, flip_b, flip_w, readers=None):
    mesh, ids, starts = mount(width, sense, "flight", "V-first")
    assert not mesh.active[ids[33358365]]
    assert mesh.near[ids[33358354], peers(33358354).index(33358365)] == mesh.sink
    stock, hand, priority = mesh.stock.copy(), mesh.hand.copy(), mesh.priority.copy()
    sites = set()

    def face(u, v, count=1):
        assert mesh.active[ids[u]] and mesh.active[ids[v]]
        sites.add(u)
        stock[ids[u]] = count
        hand[ids[u]] = peers(u).index(v)

    for u, v in zip(S[1:-1], S[2:], strict=True):
        face(u, v)
    for u, v in zip(G["PILOT"][1:-1], G["PILOT"][2:], strict=True):
        face(u, v)
    for u, v in zip(MARK[1:-1], MARK[2:], strict=True):
        face(u, v)
    face(W, H)
    face(J, (B, X, C)[q])
    face(X, J, 0)
    face(C, J)
    if z:
        face(32670744, 32670733)
        face(32670733, 32670734 if z == 2 else 32670744)
        face(32670734, 32670733)
    if length != 12:
        face(32676871, 32676864)
    if length == 10:
        face(M, 33358336)
        face(33358336, M)
    if control == "no-marker":
        stock[ids[U]] = 0
    hand[ids[D]] = peers(D).index(N if control == "miss" else X)
    for site, flip in ((B, flip_b), (W, flip_w)):
        if flip:
            priority[ids[site]] = priority[ids[site], ::-1].copy()

    rev = width == 9
    opening = replace(mesh, stock=stock, hand=hand, priority=priority)
    if readers:
        opening, relabel = listen_at(opening, *(ids[u] for u in readers))
        ids = {u: int(relabel[i]) for u, i in ids.items()}
    cold = LAB["SP"]["Settlement"](opening).advance(reverse=rev)
    assert cold.settled and not cold.mask.any() and not LAB["book"](cold)
    source, grants = [ids[u] for u in starts], [ids[W]]*2
    bank = LAB["reserve"](cold, source + grants)
    LAB["admit"](bank, source, reverse=rev)
    before = LAB["book"](bank)
    key = f"{sense}/" + ("diverted" if control == "miss" else "caught")
    assert bank.settled and {str(u): s for u, s in before.items()} == history[key]
    assert set(before).isdisjoint(sites - {X})
    LAB["admit"](bank, grants, reverse=rev)
    assert bank.settled and not bank.remaining
    final = LAB["book"](bank)
    assert all(final[u].startswith(words) for u, words in before.items())
    suffix = {str(u): words[len(before.get(u, "")):] for u, words in final.items()
              if words != before.get(u, "")}
    if readers:
        return suffix, [bank.front[side, :int(bank.credit[ids[u]])].tolist()
                        for side, u in enumerate(readers)]
    names = {i: u for u, i in ids.items()}
    names[-1] = names[mesh.sink] = None
    slots = {u: [names[i] for i in mesh.priority[ids[int(u)]]] for u in suffix}
    return suffix, slots


def panel(args):
    width, sense = args
    tests = [(*case, "both") for case in product(range(3), range(3), (8, 10, 12))]
    tests.extend((q, q-1, 10, control) for q in (1, 2) for control in ("miss", "no-marker"))
    roster, trials = {}, {}
    for case in tests:
        key = "/".join(map(str, case))
        trials[key] = []
        for flip_b, flip_w in product(range(2), repeat=2):
            suffix, slots = exposure(width, sense, *case, flip_b, flip_w)
            for u, slot in slots.items():
                assert roster.setdefault(u, slot) == slot
            trials[key].append(suffix)
    print(width, sense, len(trials), flush=True)
    return dict(slots=roster, trials=trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with ProcessPoolExecutor(max_workers=4) as pool:
        panels = list(pool.map(panel, [(w, s) for w in (8, 9) for s in (-1, 1)]))
    assert panels[:2] == panels[2:]
    file = HERE / "duo.json.gz"
    if sys.argv[1:] == ["--write"] and not file.exists():
        file.write_bytes(gzip.compress(json.dumps(panels[:2]).encode(), mtime=0))
    assert panels[:2] == json.loads(gzip.decompress(file.read_bytes()))
    print("Both optical collars agree.")
