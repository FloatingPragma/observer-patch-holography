"""Compare the original two-return cut and a target-originated copy at C."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(
    str(HERE.parents[3] / "source_cone_geometry/free_release/recoil_target/acquire.py")
)
J, A, B, C, D, F, Z = G["OBS"]
LAB = G["LAB"]
PEERS = G["peers"]


def issue(b, ids, u):
    if not LAB["ATTEMPT"](b, ids[u]):
        return None
    w = int(b.words(ids[u])[-1])
    assert (w & 7) < 3
    v = PEERS(u)[w & 7]
    r = int(b.words(ids[v])[-1])
    assert 3 <= r & 7 < 6 and w >> 3 == r >> 3
    return [u, v, w, r]


def copy(bank, ids, site):
    trial = LAB["reserve"](bank, [] if site is None else [ids[site]])
    if site is not None:
        LAB["admit"](trial, [ids[site]], limit=0)
    return trial


def local(bank, ids, sites):
    snap = G["snapshot"](bank, ids)
    return {
        str(s): [bank.words(ids[s]).tobytes().hex(), snap["reports"][str(s)]["copies"]]
        for s in sites
    }


def incidence(bank, ids):
    trial = copy(bank, ids, Z)
    before = local(trial, ids, (Z, C))
    received = issue(trial, ids, Z)
    assert received is not None and received[1] == C
    returned = issue(trial, ids, C)
    assert returned is None or returned[1] == Z
    return dict(
        before=before,
        incident=received,
        returned=returned,
        after=local(trial, ids, (Z, C)),
    )


def run(width):
    old = json.loads(gzip.decompress((Path(G["HERE"]) / "books.json.gz").read_bytes()))[
        str(width)
    ]
    rows = {}
    for sense in (-1, 1):
        for at_a in (1, 2):
            for first in (A, B):
                e = D if first == A else F
                nxt = PEERS(J)[(PEERS(J).index(first) + 1) % 3]
                key = f"{sense}/{at_a}/{first}"
                row = {}
                primary = old["rows"][key]
                oldstock = oldhand = None
                for mode, firstdoor, payer in (
                    ("struck", first, J),
                    ("copied", nxt, first),
                    ("old-door", first, first),
                ):
                    bank, ids = G["opening"](width, sense, (at_a, 3 - at_a), firstdoor)
                    assert G["snapshot"](bank, ids) == primary["before"]
                    hit = G["reserve_and_settle"](bank, ids, [payer])
                    seen = G["snapshot"](hit, ids)
                    if mode == "struck":
                        assert seen == primary["after"]
                        oldstock, oldhand = hit.stock.copy(), hit.hand.copy()
                    same_mechanics = bool(
                        (oldstock == hit.stock).all() and (oldhand == hit.hand).all()
                    )
                    costs = {str(u): G["price"](hit, ids, u) for u in (J, A, B, C, e)}
                    # The fixed C challenge runs freely to clearance. All new
                    # words are kept; older local history stays available separately.
                    free = G["reserve_and_settle"](hit, ids, [C])
                    if mode == "struck":
                        assert G["snapshot"](free, ids) == primary["end"]["catcher"]
                    before, after = LAB["book"](hit), LAB["book"](free)
                    suffix = {
                        str(u): word[len(before.get(u, "")) :]
                        for u, word in after.items()
                        if word != before.get(u, "")
                    }
                    tmp = copy(hit, ids, first)
                    gt = issue(tmp, ids, first)
                    page = local(tmp, ids, (e,))[str(e)][1]
                    code = (at_a if first == A else 3 - at_a) - 1
                    dated = page[code]
                    action = dated is not None and dated[0] == e
                    controls = {}
                    for label, enabled in (
                        ("conditional", action),
                        ("open", True),
                        ("closed", False),
                    ):
                        branch = copy(tmp, ids, None)
                        ticket = issue(branch, ids, e) if enabled else None
                        controls[label] = ticket
                    row[mode] = dict(
                        cut=seen,
                        prices=costs,
                        sameMechanics=same_mechanics,
                        Ctest=dict(suffix=suffix, after=local(free, ids, (C, Z))),
                        Gtest=dict(
                            ticket=gt,
                            after=local(tmp, ids, (first, e)),
                            outputs=controls,
                        ),
                    )
                    if mode in ("struck", "copied"):
                        row[mode]["second"] = incidence(hit, ids)
                    if mode == "struck":
                        row["vacant"] = incidence(bank, ids)
                rows[key] = row
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(w): run(w) for w in (3, 4)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Both collars have eight original preparations and two matched-budget controls each."
    )
