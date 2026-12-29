"""Send a single work unit through both senses of the same hexagon to the signed catch."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "converted_pair/opened_x.py"))
LAB = SOURCE["LAB"]
X, L, R, D = (SOURCE[k] for k in ("X", "L", "R", "D"))
RING = (32676864, 32670721, 33358336, 33363969, 33360896, 32674305)
SPINE = (
    32670726,
    32670723,
    33358340,
    33358343,
    33358338,
    33363973,
    33363974,
    33363971,
    33360900,
    33360903,
    33360898,
    32674309,
    32674310,
)
P = 32676871
NEAR = LAB["peers"]


def itinerary(sense):
    mid = len(SPINE) // 2
    if sense == 1:
        entry, arc = SPINE[mid::-1], RING[1:]
    else:
        entry, arc = SPINE[mid:], RING[:0:-1]
    return (*entry, *arc, RING[0], P, R, X)


def page(bank, ids, addr, station):
    val = int(bank.page[ids[station], 0])
    return [addr[(val & 0xFFFFFFFF) - 1], val >> 32] if val else None


def acquire(width, original_sense):
    result = {}
    for case in ("flight", "blank"):
        mount, ids, starts = SOURCE["DRIVE"]["mount"](
            width, original_sense, case, "V-first"
        )
        original, _ = SOURCE["flight"](width, original_sense, case, X, assay=False)
        old = LAB["book"](original)
        addr = {i: u for u, i in ids.items()}
        touched = {*SPINE, *RING, P, R, L}
        assert all(
            not original.credit[ids[u]] and not original.debit[ids[u]] for u in touched
        )
        assert all(original.stock[ids[u]] == 1 for u in touched - {L})
        for sense in (-1, 1):
            path = itinerary(sense)
            hand, stock = mount.hand.copy(), mount.stock.copy()
            for u, v in [(D, X), *zip(path, path[1:]), (X, L)]:
                hand[ids[u]] = NEAR(u).index(v)
            stock[ids[L]] = 0
            for tags in ("ordered", "quiet", "joined", "two"):
                mask = mount.mask.copy()
                if tags in ("ordered", "two"):
                    for u, bits in [
                        (RING[2], 1),
                        (RING[4], 2),
                        (RING[0], 4 if tags == "ordered" else 0),
                    ]:
                        mask[ids[u]] = bits
                elif tags == "joined":
                    mask[ids[SPINE[len(SPINE) // 2]]] = 7
                cold = LAB["SP"]["Settlement"](
                    replace(mount, hand=hand, stock=stock, mask=mask)
                ).advance()
                first = [ids[u] for u in starts]
                rest = LAB["reserve"](cold, first)
                LAB["admit"](rest, first)
                assert rest.settled and LAB["book"](rest) == old
                assert rest.mask[ids[X]] == 0 and not rest.page[ids[X]].any()
                openings = (
                    ("source", "short", "off") if tags == "ordered" else ("source",)
                )
                for opening in openings:
                    donor = {
                        "source": path[0],
                        "short": RING[2 if sense == 1 else 4],
                        "off": None,
                    }[opening]
                    funds = [] if donor is None else [ids[donor]]
                    bank = LAB["reserve"](rest, funds)
                    LAB["admit"](bank, funds)
                    assert bank.settled
                    sites = touched | {X}
                    logs = {}
                    for u in sites:
                        i = ids[u]
                        before = int(rest.credit[i] + rest.debit[i])
                        logs[u] = [
                            int(rest.credit[i]),
                            int(rest.debit[i]),
                            bank.words(i)[before:].tobytes().hex(),
                        ]
                    assert sum(len(v[2]) // 2 for v in logs.values()) == int(
                        (bank.credit - rest.credit + bank.debit - rest.debit).sum()
                    )
                    result[f"{case}/{sense}/{tags}/{opening}"] = dict(
                        source=donor,
                        events=logs,
                        pair={u: page(bank, ids, addr, u) for u in sites},
                        labels={u: int(mask[ids[u]]) for u in sites if mask[ids[u]]},
                        priority={
                            u: [addr[j] for j in bank.priority[ids[u]] if j >= 0]
                            for u in sites
                        },
                        neighbours={u: NEAR(u) for u in sites},
                        capture=[
                            len(old),
                            int(rest.debit.sum()),
                            rest.words(ids[X]).tobytes().hex(),
                        ],
                    )
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(t): acquire(3, t) for t in (-1, 1)}
    for t in (-1, 1):
        assert data[str(t)] == acquire(4, t)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Source, shared-aperture and signed-catch records reproduced on both collars."
    )
