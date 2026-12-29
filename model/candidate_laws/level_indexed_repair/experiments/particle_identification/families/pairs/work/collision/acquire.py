"""Cross three captured deposits with three real probe donors at one receiver."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from transfer import PARENT, WELLS, chart, fly, guides, issue, launch, prepared  # noqa: E402


@cache
def probe_route():
    bank, loc, _ = prepared(13, 0)
    paths, receiver, payee = guides()
    used = {site for path in paths for site in path} | {payee}
    used.update(
        int(u)
        for trial in PARENT["trials"].values()
        for frame in trial["flight"]
        for u in frame
    )
    options = {
        2 * h + lane
        for k, h in enumerate(bank.names)
        for lane in (0, 1)
        if bank.active[2 * k + lane] and not bank.stock[2 * k + lane]
    } - used
    paths = [(receiver,)]
    for _ in range(3):
        paths = [
            (*path, v)
            for path in paths
            for v in sorted(chart(path[-1]))
            if v in options and v not in path
        ]
    return min(paths)


def unmarked(frames):
    return [
        {u: bytes(b & 7 for b in bytes.fromhex(s)).hex() for u, s in frame.items()}
        for frame in frames
    ]


def acquire(wide):
    route = probe_route()
    paths, receiver, payee = guides()
    rosters = [{}, {}]
    rows = {}
    for priority, roster in enumerate(rosters):
        base, loc, ring = prepared(wide, priority)
        stock = base.stock.copy()
        hand = base.hand.copy()
        for u, v in zip(route[1:], route):
            assert base.active[loc(u)] and stock[loc(u)] == 0
            stock[loc(u)] = 1
            hand[loc(u)] = chart(u).index(v)
        for setting in ("coded", "cycled", "erased"):
            for j, donor in enumerate((*route[1:], None)):
                mask = base.mask.copy()
                assert not mask.any()
                if setting != "erased":
                    for i, u in enumerate(WELLS):
                        mask[loc(u)] = 1 << i
                    if donor is not None:
                        mask[loc(donor)] = 1 << ((j + int(setting == "cycled")) % 3)
                mesh = replace(base, hand=hand, stock=stock, mask=mask)
                for mode in (
                    "0",
                    "2",
                    "4",
                    "standard0",
                    "standard2",
                    "standard4",
                    "blank",
                ):
                    origin = mode if mode in ("0", "2", "4") else "pilots"
                    starts = launch(ring, short=0, pilots=1, mode=origin)
                    if mode.startswith("standard"):
                        starts.append(WELLS[int(mode[-1]) // 2])
                    bank, flight = fly(mesh, loc, starts, roster)
                    original = PARENT["trials"][f"{priority}/0/1/{origin}"]["flight"]
                    assert unmarked(flight) == original
                    held, transfer = issue(bank, [loc(u) for u in WELLS], roster)
                    final, collision = issue(
                        held, [loc(donor)] if donor is not None else [], roster
                    )
                    assert held.credit[loc(payee)] == 0
                    rows[f"{priority}/{setting}/{mode}/{j}"] = dict(
                        deposit=transfer,
                        collision=collision,
                        receiver=final.words(loc(receiver)).tobytes().hex(),
                        payee=final.words(loc(payee)).tobytes().hex(),
                    )
    return dict(
        wells=WELLS,
        firstPaths=paths,
        probe=route,
        payee=payee,
        rosters=rosters,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = acquire(13)
    assert acquire(15) == result
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        f"Verified {len(result['rows'])} collisions and controls on each of two collars."
    )
