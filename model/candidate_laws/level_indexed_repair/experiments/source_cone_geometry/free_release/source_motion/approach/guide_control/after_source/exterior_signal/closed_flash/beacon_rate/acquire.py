"""A beacon schedules all releases by its own pilot receipts while V's pilot runs."""

from pathlib import Path
from runpy import run_path
import sys
import json
import gzip

HERE = Path(__file__).resolve().parent
MOUNT = run_path(str(HERE.parent / "acquire.py"))
OPT = MOUNT["OPT"]
N = 40


def train(
    base,
    active,
    quiet,
    ring,
    drive,
    layers,
    loc,
    reg,
    words,
    clock,
    bids,
    send,
    *,
    pause=None,
):
    from continuation import reserve, advance_reserved

    after, extra = (0, 0) if pause is None else pause
    if pause is not None and not (1 <= after < N and extra > 0):
        raise ValueError(
            "A pause needs a release inside the train and a positive pilot count."
        )
    if sum(map(len, drive.values())) == 8:
        return {}
    assert sum(map(len, drive.values())) == 4 * (len(ring) - 1)
    e = ring[2]
    near = set(layers[0])
    (v,) = [p for p in near if p % 10**6 == 788056]
    (dv,) = [p for p in reg(v)["doors"] if p % 10**6 == 788045]
    de = 12
    for m, d in ((e, de), (v, dv)):
        assert m in reg(d)["doors"] and d in reg(m)["incoming"]
    assert de in near and dv not in near and {de, dv}.isdisjoint(ring)
    assert dv not in reg(de)["doors"]
    full_no = {str(j): bytes(base.words(loc(j))).hex() for j in ring}
    rows = {}
    for label, opening in (("drive", active), ("quiet", quiet)):
        for step in (12, 16):
            for phase in (3, 7):
                for enabled in (True, False) if phase == 3 and step == 12 else (True,):
                    turns = phase + (N - 1) * step + 12 + extra
                    motors = (de, dv)
                    pool = {
                        loc(d): 3 * turns + 1 - int(opening.stock[loc(d)])
                        for d in motors
                    }
                    run = reserve(opening, {**pool, loc(e): N})
                    advance_reserved(run, pool, limit=0)
                    counts = {e: 0, v: 0}
                    due = phase
                    pending = False
                    admissions = []
                    captures = []
                    while not run.settled:
                        head = {p: sum(clock(run, p)) for p in near | {e}}
                        OPT["TIMED"]["advance_clocks"](run, loc, reg, clock, motors)
                        for p, i in head.items():
                            for j, byte in enumerate(run.words(loc(p))[i:], i + 1):
                                op = int(byte) % 8
                                if op < 3:
                                    continue
                                who = reg(p)["incoming"][op - 3]
                                if who in motors:
                                    if p == e:
                                        assert who == de
                                        counts[e] += 1
                                        if counts[e] == due and len(admissions) < N:
                                            assert not pending
                                            admissions.append(j)
                                            if enabled:
                                                pending = True
                                                advance_reserved(run, [loc(e)], limit=0)
                                            due += step
                                            if len(admissions) == after:
                                                due += extra
                                    if p == v:
                                        assert who == dv
                                        counts[v] += 1
                                elif p in near:
                                    assert pending, (
                                        p,
                                        j,
                                        counts,
                                        label,
                                        step,
                                        phase,
                                        len(admissions),
                                    )
                                    OPT["RET"](run, loc(p))
                                    captures.append([p, j])
                                    pending = False
                    assert (
                        not pending
                        and counts == {e: turns, v: turns}
                        and len(admissions) == N
                    )
                    assert len(captures) == (N if enabled else 0)
                    fresh = words(opening, run)
                    rows[f"{label}/{step}/{phase}/{int(enabled)}"] = dict(
                        words=fresh,
                        prior={
                            p: bytes(opening.words(loc(int(p)))).hex() for p in fresh
                        },
                        admissions=admissions,
                        captures=captures,
                        prices=[bids(opening), bids(run)],
                    )
    return dict(
        emitter=e,
        receiver=v,
        motors=[de, dv],
        near=sorted(near),
        prior=full_no,
        drive=drive,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = {str(w): MOUNT["capture"](w, readout=train) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Uninterrupted beacon and receiver pilots reproduce on both Level 202 collars."
    )
