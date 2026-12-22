"""Conditional sign scores with the other selected charge's link kicks omitted."""

from math import fsum, log
import json
import numpy as np

from ...chime import sphere
from ...unison_loom import connection
from ..turnaround import forecast
from . import audit, read, settle

HERE = settle.HERE
THRESHOLD = log(200)
# Key is the target charge. Direction names identify source and then target.
DIRECTIONS = {-1: "double_to_vacancy", 1: "vacancy_to_double"}


def masks(info, tape, rows):
    """Mark transfers once, on the living discrepancy side of the appointment."""
    result = {q: np.zeros(tape["lo"].shape, bool) for q in DIRECTIONS}
    for row in rows:
        q = row["q"]
        moves = []
        for t, e, i, j, _, _, word, _ in row["events"]:
            u, v, x = (word // m % 3 for m in (27, 9, 3))
            if u != 1 + q:
                raise ValueError("lost source")
            if abs(u - v) == 2:
                if [t, e, i, j] != row["cancel"]:
                    raise ValueError("different cancellation")
                break
            if u != x:
                if v != 1 or x != 1 or any(m[t - 1, e] for m in result.values()):
                    raise ValueError("invalid or duplicated movement")
                result[q][t - 1, e] = True
                moves.append(t)
        else:
            raise ValueError("missing cancellation")
        if len(moves) != row["hops"] or sorted(set(moves)) != row["movement"]:
            raise ValueError("wrong movement labels")

    # Rebuild the same masks from incoming sites, including any final moving write.
    mesh = connection.Mesh(info)
    codes = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    sites = [r["origin"] for r in rows]
    for t, lab in enumerate(tape["lab"], 1):
        paths, _, gain = audit._paths(mesh.ends, lab, codes[:, t - 1].astype(int))
        check = {q: set() for q in result}
        for k, r in enumerate(rows):
            if r["t"] < t:
                continue
            calls, sites[k], live = paths[sites[k]]
            if live != (t < r["t"]):
                raise ValueError("wrong release")
            for e, i, j, single, swap in calls:
                if single and swap:
                    if gain[e] != (r["q"] if i > j else -r["q"]):
                        raise ValueError("wrong signed gain")
                    check[r["q"]].add(e)
        for q, mask in result.items():
            if check[q] != set(np.flatnonzero(mask[t - 1])):
                raise ValueError("different movement mask")
    return result


def predict(info, tape, rows, omit_edges=None):
    """Compare spectral pulse transport with native Mesh at each release."""
    seqs = forecast.transforms(info, tape, rows, omit_edges=omit_edges)
    direct = audit.forecast(info, tape, rows, omit_edges=omit_edges)
    out = []
    for row, seq, ref in zip(rows, seqs, direct, strict=True):
        hand = forecast.field.RESET
        for _, gate, _ in seq:
            hand = gate @ hand
        amp = hand[0] + (-1j if row["j"] % 2 else 1) * hand[3]
        p = float(abs(amp) ** 2 / 2)
        error = abs(p - ref["p"])
        if not (0 <= p <= 1 and error <= read.PAD):
            raise ArithmeticError("inconsistent forecast")
        out.append((p, error))
    return out


def extract(info, tape, signs):
    rows = read.select(info, tape["lab"])
    omit = masks(info, tape, rows)
    nominal = predict(info, tape, rows)
    scored = []
    for q, direction in DIRECTIONS.items():
        ids = [k for k, r in enumerate(rows) if r["q"] == q]
        targets = [rows[k] for k in ids]
        if not targets:
            continue
        other = predict(info, tape, targets, omit[-q])
        for k, (b, err) in zip(ids, other, strict=True):
            row = rows[k]
            p, delta = nominal[k]
            t, j = row["t"], row["j"]
            s = int(signs[t - 1, j])
            if abs(s) != 1:
                raise ValueError("missing sign")
            x, y = (p, b) if s == 1 else (1 - p, 1 - b)
            scored.append(
                dict(
                    origin=row["origin"],
                    t=t,
                    j=j,
                    direction=direction,
                    ambiguous=row["ambiguous"],
                    sign=s,
                    p=p,
                    omitted=b,
                    error=max(delta, err),
                    score=log((x - read.PAD) / (y + read.PAD)),
                )
            )
    if len({(r["t"], r["j"]) for r in scored}) != len(rows):
        raise ValueError("reused or lost release")
    return dict(
        vacancy_moves=int(omit[-1].sum()),
        double_moves=int(omit[1].sum()),
        signs=scored,
    )


def summary(starts):
    rows = [r for start in starts for r in start["signs"]]

    def stats(group):
        return dict(
            n=len(group),
            score=fsum(r["score"] for r in group),
            max_probability_shift=max(
                (abs(r["p"] - r["omitted"]) for r in group), default=0
            ),
            max_error=max((r["error"] for r in group), default=0),
        )

    return dict(
        vacancy_moves=sum(s["vacancy_moves"] for s in starts),
        double_moves=sum(s["double_moves"] for s in starts),
        joint=stats(rows),
        **{
            d: stats([r for r in rows if r["direction"] == d])
            for d in DIRECTIONS.values()
        },
    )


def report():
    data = {k: extract(*settle.read(k)) for k in settle.cases(settle.ROOT)}
    panels = {}
    for level in ("L3", "L2"):
        panel = summary([s for k, s in data.items() if k.startswith(level)])
        panels[level] = dict(**panel, above=panel["joint"]["score"] > THRESHOLD)
    return dict(
        plan=settle.digest(HERE / "CURRENT_PLAN.md"),
        view=settle.digest(settle.ROOT / "hashes.json"),
        pad=read.PAD,
        threshold=THRESHOLD,
        panels=panels,
        starts={k: summary([s]) for k, s in data.items()},
        reports={k: s["signs"] for k, s in data.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
