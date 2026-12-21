"""Predict the next face report from a prior report on unsteered Duet tapes."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

from model.candidate_laws.duet.openwave.calorimeter import audit, meter
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    raw = gzip.decompress(meter.release.ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == meter.RAW
    edges, faces, *_ = audit.layout()
    memberships = [
        [f for f, group in enumerate(faces) if set(e) <= set(group)] for e in edges
    ]
    neighbours = [
        [g for g, group in enumerate(faces) if len(set(h) & set(group)) == 2]
        for h in faces
    ]
    assert all(len(fs) == 2 for fs in memberships)
    assert all(len(ns) == 5 for ns in neighbours)
    paid, missed = [], []
    control = Counter()
    for trial, history in enumerate(json.loads(raw)):
        seen = [0] * 20
        ticks = [0] * 20
        stops = 0
        last = {}
        questions = [0] * 12
        for kind, index, _, mask, bill, *extra in history:
            homes = faces[index] if kind == 1 else edges[index]
            full = mask == (1 << len(homes)) - 1
            bits = 0
            if kind == 0 and extra:
                assert full and len(extra) in (2, 4)
                if len(extra) == 4:
                    bits = 1 << stops
                    stops += 1
                # A matter exchange on any shared edge can spoil a forecast.
                for f in memberships[index]:
                    last.pop(f, None)
            for slot, home in enumerate(homes):
                bits |= seen[home]
                ticks[home] += (mask >> slot) & 1
            if full:
                for home in homes:
                    seen[home] = bits
            if kind != 1:
                continue
            f = index
            questions[f] += 1
            local = ticks[homes[0]]
            if f in last:
                before, known, old = last[f]
                active = full and abs(before) >= 3
                # Hold out both the next signed sum and the entire bill.
                prediction = before - (5 if before > 0 else -5) if active else before
                credit = 2 * abs(before) - 5 if active else 0
                assert extra == [prediction] and bill == -2 * credit
                if active:
                    paid.append(
                        dict(
                            trial=trial,
                            face=f,
                            question=questions[f],
                            home=homes[0],
                            ready_ticks=[old, local],
                            both_known=known,
                            before=before,
                            after=extra[0],
                            credit=credit,
                        )
                    )
                else:
                    control["stable" if full else "waiting"] += 1
                    if abs(before) >= 3:
                        control["waiting_above_threshold"] += 1
            elif bill:
                missed.append([trial, f, questions[f]])
            if bill:
                for g in neighbours[f]:
                    last.pop(g, None)
            last[f] = (extra[0], all(seen[h] == 3 for h in homes), local)
        assert stops == 2
    return dict(
        digest=meter.RAW,
        count=len(paid),
        both_known=sum(r["both_known"] for r in paid),
        unchanged=dict(control),
        without_reference=missed,
        paid=paid,
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print({k: v for k, v in result.items() if k != "paid"})
