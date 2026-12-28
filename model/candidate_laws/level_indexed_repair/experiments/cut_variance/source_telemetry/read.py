"""Verify local balance and paid returns without exposing the setting to 0's decoder."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parent
sys.path.insert(0, str(CUT / "profile_reading/inner_query/relay"))
from readback import after_source, book, incidence, load  # noqa: E402

MASKS = (0, 4, 8, 12)
FIELDS = {4: (6, 2, 4), 6: (24, 8, 16)}


def central(local):
    if len(local) < 160:
        return {}, None
    answers = {}
    for h, (field, zero, one) in FIELDS.items():
        positives = [
            (i, w >> 3 & field)
            for i, w in enumerate(local[:160])
            if (w & 7) >= 3 and (w >> 3) & field
        ]
        if positives:
            i, symbol = positives[0]
            assert symbol in (zero, one) and all(v == symbol for _, v in positives)
            answers[h] = (i, int(symbol == one))
    if len(answers) == 2:
        return answers, 4 * (1 - answers[4][1]) + 8 * (1 - answers[6][1])
    return answers, None


def route(records, issued, received, home, row, open_entry):
    field = FIELDS[home][0]
    first = {}
    for record in records:
        h, _, _, op, _, payload = record
        if op >= 3 and payload & field:
            first.setdefault(h, record)
    path = []
    while True:
        h, entry, credit, op, t, payload = row
        sender = t[0]
        paid = records[issued[t]]
        assert op >= 3 and records[received[t]] == row and paid[5] == payload
        path.append((t, h, paid[1], paid[2], entry, credit))
        if sender == home:
            assert paid[1] > open_entry
            break
        row = first[sender]
        assert row[1] < paid[1] and row[5] & field == payload & field
    return list(reversed(path))


def run():
    active = load(HERE / "native.json.gz")
    queries = load(CUT / "profile_reading/inner_query/questions.json.gz")
    assert set(active) == {"1499", "1500", "1501"}
    out = {}
    for seed, experiment in active.items():
        folder = CUT / "nested_sources" if seed == "1501" else CUT
        raw = load(folder / f"books-202-{seed}.json.gz")
        sites = {int(h): v for h, v in raw["sites"].items()}
        cold = book(experiment["coldBooks"])
        for h, word in cold.items():
            assert sum(w < 3 for w in word) == sites[h]["debit"]
            assert sum(w >= 3 for w in word) == sites[h]["credit"]
            assert sites[h]["debit"] - sites[h]["credit"] == 3
        for label, trial in experiment["trials"].items():
            m, mode = label.split("/")
            source = book(raw["modes"]["location"]["runs"][m]["words"])
            state = after_source(sites, source)
            ordinary = book(queries[seed][m]["32"])
            words = book(trial["words"])
            assert words.keys() == ordinary.keys()
            assert all(
                bytes(w & 7 for w in row) == bytes(w & 7 for w in ordinary[h])
                for h, row in words.items()
            )
            records, _, _, issued, received, _, _ = incidence(state, words)
            tagged = mode != "muteQuestion"
            assert all(
                bool(w >> 3 & 1) == tagged for row in words.values() for w in row
            )
            local = {h: [r for r in records if r[0] == h] for h in (0, 4, 6)}
            reports = {}
            for h in FIELDS:
                q = next(
                    (i for i, r in enumerate(local[h]) if r[3] >= 3 and r[5] & 1), None
                )
                native = trial["reports"].get(str(h))
                if q is None:
                    assert native is None
                    continue
                assert q == 0
                r = local[h][q]
                # The reporting instrument uses the entire local prefix. A
                # second count restricted to source work checks its meaning.
                funded = sum(1 if (w & 7) < 3 else -1 for w in source.get(h, b""))
                ledger = (
                    cold[h]
                    + bytes(w & 7 for w in source.get(h, b""))
                    + bytes(w & 7 for w in words[h][:q])
                )
                paid = sum(w < 3 for w in ledger)
                got = len(ledger) - paid
                assert (paid, got) == (native["priorIssues"], native["priorReceipts"])
                assert paid - got - 3 == funded == native["answer"]
                assert funded == int(not (int(m) & (4 if h == 4 else 8)))
                assert (
                    native["firstQuestionEntry"],
                    native["firstQuestionCredit"],
                ) == r[1:3]
                assert len(ledger) + 1 == r[1]
                assert r[1] <= native["armedAfterEntry"] and not any(
                    rec[3] < 3
                    for rec in local[h]
                    if r[1] < rec[1] <= native["armedAfterEntry"]
                )
                reports[h] = {
                    "issues": paid,
                    "receipts": got,
                    "count": funded,
                    "firstQuestionTicket": r[4],
                    "at": r[1:3],
                    "armedAfterEntry": native["armedAfterEntry"],
                }
            answers, decoded = central(words.get(0, b""))
            stop = local[0][159][1:3] if len(local[0]) >= 160 else None
            traces = {}
            for h, (i, n) in answers.items():
                assert n == (
                    (1 - reports[h]["count"]) if mode == "swap" else reports[h]["count"]
                )
                assert mode != f"mute{h}"
                traces[h] = {
                    "answer": n,
                    "queryEntry": i + 1,
                    "path": route(
                        records,
                        issued,
                        received,
                        h,
                        local[0][i],
                        reports[h]["armedAfterEntry"],
                    ),
                }
            if mode == "muteQuestion":
                assert not reports and not answers and decoded is None
            if decoded is not None:
                assert decoded == (int(m) ^ 12 if mode == "swap" else int(m))
            out[f"{seed}/{label}"] = {
                "reports": reports,
                "receiverReadings": traces,
                "closedAt": stop,
                "decoded": decoded,
            }
    desired = {f"{s}/{m}/on" for s in (1499, 1500, 1501) for m in MASKS}
    controls = {
        f"1501/{m}/{mode}" for m in MASKS for mode in ("muteQuestion", "swap")
    } | {"1501/4/mute4", "1501/4/mute6"}
    assert set(out) == desired | controls
    assert all(out[key]["decoded"] == int(key.split("/")[1]) for key in desired)
    assert all(out[f"1501/{m}/swap"]["decoded"] == m ^ 12 for m in MASKS)
    assert set(out["1501/4/mute4"]["receiverReadings"]) == {6}
    assert set(out["1501/4/mute6"]["receiverReadings"]) == {4}
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "receipts.json"
    if a.record:
        dest.write_text(data)
    else:
        assert data == dest.read_text()
