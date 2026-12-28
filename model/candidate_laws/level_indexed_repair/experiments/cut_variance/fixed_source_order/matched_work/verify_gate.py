"""Read equal-stock gates and both ends of the subsequent exterior payments."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import after_source, book, comparison, load, meter, source  # noqa: E402


def spending(records):
    return {
        h: tuple(sum(w & 7 == op for w in words) for op in range(6))
        for h, words in records.items()
    }


def read():
    parent = load(HERE.parent / "books.json.gz")
    data = load(HERE / "books.json.gz")
    assert parent.keys() == data.keys()
    result = {}
    for seed, s in sorted(data.items()):
        base = parent[seed]
        common = {int(h): st for h, st in base["sites"].items()}
        left, right = (set(s["encountered"][key]) for key in ("4", "6"))
        eligible = left.intersection(right).difference((45, 66))
        priority = (1, 2, 4, 6)
        ordered = sorted(
            eligible, key=lambda h: (priority.index(h) if h in priority else 4, h)
        )
        assert s["enrolled"] == ordered
        out = result[seed] = dict(commonHolders=len(ordered))
        if not ordered:
            assert not s["arms"]
            continue
        holder = ordered[0]
        states, spends = {}, []
        out.update(holder=holder, arms={}, unmarked={})
        for k, arm in s["arms"].items():
            raw = book(arm["source"])
            enrolled = base["arms"][k]
            assert source(common, enrolled)["payer"] == int(k)
            for h, words in book(enrolled["atAdmission"]).items():
                assert raw[h].startswith(words)
            for h, words in raw.items():
                assert book({h: enrolled["source"][str(h)]})[h].startswith(words)
            # Unit budget at every home. Unpaired issues to the absorbing boundary
            # reduce the total available at working homes.
            stock = Counter({4: 1, 6: 1})
            for h, words in raw.items():
                stock[h] += sum(1 if b & 7 >= 3 else -1 for b in words)
            assert +stock == Counter({holder: 1}) and not -stock
            sinks = sum(
                b & 7 < 3 and common[h]["near"][b & 7] == base["sink"]
                for h, words in raw.items()
                for b in words
            )
            assert sinks == 1
            st = states[k] = after_source(common, raw)
            out["arms"][k] = dict(
                meters={dose: meter(st, b) for dose, b in arm["echoes"].items()},
                opening={
                    h: dict(
                        credit=st[h]["credit"], debit=st[h]["debit"], door=st[h]["hand"]
                    )
                    for h in (45, 66)
                },
            )
            later = book(arm["unmarked"])
            spends.append(
                spending(
                    {
                        h: raw.get(h, b"") + later.get(h, b"")
                        for h in raw.keys() | later.keys()
                    }
                )
            )
        assert spends[0] == spends[1]
        a, b = (s["arms"][k] for k in ("4", "6"))
        out["differentReadyDoors"] = [
            h
            for h in sorted(common)
            if states["4"][h]["hand"] != states["6"][h]["hand"]
        ]
        out["sameUnmarkedJournals"] = a["unmarked"] == b["unmarked"]
        out["sameMarkedJournals"] = {
            d: a["echoes"][d] == b["echoes"][d] for d in ("0", "3")
        }
        for h in (45, 66):
            out["unmarked"][h] = comparison(
                states["4"], a["unmarked"], states["6"], b["unmarked"], h
            )
        out["payerComparisons"] = {
            d: {
                h: comparison(
                    states["4"], a["echoes"][d], states["6"], b["echoes"][d], h
                )
                for h in (45, 66)
            }
            for d in ("0", "3")
        }
        print(
            seed,
            len(ordered),
            holder,
            [
                [(m["elapsed"], m["wait"]) for m in arm["meters"].values()]
                for arm in out["arms"].values()
            ],
            flush=True,
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    dest = HERE / "readings.json"
    text = json.dumps(read(), indent=2, sort_keys=True) + "\n"
    if args.record:
        dest.write_text(text)
    else:
        assert dest.read_text() == text
