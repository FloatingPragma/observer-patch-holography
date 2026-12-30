"""Check funded local histories, paired working tickets and numbered terminal issues."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def archive(stem):
    return json.loads(gzip.decompress((HERE / (stem + ".json.gz")).read_bytes()))


def roster(panel):
    offices = {int(k): v for k, v in panel["roster"].items()}
    assert len({r[2] for r in offices.values()}) == len(offices)
    for u, (doors, incoming, _) in offices.items():
        assert sorted(v for v in doors if v != panel["sink"]) == sorted(
            v for v in incoming if v >= 0
        )
        assert all(v == panel["sink"] or offices[v][0].count(u) == 1 for v in doors)
    return offices


def receipt(offices, sink, shot, vacancies, versions):
    home, dose, version, pages = shot
    assert version == versions.get(home, 0) and dose > 0 and home in offices
    end, cuts, bins = set(vacancies), versions.copy(), Counter()
    sent, received = Counter(), Counter()
    for name in set(pages) | {str(home)}:
        u = int(name)
        doors, inlets, _ = offices[u]
        tape = bytes.fromhex(pages.get(name, ""))
        cuts[u] = cuts.get(u, 0) + len(tape)
        stock = int(u not in vacancies) + dose * int(u == home)
        last = None
        for op in tape:
            if op < 3:
                assert stock > 1 and (last is None or op == (last + 1) % 3)
                stock -= 1
                last = op
            else:
                assert op < 6 and inlets[op - 3] >= 0
                stock += 1
        assert stock in (0, 1)
        if stock and u in vacancies:
            bins[f"home/{u}"] += 1
            end.remove(u)
        for d, v in enumerate(doors):
            n = tape.count(d)
            if n and v == sink:
                bins[f"exit/{u}/{d}"] += n
            elif n:
                sent[u, v] += n
        for d, v in enumerate(inlets):
            n = tape.count(3 + d)
            if n:
                received[v, u] += n
    assert sent == received and sum(bins.values()) == dose
    return end, cuts, bins
