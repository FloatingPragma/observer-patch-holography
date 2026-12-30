"""Perturb only by ordinary purchases, after settlement of the weighed q97 opening."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source_race.py"))


def exposure(bank, purchase, reverse):
    changed, prior, funding = S["spend"](bank, purchase, reverse)
    assert changed.settled and funding == {str(u): n for u, n in purchase.items()}
    row = dict(purchase=prior)
    for count, label in ((1, "single"), (2, "double")):
        end, row[label], grants = S["spend"](changed, {27: count}, reverse)
        assert end.settled and grants == {"27": count}
    return row


def survey():
    original = json.loads(gzip.decompress((S["OLD"] / "books.json.gz").read_bytes()))
    data = {}
    for bank, reverse in S["openings"]():
        observed = {str(u): int(bank.words(u)[-1]) for u in range(bank.a.sink)
                    if bank.a.active[u] and bank.credit[u]+bank.debit[u]}
        assert data.setdefault("last", observed) == observed
        panel = {}
        for u in sorted(set(observed) - set(original["source"])):
            panel[u] = exposure(bank, {int(u): 1}, reverse)
        assert len(panel) == 146
        assert data.setdefault("panel", panel) == panel
    homes = set(observed)
    homes.update(k for row in panel.values() for word in row.values() for k in word)
    data["chart"] = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()]
                     for u in homes}
    data["sink"] = bank.a.sink
    return data


def main(record):
    data = survey()
    path = HERE / "ordinary_source.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
