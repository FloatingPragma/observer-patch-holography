"""Predict free admissions from the last issued words, before consulting the new books."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
CUT = next(p for p in HERE.parents if p.name == "cut_variance")
FRESH = HERE.parents[3] / "parity/fresh"
R = run_path(str(HERE.parent / "read.py"))
load = R["load"]
SEEDS = (1520, 1522, 1524, 1525)
MARKERS = ((19, 25, 29), (6, 42, 48), (1, 65, 73))


def ledger(bank):
    tail = {}
    for h in bank.a.active.nonzero()[0]:
        w = int(bank.words(int(h))[-1])
        assert (w & 7) < 3
        tail[str(int(h))] = f"{w:02x}"
    return tail


def predict(seed, folder=HERE):
    geo = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    sink = geo["sink"]
    prefix = load(folder / f"prior-{seed}.json.gz")
    arms = load(FRESH / "books.json.gz")[str(seed)]["arms"]
    assert set(map(int, prefix)) == set(sites)
    earlier = load(HERE.parent / "books.json.gz")
    sources = {}
    for key, row in arms.items():
        words = row["source"]
        last = {int(h): int(w, 16) for h, w in prefix.items()}
        assert all((w & 7) < 3 for w in last.values())
        for h, s in words.items():
            u = int(h)
            for b in bytes.fromhex(s):
                if b & 7 < 3:
                    assert (b & 7) == ((last[u] & 7) + 1) % 3
                    last[u] = b
                else:
                    last[u] |= b & 248
        trains = {}
        for caller in earlier["markers"]:
            paid = last.copy()
            steps = []
            for _ in range(24):
                events = defaultdict(bytearray)
                u = caller
                while True:
                    door = ((paid[u] & 7) + 1) % 3
                    high = paid[u] & 248
                    paid[u] = high + door
                    events[u].append(paid[u])
                    v = sites[u]["near"][door]
                    if v == sink:
                        break
                    events[v].append(high + 3 + sites[v]["priority"].index(u))
                    paid[v] |= high
                    u = v
                steps.append({str(h): s.hex() for h, s in events.items()})
            trains[str(caller)] = steps
        if seed == 1525 and key in ("1/3", "2/3", "4/3"):
            known = earlier["sources"][{"1/3": "9", "2/3": "4", "4/3": "6"}[key]]
            assert known["words"] == words and known["trials"] == trains
        sources[key] = trains
    return sources


def encode(sources):
    unique = {}
    panels = {}
    for key in sorted(sources):
        roster = {}
        for caller in sorted(sources[key], key=int):
            roster[caller] = [
                unique.setdefault(tuple(sorted(word.items())), len(unique))
                for word in sources[key][caller]
            ]
        panels[key] = roster
    return dict(panels=panels, books=list(map(dict, unique)))


def raw(book):
    return json.dumps(book, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for seed in SEEDS:
        digest = sha256(raw(encode(predict(seed)))).hexdigest()
        print(seed, digest, flush=True)
        assert (
            digest
            == {
                1520: "97ba5e5e8f0fbf1ad3c95b01078f004f0c9a84821dd582329d9cfc4e4309549f",
                1522: "6cc40d74353eb414964738a7bf18d507359812ac939edd15a3b4866c42f994c6",
                1524: "5e1aa6387051a51d357a5d298e826e796958147c9956ab9075b85112c3ab131a",
                1525: "8477a2963cd2adff0f03049ae34ec2ffdce63cc11d978de5a1b04215a8ddfdaf",
            }[seed]
        )
