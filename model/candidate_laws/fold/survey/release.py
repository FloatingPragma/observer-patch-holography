"""Settle many independent sign questions together and redact their addresses."""

from hashlib import sha256
import json
from pathlib import Path
from functools import lru_cache

from .. import architecture, instrument, law

HERE = Path(__file__).parent


def reference(n):
    return json.loads((HERE / "calibration.json").read_text())[str(n)]


def issue(g, seed, reverse, active=None):
    commands = {}
    offers = {}
    for key in sorted(g.desk if active is None else active, reverse=reverse):
        sign, _ = law.compete((seed, key, 0), law.X, law.Z, reverse)
        word = law.scale(sign, (1,) + (0,) * 11)
        commands[key] = (word, word)
        offers[key] = sign
    signals, logs = law.publish(g.mesh, commands, instrument.P, reverse)
    assert signals.keys() == commands.keys()
    book = instrument.calibration()
    delivery = {}
    raw = sha256()
    for home in sorted(logs):
        record = logs[home]
        assert law.read(record).keys() == commands.keys()
        pages = []
        for wave, page in record:
            raw.update(repr((home, wave, tuple(sorted(page.items())))).encode())
            values = {}
            for key, (a, b) in page.items():
                slot, sign = book[a]
                assert slot == 0 and sign == offers[key] and a == b
                values[key] = sign
            pages.append(values)
        delivery[home] = pages
    return delivery, raw.digest()


def names(histories):
    labels = {}
    for history in histories:
        for page in history:
            for handle, sign in page.items():
                labels[handle] = 2 * labels.get(handle, 0) + int(sign > 0)
    if len(set(labels.values())) != len(labels):
        raise ValueError("Indistinguishable streams")
    return labels


def identify(local):
    # Handles may be reused at the same home but never compared between homes.
    labels = names(local[:-1])
    return [sorted((labels[name], s) for name, s in row.items()) for row in local[-1]]


@lru_cache(maxsize=2)
def all_records(n):
    g = architecture.bind()[n]
    seed = 550000000 if n == 20 else 560000000
    grouped = {h: [] for h in g.mesh[3]}
    digest = sha256()
    for t in range(seed, seed + 49):
        report, raw = issue(g, t, False)
        assert issue(g, t, True) == (report, raw)
        digest.update(raw)
        for h, entry in report.items():
            grouped[h].append(entry)
    assert digest.hexdigest() == reference(n)["archive"]
    labels = names(grouped[0][:-1])
    # Only the release controller may use this inverse.
    return {v: k for k, v in labels.items()}, [
        identify(grouped[h]) for h in sorted(grouped)
    ]
