"""Native six-station source gate and funded two-symbol encoder of the impulse meter."""

from base64 import b64decode, b64encode
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
from dataclasses import replace
import sys
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from engine import Settlement, totals  # noqa: E402
from opening import prepare, _check_contacts  # noqa: E402

HOMES = {4: [0, 7, 513, 1025, 2, 4], 202: [0, 5, 3, 7, 12, 14]}
SOURCE_GRANTS = 13669


def apparatus(level):
    a = prepare(level, stock=1)
    ids = HOMES[level]
    inside = np.isin(np.arange(a.sink + 1), ids)
    assert a.bea == ids[1] and a.active[inside].all() and not a.mask[inside].any()
    a.near[inside[:, None] != inside[a.near]] = a.sink
    a.priority = np.sort(a.near, axis=1)
    a.priority[a.priority == a.sink] = -1
    _check_contacts(a.near, a.active, a.sink)
    a.hand[ids] = 0
    return a


def grant(a, hand, donor, actions):
    """One ordinary positive grant. Follow the unique excess to clearance."""
    actions.extend([-donor - 1, 1])
    home = donor
    while home != a.sink:
        actions.append(home)
        port = hand[home]
        hand[home] = (port + 1) % 3
        home = int(a.near[home, port])


def cycle(a, hand, donor):
    initial = hand.copy()
    actions = []
    grants = 0
    while True:
        grant(a, hand, donor, actions)
        grants += 1
        if initial == hand:
            return actions, grants
        assert grants <= 3**6


def capture(level, codes, commission):
    a = apparatus(level)
    ada, bea, _, _, pilot, _ = ids = HOMES[level]
    hand = dict.fromkeys(ids, 0)
    actions = []
    for _ in range(SOURCE_GRANTS):
        grant(a, hand, pilot, actions)
    sender_script, sender_cost = cycle(a, hand, ada)
    pilot_script, pilot_cost = cycle(a, hand, pilot)
    symbols = [
        sender_script + pilot_script + pilot_script,
        pilot_script + sender_script + pilot_script,
    ]
    raw = b"".join(w.to_bytes(3, "big", signed=True) for w in codes)
    bits = [0, 1, *np.unpackbits(np.frombuffer(raw, dtype=np.uint8)).tolist()]
    for bit in bits:
        actions.extend(symbols[bit])
    grants = np.zeros_like(a.stock)
    grants[pilot] = SOURCE_GRANTS + 2 * len(bits) * pilot_cost
    grants[ada] = len(bits) * sender_cost
    stock, expected_hand, sent = totals(replace(a, stock=a.stock + grants))
    credit = np.zeros_like(a.stock, dtype=np.int64)
    np.add.at(credit, a.near.ravel(), sent.ravel())
    credit[a.sink] = 0
    witness = SimpleNamespace(
        actions=actions,
        grants=grants,
        stock=stock,
        hand=expected_hand,
        sent=sent,
        credit=credit,
        debit=sent.sum(axis=1),
    )
    bank = Settlement.after_device(a, witness).advance()
    assert bank.settled and not (bank.tape >> 3).any()
    views = {}
    for name, home in (("Ada", ada), ("Bea", bea)):
        reference = commission[name]
        gate, width = reference["gateEnd"], reference["frameEntries"]
        tape = bank.tape[bank.start[home] : bank.start[home + 1]]
        earlier = zlib.decompress(b64decode(reference["compactBook"]))
        prefix = gate + 2 * width
        assert tape[:prefix].tobytes() == earlier[:prefix]
        assert len(tape) == gate + width * len(bits)
        clock = np.cumsum(tape >= 3)
        door = (
            int(np.flatnonzero(a.near[ada] == bea).item())
            if name == "Ada"
            else 3 + int(np.flatnonzero(a.priority[bea] == ada).item())
        )
        samples = np.flatnonzero(tape[:gate] == door)[: len(codes)]
        assert len(samples) == len(codes)
        views[name] = dict(
            home=home,
            gateEnd=gate,
            frameEntries=width,
            compactBook=b64encode(zlib.compress(tape.tobytes(), 9)).decode("ascii"),
            sampleEntries=(samples + 1).tolist(),
            sampleCredits=clock[samples].tolist(),
            wordCompleteCredits=clock[
                prefix - 1 + 24 * width * np.arange(1, len(codes) + 1)
            ].tolist(),
            wordCompleteEntries=(
                prefix + 24 * width * np.arange(1, len(codes) + 1)
            ).tolist(),
            initialTrainingPrefixSHA256=sha256(tape[:prefix]).hexdigest(),
        )
    return dict(
        level=level,
        paid=int(sent.sum()),
        funding={str(ada): int(grants[ada]), str(pilot): int(grants[pilot])},
        nativeJournalSHA256=sha256(bank.tape).hexdigest(),
        books=views,
    )
