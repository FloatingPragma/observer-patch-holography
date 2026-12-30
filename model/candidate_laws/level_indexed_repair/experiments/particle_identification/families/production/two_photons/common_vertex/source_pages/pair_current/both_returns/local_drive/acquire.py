"""Compare a paid drive beside each occupied catcher to same-inlet and fresh controls."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import argparse
import gzip
import json
from runpy import run_path

import numpy as np


def acquire(candidate, width):
    experiment = (
        candidate
        / "experiments/particle_identification/families/production/two_photons/common_vertex/source_pages/pair_current/both_returns"
    )
    prior = run_path(str(experiment / "acquire.py"))
    guide, law = prior["G"], prior["S"]
    archive = guide["load"](experiment / "held.json.gz")
    mesh, ids, _ = guide["LAB"]["LAB"]["apparatus"](width)
    names = {index: home for home, index in ids.items()}
    ring, rim = prior["SITES"][:6], prior["SITES"][6:12]
    paths = prior["PATHS"]
    opening_doors = list(product(range(3), repeat=6))
    rows = {}
    source_kinds = (
        "joint",
        "successive L first",
        "successive R first",
        "fresh",
        "empty",
    )

    def direction_books(bank, prefix=None):
        prefix = np.zeros_like(bank.debit) if prefix is None else prefix
        counts = bank.debit + bank.credit
        words = {}
        for i in np.flatnonzero(counts > prefix):
            data = bank.words(i)[prefix[i] :]
            assert all(x < 6 for x in data)
            words[names[i]] = tuple(
                names[bank.near[i, word]]
                if word < 3
                else -names[bank.priority[i, word - 3]]
                for word in data
            )
        return words

    def pay(bank, homes):
        stations = [ids[home] for home in homes]
        child = law.reserve(bank, stations)
        law.advance_reserved(child, stations)
        assert child.settled and child.stock[mesh.sink] == 0
        return child

    for arm in (2, 3):
        catcher, relay, neighbour = paths[arm][:3]
        # Reversible paid contact at the first relay. Both endpoints initially
        # have zero stock so the three drive preparations leave one at each.
        stock0 = np.zeros_like(mesh.stock)
        hand0 = np.zeros_like(mesh.hand)
        empty_mask = np.zeros_like(mesh.mask)
        stock0[[ids[h] for h in ring]] = 1
        for j, h in enumerate(rim):
            for v in prior["SITES"][12 + 2 * j : 14 + 2 * j]:
                hand0[ids[v]] = law.chart(v).index(h)
        for path in paths:
            for u, v in zip(path, path[1:]):
                hand0[ids[u]] = law.chart(u).index(v)
                if u not in rim:
                    stock0[ids[u]] = 1
        a, b = prior["A"], prior["B"]
        hand0[ids[a]] = law.chart(a).index(b)
        hand0[ids[b]] = law.chart(b).index(a)
        hand0[ids[relay]] = law.chart(relay).index(neighbour)
        hand0[ids[neighbour]] = law.chart(neighbour).index(relay)
        stock0[[ids[relay], ids[neighbour]]] = 0

        for key, priorities in archive.items():
            opening, axis = map(int, key.split("/"))
            print(f"width {width}, catcher {arm}, opening {key}", flush=True)
            hand = hand0.copy()
            hand[[ids[h] for h in ring]] = opening_doors[opening]
            source_pair = (ring[axis], ring[axis + 3])
            for priority in (0, 1):
                order = mesh.priority.copy()
                if priority:
                    take = [ids[h] for h in ring]
                    order[take] = order[take, ::-1]
                attempts = {}
                genuine_drives = {}
                expected = priorities[str(priority)]["cases"]["recorded/together"][
                    "source"
                ]["words"]
                for kind in source_kinds:
                    stock = stock0.copy()
                    if kind == "joint":
                        stock[[ids[h] for h in source_pair]] += 1
                    if kind == "fresh":
                        stock[[ids[rim[2]], ids[rim[3]]]] += 1
                    bank = law.Settlement(
                        replace(
                            mesh,
                            stock=stock,
                            hand=hand.copy(),
                            priority=order,
                            mask=empty_mask,
                        )
                    ).advance()
                    if kind.startswith("successive"):
                        grants = (
                            source_pair
                            if kind == source_kinds[1]
                            else source_pair[::-1]
                        )
                        for home in grants:
                            bank = pay(bank, [home])
                    assert bank.settled
                    counts = bank.credit + bank.debit
                    if kind == "joint":
                        expected_words = {
                            int(h): tuple(x % 8 for x in bytes.fromhex(words))
                            for h, words in expected.items()
                        }
                        assert expected_words == {
                            names[i]: tuple(bank.words(i))
                            for i in np.flatnonzero(counts)
                        }
                    assert not counts[ids[relay]] and not counts[ids[neighbour]]
                    for h in rim[2:4]:
                        assert not bank.debit[ids[h]]
                        assert bank.stock[ids[h]] == int(kind != "empty")
                    pair_intakes = [direction_books(bank).get(h, ()) for h in rim[2:4]]
                    attempts[kind] = dict(
                        intakes=pair_intakes,
                        source=direction_books(bank),
                        next_lane=int(bank.progress[0] % 2),
                        drives={},
                    )
                    if kind == "joint":
                        genuine_cut = bank
                    if kind.startswith("successive"):
                        # This is a diagnostic used for the conditional continuation proof.
                        for field in ("stock", "hand", "sent", "credit", "debit"):
                            assert np.array_equal(
                                getattr(genuine_cut, field), getattr(bank, field)
                            )
                        assert pair_intakes == attempts["joint"]["intakes"]
                    for drive, deposits in (
                        ("out", [relay, relay]),
                        ("in", [neighbour, neighbour]),
                        ("quiet", [relay, neighbour]),
                    ):
                        field = pay(bank, deposits)
                        drive_readings = direction_books(field, counts)
                        expected_drive = {
                            "out": {relay: (neighbour,), neighbour: (-relay,)},
                            "in": {neighbour: (relay,), relay: (-neighbour,)},
                            "quiet": {},
                        }[drive]
                        assert drive_readings == expected_drive
                        assert (
                            field.stock[ids[relay]] == field.stock[ids[neighbour]] == 1
                        )
                        assert not field.debit[ids[catcher]]
                        if kind == "joint":
                            genuine_drives[drive] = field
                        if kind.startswith("successive") and drive != "quiet":
                            reference = genuine_drives[drive]
                            assert reference.progress[0] % 2 == field.progress[0] % 2
                            assert reference.progress[1] == field.progress[1] == 2
                            for attr in ("stock", "hand", "sent", "credit", "debit"):
                                assert np.array_equal(
                                    getattr(reference, attr), getattr(field, attr)
                                )
                        # Independent stress on a copy after the drive. Both original
                        # source grants arrive together. More than one payer is eligible.
                        if kind in source_kinds[:3]:
                            challenged = pay(field, list(source_pair))
                            double_release = direction_books(
                                challenged, field.credit + field.debit
                            )
                            both_relays = pay(field, [relay, neighbour])
                            local_race = direction_books(
                                both_relays, field.credit + field.debit
                            )
                        else:
                            double_release = None
                            local_race = None
                        release = pay(field, [catcher])
                        records = direction_books(release, field.credit + field.debit)
                        intake = records.get(relay, ())[:2]
                        if kind == "empty":
                            assert not records
                        else:
                            assert intake[0] == -catcher and intake[1] > 0
                        attempts[kind]["drives"][drive] = dict(
                            drive=drive_readings,
                            relay=records.get(relay, ()),
                            release=records,
                            next_lane=int(field.progress[0] % 2),
                            double_release=double_release,
                            local_race=local_race,
                        )
                rows[f"{arm}/{key}/{priority}"] = attempts
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "candidate",
        type=Path,
        nargs="?",
        default=next(
            p
            for p in Path(__file__).resolve().parents
            if (p / "experiments/particle_identification").is_dir()
        ),
    )
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--width", type=int, choices=(8, 10), required=True)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions.")
    data = acquire(args.candidate.resolve(), args.width)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    receipt = Path(__file__).with_name("tickets.json.gz")
    if args.write:
        with receipt.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(receipt.read_bytes())
    print(len(data), "catcher, source and priority settings")
