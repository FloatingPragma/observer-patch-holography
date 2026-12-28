"""Compare ordinary 202 histories with the installed actuator, zero actuator and tripwire."""

import argparse
from contextlib import ExitStack
import gzip
import json
from pathlib import Path
import runpy
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
RECURRENCE = HERE.parents[1] / "recurrence"
LAW = HERE.parents[4]
sys.path.insert(0, str(LAW))
import ports  # noqa: E402
import reference  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement, prepare  # noqa: E402

FLIGHT = runpy.run_path(str(RECURRENCE / "acquire.py"))["run"]
FIELDS = (
    "stock",
    "hand",
    "credit",
    "debit",
    "sent",
    "page",
    "ack",
    "mask",
    "offer",
    "first",
    "direct",
    "tape",
    "known",
    "front",
)


def histories():
    cold = Settlement(prepare(202, 1, seed=1499, stock=1))
    bank = reserve(cold, [0])
    advance_reserved(bank, [0])
    yield "bounded", bank

    held = json.loads(gzip.decompress((RECURRENCE / "held.json.gz").read_bytes()))
    for radius in (12, 13):
        for side in (0, 1):
            used = []

            def capture(opening):
                bank = Settlement(opening)
                used.append(bank)
                return bank

            with patch.dict(FLIGHT.__globals__, {"Settlement": capture}):
                books, _, reports = FLIGHT(radius, side, 1, 0, 0, 1765, held=True)
            archived = held[f"fourth/{side}/0/0"]
            assert books == archived["books"]
            assert reports == archived["clockReports"]["1765"] == [4]
            assert len(used) == 1
            yield f"fourth/{radius}/{side}", used[0]


def summarized(bank):
    return dict(
        fingerprint=bank.fingerprint(),
        paid=int(bank.debit.sum()),
        receipts=int(bank.credit.sum()),
        serializedWords=int(bank.tape.size),
    )


def experiment():
    native_calls, explicit, standard, readers = {}, {}, {}, {}
    weight = np.eye(12)[0]
    for mode in ("installed", "zero", "tripwire"):
        with ExitStack() as edits:
            if mode != "installed":
                for name in ("A", "B"):
                    edits.enter_context(
                        patch.object(ports, name, np.zeros_like(getattr(ports, name)))
                    )
            if mode == "tripwire":
                spy = edits.enter_context(
                    patch.object(
                        ports, "response", side_effect=RuntimeError("tripwire")
                    )
                )
            else:
                spy = edits.enter_context(
                    patch.object(ports, "response", wraps=ports.response)
                )
            data, journals = {}, {}
            for key, bank in histories():
                data[key] = summarized(bank)
                journals[key] = [list(bank.journal(i)) for i in (0, bank.a.bea)]
                if mode == "installed":
                    scalar = reference.run(bank.a)
                    assert set(scalar) == set(FIELDS)
                    for field in FIELDS:
                        assert np.array_equal(getattr(bank, field), scalar[field]), (
                            key,
                            field,
                        )
            native_calls[mode] = spy.call_count
            assert spy.call_count == 0
            if mode == "installed":
                standard, readers = data, journals
            else:
                assert (data, journals) == (standard, readers)
            # Exercise the same attached object explicitly, off the payment path.
            if mode == "tripwire":
                try:
                    ports.response(weight)
                except RuntimeError as error:
                    assert str(error) == "tripwire"
                else:
                    raise AssertionError("unarmed tripwire")
                explicit[mode] = "raised"
            else:
                matrix = ports.response(weight)
                explicit[mode] = float(matrix[7, 1])
                if mode == "zero":
                    assert not matrix.any()
            assert spy.call_count == 1
    assert explicit == {"installed": 1, "zero": 0, "tripwire": "raised"}
    return dict(
        histories=standard,
        nativeCalls=native_calls,
        explicitD0entry71=explicit,
        scalarReplayFields=sorted(FIELDS),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(experiment(), sort_keys=True, indent=2) + "\n"
    target = HERE / "evidence.json"
    if args.record:
        with target.open("x") as stream:
            stream.write(data)
    assert data == target.read_text()
    print(
        "Five native histories match across all three actuators; 14 scalar fields agree."
    )
