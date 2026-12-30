"""Keep a measured vacancy through individual native flights and reopen it afterward."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
N, LAB = A["N"], A["LAB"]


def transfer_to_escrow(bank, q, amount):
    bank.stock[q] -= amount
    bank.stock[bank.a.sink] += amount
    assert bank.stock[q] >= 0 and bank.stock[bank.a.sink] >= 0


def run(level, dose):
    row, chart, sites = LAB["panel"](level)
    a, b, d, near = sites[:4]
    base = N["Settlement"](N["prepare"](level)).advance()
    assert all(
        row["opening"][str(h)] == [int(base.debit[h]), int(base.credit[h])]
        for h in chart
    )
    result = {}

    def take(old, bank):
        return {
            str(h): bank.words(h)[start:].tobytes().hex() for h, start in old.items()
        }

    def cut(bank):
        return {h: int(bank.credit[h] + bank.debit[h]) for h in sites}

    for p in (a, b):
        ordinary = N["reserve"](base, {p: dose + 1})
        for _ in range(dose):
            N["advance_reserved"](ordinary, {p: 1})
        full = take(cut(base), ordinary)
        full_survey = A["directions"](ordinary, chart)
        for q in (d, near):
            bank = N["reserve"](base, {p: dose + 1})
            transfer_to_escrow(bank, q, 1)
            triggers = []
            for i in range(dose):
                start = int(bank.credit[q] + bank.debit[q])
                N["advance_reserved"](bank, {p: 1})
                tape = bank.words(q)[start:].tobytes()
                if tape:
                    assert len(tape) == 1 and 3 <= tape[0] % 8 < 6
                    triggers.append([i + 1, int(bank.credit[q]), tape[0]])
                    transfer_to_escrow(bank, q, 1)
                assert bank.stock[q] == 0 and bank.settled
            watch = cut(bank)
            held = take(cut(base), bank)
            held_survey = A["directions"](bank, chart)
            # Reopen the existing local account. The laboratory returns exactly
            # the cash it removed, with no new native ticket ascribed to it.
            transfer_to_escrow(bank, q, -(1 + len(triggers)))
            bank.progress[1] = 0
            N["advance_reserved"](bank, {})
            assert (
                bank.settled
                and (bank.sent == ordinary.sent).all()
                and (bank.stock == ordinary.stock).all()
            )
            result[f"{p}/{q}"] = dict(
                full=full,
                held=held,
                triggers=triggers,
                refund=take(watch, bank),
                surveys=[full_survey, held_survey],
            )
    return result


if __name__ == "__main__":
    flags = set(sys.argv[1:])
    if not __debug__ or flags - {"--held", "--record"}:
        raise SystemExit("Enable assertions.")
    held = "--held" in flags
    LAB["archive"](
        HERE / ("held.json.gz" if held else "books.json.gz"),
        {level: run(level, 384 if held else 24) for level in (1, 2)},
        "--record" in flags,
    )
