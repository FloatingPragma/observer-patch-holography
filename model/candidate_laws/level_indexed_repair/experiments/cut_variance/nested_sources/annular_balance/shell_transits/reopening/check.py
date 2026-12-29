"""Hold the return at 34, give 36 one turn, and resume or retain the deposit."""

from argparse import ArgumentParser
from array import array
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def first_return(state, region, callers):
    hand = state.hand.tolist()
    path = array("i")
    for caller in callers:
        for _ in range(3):
            inlet = int(state.near[caller, hand[caller]])
            hand[caller] = (hand[caller] + 1) % 3
            path.append(caller)
            if inlet not in region:
                continue
            payee = int(state.near[inlet, hand[inlet]])
            assert payee not in region
            if (inlet, payee) == (34, 57):
                return path, caller
            hand[inlet] = (hand[inlet] + 1) % 3
            path.append(inlet)
    raise ValueError("No enrolled 34 to 57 return")


def run(ann):
    reader = run_path(str(HERE.parent / "read.py"))
    cut = ann.parents[1]
    sites, regions = reader["domains"](ann)
    region = regions["inner"]
    gates = sorted({v for h in region for v in sites[h]["near"] if v not in region})
    earlier = reader["load"](ann / "books.json.gz")
    originals = reader["load"](HERE.parent / "books.json.gz")
    law = run_path(str(cut / "acquire.py"))
    rig = run_path(
        str(
            cut.parents[1]
            / "experiments/transverse_survey/reciprocal_beams/boundary_range/six_receivers/acquire_modes.py"
        )
    )
    base = law["Settlement"](
        law["prepare"](202, seed=1502, stock=4, reverse_priority=True)
    ).advance()
    captures = {}
    for mask in (5, 7):
        for donor in (0, 3):
            source = law["settle"](
                base, [donor, *(h for i, h in enumerate((9, 4, 6)) if mask & (1 << i))]
            )
            assert (
                law["paid_words"](base, source)
                == earlier["1502"]["arms"][f"{mask}/{donor}"]
            )
            for order in ("ascending", "descending"):
                callers = gates if order == "ascending" else gates[::-1]
                funds = {g: 3 for g in callers}
                bank = law["reserve"](source, funds)
                law["advance_reserved"](bank, funds, limit=0)
                elig, owner = first_return(bank, region, callers)
                assert owner == (57 if order == "ascending" else 19)
                rig["pay"](bank, elig)
                original = originals[f"1502/{mask}/{donor}"]["records"][
                    f"inner/{order}"
                ]
                prefix = law["paid_words"](source, bank)
                assert all(
                    bytes.fromhex(original[h]).startswith(bytes.fromhex(w))
                    for h, w in prefix.items()
                )
                assert (
                    bank.near[34, bank.hand[34]] == 57
                    and bank.near[36, bank.hand[36]] != 34
                )
                assert bank.stock[34] == 2 and bank.stock[36] == 1
                side34 = int(bank.hand[34])
                assert bank.sent[34, side34] == 641 and bank.mask[34] == 31
                entry = int(bank.credit[57])
                debit57 = 1915 if donor == 0 else 1916
                assert entry == (debit57 if order == "ascending" else 1916)
                assert (
                    list(bank.priority[34]).index(owner)
                    == (int(bank.words(34)[-1]) & 7) - 3
                )
                stage = {}
                for treatment in (
                    "release_then_mark",
                    "mark_then_release",
                    "mark_and_absorb",
                ):
                    child = law["reserve"](bank, {36: 3})
                    law["advance_reserved"](child, {36: 3}, limit=0)
                    events = []

                    def step(who):
                        before = int(child.credit[57])
                        n34 = int(child.credit[34])
                        slot = (
                            int(child.hand[who])
                            if who == 34
                            else list(child.near[who]).index(57)
                        )
                        serial = int(child.sent[who, slot]) + 1
                        rig["pay"](child, array("i", [who] * (1 if who == 34 else 3)))
                        assert (
                            child.credit[57] == before + 1 and child.credit[34] == n34
                        )
                        w = int(child.words(57)[-1])
                        assert (w >> 3) == 31 and int(
                            child.priority[57, (w & 7) - 3]
                        ) == who
                        assert int(child.sent[who, slot]) == serial and (
                            who != 34 or serial == 642
                        )
                        events.append([who, 57, serial, w >> 3, int(child.credit[57])])

                    ops = {
                        "release_then_mark": [34, 36],
                        "mark_then_release": [36, 34],
                        "mark_and_absorb": [36],
                    }[treatment]
                    for who in ops:
                        step(who)
                    assert child.stock[34] == (
                        2 if treatment == "mark_and_absorb" else 1
                    )
                    assert int(child.sent[34, side34]) == (
                        641 if treatment == "mark_and_absorb" else 642
                    )
                    stage[treatment] = dict(
                        eventsAt57=events,
                        paidWords=law["paid_words"](bank, child),
                        credit34=int(child.credit[34]),
                    )
                assert (
                    stage["release_then_mark"]["eventsAt57"][0][:-1]
                    == stage["mark_then_release"]["eventsAt57"][1][:-1]
                )
                assert (
                    stage["release_then_mark"]["eventsAt57"][1][:-1]
                    == stage["mark_then_release"]["eventsAt57"][0][:-1]
                )
                assert (
                    stage["mark_then_release"]["eventsAt57"][0]
                    == stage["mark_and_absorb"]["eventsAt57"][0]
                )
                assert (
                    stage["mark_then_release"]["eventsAt57"][1][-1]
                    == stage["release_then_mark"]["eventsAt57"][0][-1] + 1
                )
                # Validate the enrolled outgoing ticket and its date on the native local prefix.
                clock = int(source.credit[57])
                starts = source.sent[57].tolist()
                matches = []
                for w in bytes.fromhex(prefix["57"]):
                    d = w & 7
                    if d < 3:
                        starts[d] += 1
                        if sites[57]["near"][d] == 34 and starts[d] == 640:
                            assert w >> 3 == 31
                            matches.append(clock)
                    else:
                        clock += 1
                assert matches == [debit57] and clock == entry
                captures[f"{mask}/{donor}/{order}"] = dict(
                    admissionCaller=owner,
                    issue57=debit57,
                    held57=entry,
                    held34=int(bank.credit[34]),
                    observations=stage,
                )
    return captures


if __name__ == "__main__":
    a = ArgumentParser(description=__doc__)
    a.add_argument("--area", type=Path)
    a.add_argument("--record", action="store_true")
    o = a.parse_args()
    if not __debug__:
        a.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(run(ann.resolve()), sort_keys=True, indent=2) + "\n"
    dest = HERE / "records.json"
    if o.record:
        dest.write_text(raw)
    assert dest.read_text() == raw
    print(
        "Verified 24 native hold, marker and release windows against eight original source-survey prefixes."
    )
