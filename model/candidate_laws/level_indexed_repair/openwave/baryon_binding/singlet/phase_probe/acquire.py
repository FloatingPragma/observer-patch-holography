"""Mount a distinct return and reference lead on the existing signed-target pickup."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3] / "experiments/particle_identification"
OLD = PI / "joint/target_sign/transport/interference"
PRIOR = runpy.run_path(str(OLD / "acquire.py"))
BASE = PRIOR["base"]
LAB = PRIOR["lab"]
U, P, N, R, D, W, M, Z = (PRIOR[k] for k in ("U", "P", "N", "R", "D", "W", "M", "Z"))
PROGRAMS = {
    "one8": (8,),
    "one11": (11,),
    "plus": (14, 21, 22, 28, 32, 33),
    "minus": (11, 14, 19, 23, 27, 29),
    "smallPlus": (11, 12, 17, 22, 30, 32),
    "smallMinus": (11, 13, 20, 27, 29, 33),
}
CLOSE = 34


def reports(bank, ids, power, dark):
    # A sequence of paid threshold decisions gives a fixed resolution.
    low, high = 0, 5000
    words = []
    while low < high:
        middle = (low + high) // 2
        above = power > (middle + 0.5) / 100
        words.append(PRIOR["report"](bank, ids, above))
        if above:
            low = middle + 1
        else:
            high = middle
    assert abs(power - low / 100) <= 0.0050001
    if dark:
        words.append(PRIOR["report"](bank, ids, power > 1e-8))
    return words


def arms(bank, ids, roster, phase, program, slot, signal, reference, blocked):
    funding = [D] * (3 * CLOSE + 1) + [P] * 2 + [W]
    cp = PRIOR["post"](bank, ids, funding)
    before = LAB["counts"](cp)
    assert LAB["mounted"](cp, [ids[P]] * 2) == 0
    prime = LAB["delta"](cp, before)
    wave, arms = {P: 0j, W: 0j}, []
    for credit in range(1, CLOSE + 1):
        before = LAB["counts"](cp)
        if credit in (1, 4, 7) and not blocked:
            status = LAB["mounted"](cp, [ids[U]])
            assert status in (0, 8)
        paid = False
        if credit == slot and signal:
            status = LAB["mounted"](cp, [ids[P]])
            assert status in (0, 8)
            paid = status == 0
        if credit in PROGRAMS[program]:
            cp = PRIOR["post"](cp, ids, [W if reference else Z] * 3)
            if reference:
                assert LAB["mounted"](cp, [ids[W]] * 3) == 0
                paid = True
        if not paid:
            assert LAB["mounted"](cp, [ids[D]] * 3) == 0
        words = LAB["delta"](cp, before)
        arms.append(words)
        (receipt,) = bytes.fromhex(words[str(R)])
        peer = roster[str(R)][1][receipt % 8 - 3]
        for payer in wave:
            wave[payer] = phase * wave[payer] + (peer == payer)
    powers = (abs(sum(wave.values())) ** 2, sum(abs(v) ** 2 for v in wave.values()))
    return {
        "prime": prime,
        "slots": arms,
        "reports": [
            reports(cp, ids, power, not signal and not reference) for power in powers
        ],
    }


def acquire(width, phase, programs):
    prefix = BASE["read"](OLD.parent / "books.json.gz")
    previous = BASE["read"](PI / "joint/recurring_charge/books.json.gz")
    all_cases = {}
    for pr in (0, 1):
        blank, ids, roster = LAB["apparatus"](width, pr, False, previous["reporters"])
        reverse = {v: u for u, v in ids.items()}
        touched = {U, P, N, R, D, W, M}
        for u in touched | {v for u in touched for v in PRIOR["sphere"].chart(u)}:
            sides = list(PRIOR["sphere"].chart(u))
            priorities = [reverse[int(i)] for i in blank.priority[ids[u]] if i >= 0]
            assert roster.setdefault(str(u), [sides, priorities]) == [sides, priorities]
        cases = {}
        for x in (-1, 0, 1):
            old = prefix[f"{pr}/live/{x}"]
            bank = PRIOR["relay"](blank, ids, previous["reporters"], old, "live", x)
            for program in programs:
                settings = PROGRAMS[program]
                if len(settings) == 1 and x != 0:
                    continue
                arrivals = (7,) if len(settings) == 1 else (7, 9, 10)
                for slot in arrivals:
                    for blocked in (
                        (False, True)
                        if x == 0 and slot == 7 and len(settings) > 1
                        else (False,)
                    ):
                        for sig, ref in (
                            (False, False),
                            (False, True),
                            (True, False),
                            (True, True),
                        ):
                            key = f"{x}/{program}/{slot}/{int(blocked)}/{int(sig)}{int(ref)}"
                            cases[key] = arms(
                                bank,
                                ids,
                                roster,
                                phase,
                                program,
                                slot,
                                sig,
                                ref,
                                blocked,
                            )
        all_cases[str(pr)] = {"cases": cases, "roster": roster}
    return all_cases


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    phase = runpy.run_path(str(PI / "photon/resonance/acquire.py"))["radial_step"]()[4]
    for filename, programs in (
        ("books.json.gz", ("one8", "one11", "plus", "minus")),
        ("conjugate-books.json.gz", ("smallPlus", "smallMinus")),
    ):
        data = acquire(5, phase, programs)
        assert data == acquire(9, phase, programs)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / filename
        if args.record and not path.exists():
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(
            f"{filename}: {sum(len(p['cases']) for p in data.values())} exposures reproduced on collars 5 and 9."
        )
