"""Read the source at the survey catchers, then carry 43's measured answer to them."""

from argparse import ArgumentParser
from array import array
from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
prefix = run_path(str(HERE.parent / "prefixes.py"))
rig = prefix["rig"]


def codebook():
    """Calibrate 43's local input, separately on each registered source arm."""
    cells = json.loads((HERE.parent / "prefixes.json").read_text())
    events = prefix["common"]["events"]()
    table = defaultdict(dict)
    for arm, prior in cells.items():
        for code, group in enumerate(prior["commonClasses"], 1):
            for mask in group:
                marked_root = events[arm][mask][1]
                assert table[arm].setdefault(marked_root, code) == code
    return table


def forward(source, wiring, sites, code, fault=None):
    parent, _, size, inward = wiring
    root = 43
    senders = {parent[h] for h in size}
    outward = [h for h in (root, *reversed(inward)) if h in senders]
    nodes = set(size) | {root}
    power = {h: (17 if h in senders else 7) for h in nodes}
    reserve = {h: n + 2 + 1 for h, n in power.items()}
    bank = rig["radial"]["reserve"](source, reserve)

    def frame(amount, root_count):
        rig["take"](bank, amount, limit=0)
        start = rig["point"](bank)
        for h in outward:
            if h == root:
                turns = root_count
            else:
                incoming = 3 + sites[h]["priority"].index(parent[h])
                turns = sum((int(x) & 7) == incoming for x in bank.words(h)[start[h] :])
            if fault == h:
                turns = 0 if root_count == code else 5
            assert 0 <= turns <= 5
            rig["pay"](bank, array("i", [h]) * (3 * turns))
        return rig["since"](bank, start)

    first = frame(power, code)
    second = frame({h: 2 for h in nodes}, 5 - code)
    final = rig["point"](bank)
    rig["take"](bank, {h: 1 for h in nodes}, limit=0)
    for h in nodes:
        assert bank.funding_log[h, int(final[h])][-1] == 1
    # This check concerns quantities governing mechanical transfers. Reports
    # can still carry different local ordering and earlier clock memories.
    mechanics = tuple(
        getattr(bank, key).copy()
        for key in ("stock", "hand", "sent", "credit", "debit")
    )
    return [first, second], mechanics, bank


def slots(tapes):
    return {h: bytes(x & 7 for x in bytes.fromhex(words)) for h, words in tapes.items()}


def sample():
    table = codebook()
    survey = run_path(str(HERE.parent / "boundary_survey" / "acquire.py"))
    original = json.loads(
        gzip.decompress(
            (HERE.parent / "boundary_survey" / "books.json.gz").read_bytes()
        )
    )
    region = next(c[2][8][0] for c in rig["cases"]() if c[0].startswith("1500/"))
    clips = {}
    replayed = {}
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))
    for arm, mask, bank, opened, report, gates, wiring, sites in prefix[
        "prepared_frames"
    ]():
        key = f"{arm}/{mask}"
        local = (bytes.fromhex(report["words"]["43"]), tuple(report["receiverCredits"]))
        code = table[arm][local]
        for h in gates:
            assert h not in (0, bank.a.bea)
            before = int(opened[h])
            after = int(bank.credit[h] + bank.debit[h])
            # Both reported endpoints are locally framed. At the first, the
            # three-unit science mark precedes the report power at this version.
            wave_power = 3 * (rig["SEAL"] * wiring[2][h] + rig["TOTAL"])
            record, ledger = prefix["local_prefix"](bank, h, before)
            assert ledger[-1][0] == before and ledger[-1][1][-2:] == (3, wave_power)
            early = (record, (*ledger[:-1], (before, ledger[-1][1][:-1])))
            final = prefix["local_prefix"](bank, h, after)
            # Every control admits the same next framing mark after this final
            # prefix, without advancing the credit. Its amount carries no code.
            for stage, reading in (("early", early), ("framed", final)):
                groups[arm][str(h)][stage].setdefault(reading, []).append(mask)
        modes = {}
        answers = []
        for mode, n, fault in (
            ("source", code, None),
            ("constant", 1, None),
            ("missing62", code, 62),
        ):
            if mode == "missing62" and mask != 0:
                continue
            frames, mechanics, receiver_bank = forward(bank, wiring, sites, n, fault)
            if not answers:
                answers = mechanics
            else:
                assert all(
                    np.array_equal(x, y)
                    for x, y in zip(answers, mechanics, strict=True)
                )
            # A separate first-exit experiment sees the same doors as on
            # the corresponding unmessaged bank. Compare each station's own
            # sequence of issue/receipt slots and its local credit increment.
            size = 3 * survey["DOSE"]
            beam = rig["radial"]["reserve"](receiver_bank, {91: size})
            mark = rig["point"](beam)
            rig["take"](beam, {91: size}, limit=0)
            survey["move"](beam, {91: size}, ring=region)
            aperture = rig["since"](beam, mark)
            expected = original[f"1500/{mask}/{arm}"]["calls"]["91/open"][0]
            assert slots(aperture) == slots(expected)
            if mode == "source":
                replayed[key] = aperture
            else:
                assert aperture == replayed[key]
            modes[mode] = frames
        clips[key] = modes
    classes = {
        arm: {
            h: {stage: list(g.values()) for stage, g in stages.items()}
            for h, stages in homes.items()
        }
        for arm, homes in groups.items()
    }
    return {"localClasses": classes, "messages": clips, "aperture91": replayed}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = json.dumps(sample(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(result, mtime=0))
    assert gzip.decompress(file.read_bytes()) == result
    print(
        "Verified 32 source runs, 64 funded transmissions and two missing-branch controls."
    )
