"""Run a local two-receipt detector and verify the decision at both ticket ends."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1]
sys.path[:0] = [str(CUT / "shared_echo"), str(CUT)]
from echo import (  # noqa: E402
    NO,
    YES,
    Settlement,
    advance_reserved,
    cleared_source,
    events,
    np,
    prepare,
    reserve,
)
from acquire import paid_words  # noqa: E402


def read_compressed(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire():
    original = read_compressed(CUT / "shared/relay-books.json.gz")["disabled"]
    reference = read_compressed(HERE.parent / "material_probe/paired-1500.json.gz")
    bounds = json.loads((CUT / "shared/readings.json").read_bytes())["202/1500"][
        "location"
    ][8]
    homes = bounds["insideHomes"] + bounds["outsideHomes"]
    setup = prepare(202, seed=1500, stock=4, reverse_priority=True)
    root = Settlement(replace(setup, mask=setup.mask & np.uint8(7))).advance()
    result = {}
    funding = [26] * 11 + [144] * 10
    for setting in sorted(map(int, reference)):
        baseline = {h: original[setting].get(str(h), "") for h in homes}
        clear = cleared_source(root, setting, "disabled", baseline)
        assert int(clear.credit[45]) == 1911
        expected = {
            h: bytes(x & 7 for x in bytes.fromhex(w))
            for h, w in reference[str(setting)]["11+10"].items()
        }
        result[setting] = {}
        for inverted in (False, True):
            bank = reserve(clear, funding)
            advance_reserved(bank, funding, limit=1)
            while bank.credit[45] < 1935:
                assert not bank.settled
                advance_reserved(bank, limit=1)
            before_arming = list(events(bank, clear, 45))
            triggers = [
                e for e in before_arming if e[2] == "receive" and e[1] in (1933, 1935)
            ]
            assert [e[1] for e in triggers] == [1933, 1935]
            answer = all(e[3] == 26 for e in triggers)
            code = YES if answer != inverted else NO
            assert not np.any(bank.mask & (YES | NO))
            bank.mask[45] |= code
            advance_reserved(bank)
            assert bank.settled
            actual = {
                h: bytes(x & 7 for x in bytes.fromhex(w))
                for h, w in paid_words(clear, bank).items()
            }
            assert actual == expected and answer == (setting == 11)
            after_arming = events(bank, clear, 45)[len(before_arming) :]
            sends = [e for e in after_arming if e[2] == "send"]
            assert sends
            contacts = []
            for send in sends:
                peer = send[3]
                assert send[5] & (YES | NO) == code
                (receipt,) = [
                    e
                    for e in events(bank, clear, peer)
                    if e[2] == "receive" and e[4] == send[4]
                ]
                assert receipt[3] == 45 and receipt[5] == send[5]
                contacts.append([send, receipt])
            result[setting]["reversed" if inverted else "direct"] = dict(
                triggers=triggers, answer=answer, contacts=contacts
            )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    result = acquire()
    data = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = HERE / "decisions.json"
    if args.record:
        path.write_text(data)
    else:
        assert path.read_text() == data
    print(
        "Verified both trigger receipts and paid answers on 8 original and 8 reversed-code preparations."
    )
