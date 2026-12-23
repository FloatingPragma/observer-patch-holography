"""Read the matched native archives at both receivers and test field contrasts."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...unison_loom import balance, law as loom
from .. import law, trial_booking
from ..seal_survey import larger
from .cuts import compare, layout, summarize

L2 = {
    "spindle": "0745a0a245b182b8889b74079e804b87e5c7b9b24874bc92bc81b7540fd8a0f8",
    "loom": "fcac2af2f86a629d8495ba4f62db2bfda4e024adf14857eebe42149a16db73cd",
}
CONFIRM = {
    "spindle": "04671377d4467db7c7407d42b2a79ea11d0897df5390946ca6de599336c9faea",
    "loom": "2bf7903a357834f9476316cd3b7551c7f8b064254932ce73811c6e3f67c4fa32",
}
HANDS = ("spindle", "loom")


def canonical(rows):
    """Include all files and both receipts. Ignore optional host BLAS diagnostics."""
    data = {
        name: {k: row[k] for k in ("files", "receipts")} for name, row in rows.items()
    }
    return sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def archives(root=None, *, confirmation=False):
    if root is None:
        if confirmation:
            raise ValueError("Supply the new level 2 panel")
        roots = {"spindle": law.HERE, "loom": loom.HERE}
        pins = trial_booking.ARCHIVE
    else:
        roots = {h: root / h for h in HANDS}
        pins = CONFIRM if confirmation else L2
    ledgers = {}
    for h in HANDS:
        raw = (roots[h] / "manifest.json").read_bytes()
        ledgers[h] = json.loads(raw)
        digest = sha256(raw).hexdigest() if root is None else canonical(ledgers[h])
        if digest != pins[h]:
            raise ValueError("Wrong manifest")
    if ledgers["spindle"].keys() != ledgers["loom"].keys():
        raise ValueError("Unmatched bookings")
    for key in ledgers["spindle"]:
        pair = []
        for h in HANDS:
            path = roots[h] / "records" / key
            entry = ledgers[h][key]
            files = {
                f: sha256((path / f).read_bytes()).hexdigest()
                for f in trial_booking.FILES
            }
            if files != entry["files"]:
                raise ValueError("Wrong record digest")
            info, tape, signs, receipts = loom.receive(path)
            if receipts != entry["receipts"] or [r["receiver"] for r in receipts] != [
                0,
                len(info["faces"]) - 1,
            ]:
                raise ValueError("Wrong inboxes")
            pair.append((info, tape, signs))
        yield key, pair


def published(root):
    for key in larger.KEYS:
        yield key, [larger.read(root, h, key)[:3] for h in HANDS]


def matched(panel):
    """Require the same active content except for the two columns of signs."""
    for key, ((info, tape, signs), (other, control, marks)) in panel:
        if (
            info != other
            or tape.keys() != control.keys()
            or set(info["final_loads"]) >= {0, 2}
        ):
            raise ValueError("Different ordinary histories or missing consent")
        for field in tape:
            np.testing.assert_array_equal(tape[field], control[field], strict=True)
        np.testing.assert_array_equal(signs != 0, marks != 0)
        yield key, info, tape, signs, marks


def read(panel):
    charts = {}
    rows = {}
    for key, info, tape, signs, _ in matched(panel):
        d, _, _, q, change, _, opening, closing, _, _ = balance.observations(
            info, tape, signs
        )
        n = len(d)
        if n not in charts:
            charts[n] = (d, dict(layout(d)))
        np.testing.assert_array_equal(d, charts[n][0])
        np.testing.assert_array_equal(q[1:], (q + change)[:-1])
        rows[key] = compare(q[1:], closing[:-1], opening[1:], charts[n][1])
    return dict(summary=summarize(rows.values()), bookings=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level2", type=Path)
    parser.add_argument("--level3", type=Path)
    args = parser.parse_args()
    result = {"native": read(archives())}
    if args.level3:
        result["level3"] = read(published(args.level3))
    if args.level2:
        result["level2"] = read(archives(args.level2))
    print(json.dumps(result, indent=2, allow_nan=False))
