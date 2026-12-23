"""Score next transfers using delivered packets. No access to seeds or field arrays."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from scipy.special import log_ndtr

from ...chime import sphere
from ...unison_loom import balance, law as loom
from .. import law, trial_booking
from .run import ARMS, BOOKINGS, HANDS
from .returns import tracks, summarise


def count(info):
    """Contact-level changes using both readings of each conserved pair."""
    words = sphere._codes(info)
    old = words // 27
    new = words // 3 % 3
    table = np.bincount((3 * old + new).ravel(), minlength=9).reshape(3, 3)
    strict = int(np.sum((old == 0) & (words // 9 % 3 == 2)))
    start = np.bincount(info["initial_loads"], minlength=3)
    end = np.bincount(info["final_loads"], minlength=3)
    diff = end - start
    if not (
        np.array_equal(table.sum(axis=0) - table.sum(axis=1), diff)
        and np.array_equal(diff, [-strict, 2 * strict, -strict])
        and strict == min(start[0], start[2])
        and end[0] * end[2] == 0
    ):
        raise ValueError("Broken transfer or unresolved extreme loads")
    return dict(contacts=words.size // 2, strict=strict, table=table.tolist())


def predictors(opening, closing, flow, z, B):
    """Predict next comparisons from earlier packets only."""
    x = opening + flow - z @ B.T
    v = 3 * (1 + (13 / 25) * (B * B).sum(axis=1))
    score = closing / 3 + x / v
    return dict(
        native=np.zeros_like(score),
        sign=np.sign(closing),
        single=np.tanh(closing / 3),
        pair=np.tanh(score),
    )


def scores(info, tape, signs):
    _, _, flow, _, _, _, opening, closing, z, B = balance.observations(
        info, tape, signs
    )
    shifts = predictors(opening[:-1], closing[:-1], flow[:-1], z[:-1], B)
    # Reveal the next before-pair, followed by its after-pair. No current
    # analogue packet or next hand sign enters a forecast.
    words = sphere._codes(info).reshape(len(info["partners"]), len(flow), 3)
    slots, side = balance.endpoints(info)
    i, k = np.where(side == 1)
    event = words[i, 1:, k].T.astype(int)
    edge = slots[i, k]
    a, b, u, v = (event // q % 3 for q in (27, 9, 3, 1))
    result = {}
    for tag, target in (("vacancy", 1), ("double", 3)):
        mask = a + b == target
        winner = (u - v)[mask]
        if np.any(abs(winner) != 1):
            raise ValueError("Missing odd winner")
        logs = {}
        for name, shift in shifts.items():
            logs[name] = float(
                log_ndtr(-winner * shift[:, edge][mask] / np.sqrt(3)).sum()
            )
        result[tag] = dict(
            n=int(mask.sum()), moves=int(((a != u) & mask).sum()), **logs
        )
    return result


def controls():
    answer = {}
    for hand, registered in (("spindle", law), ("loom", loom)):
        manifest = registered.HERE / "manifest.json"
        if sha256(manifest.read_bytes()).hexdigest() != trial_booking.ARCHIVE[hand]:
            raise ValueError("Native archive changed")
        ledger = loom.verify(registered.HERE / "records")
        if ledger != json.loads(manifest.read_bytes()):
            raise ValueError("Native replay failed")
        batch = {}
        for key, row in ledger.items():
            info, _, _, receipts = loom.receive(registered.HERE / "records" / key)
            if receipts != row["receipts"]:
                raise ValueError("Native witnesses changed")
            batch[key] = count(info)
        answer[hand] = batch
    return answer


def delivery(folder, row, level, seed, *, receive=loom.receive):
    sizes = {
        f: sha256((folder / f).read_bytes()).hexdigest() for f in trial_booking.FILES
    }
    if sizes != row["files"]:
        raise ValueError("Record hash mismatch")
    info, tape, signs, receipts = receive(folder)
    if (
        receipts != row["receipts"]
        or info["level"] != level
        or [r["receiver"] for r in receipts] != [0, len(info["faces"]) - 1]
    ):
        raise ValueError("Wrong receipts")
    if json.loads((folder / "home.json").read_bytes())["seed"] != seed:
        raise ValueError("Wrong booking")
    return info, tape, signs


def read(root):
    ledger = json.loads((root / "manifest.json").read_bytes())
    totals = {(arm, tag): Counter() for arm in ARMS for tag in ("vacancy", "double")}
    rows = {}
    for l, seed in BOOKINGS:
        for arm in ARMS:
            records = []
            for hand in HANDS:
                name = f"L{l}-{seed}-{hand}-{arm}"
                folder = root / "records" / name
                info, tape, signs = delivery(folder, ledger[name], l, seed)
                sizes = ledger[name]["files"]
                records.append(
                    (
                        sizes["home.json"],
                        sizes["pass.npz"],
                        count(info),
                        scores(info, tape, signs),
                        tracks(info, tape, signs),
                    )
                )
            if records[0] != records[1]:
                raise ValueError("Mismatched paired hand controls")
            key = f"L{l}-{seed}-{arm}"
            rows[key] = dict(
                transfers=records[0][2], scores=records[0][3], returns=records[0][4]
            )
            for tag, s in records[0][3].items():
                totals[arm, tag].update(s)
    if len(ledger) != len(rows) * len(HANDS):
        raise ValueError("Unexpected trials")
    for (arm, tag), s in totals.items():
        print(
            arm,
            tag,
            s["n"],
            s["moves"],
            {k: round(s[arm] - s[k], 3) for k in ("native", "sign", "single", "pair")},
        )
    summarise(rows)
    return rows


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    archived = controls()
    if archived["spindle"] != archived["loom"]:
        raise ValueError("Different archived counts")
    for key, v in archived["spindle"].items():
        print(key, v["strict"], v["contacts"])
    print(
        "total transitions",
        np.sum([r["table"] for r in archived["spindle"].values()], axis=0),
    )
    output = dict(archives=archived, comparisons=read(args.root))
    (args.root / "report.json").write_bytes(
        (json.dumps(output, indent=2) + "\n").encode()
    )
