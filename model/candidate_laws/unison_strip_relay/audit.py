"""Audit disjoint relay records on the two parent hands."""

from .clock import score
from ..chime.sphere import _codes
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import sys
import json
from ..unison import observer
from ..unison_loom.circuit_work.release import load
from .local import local
from .traffic import invert, profile, hide, rotate
from .release import LIVE
from .machine import (
    POS,
    NEG,
    WORK,
    BANK_IN,
    OUT_B,
    ARRIVE,
    FLASH,
    SOURCE_OTHER,
    SETTINGS,
    need,
    longest,
)
import numpy as np
from ..unison.candidate import appointments
from ..unison_loom.circuit_work.release import PIN
from .stages import DISPLAY, local_cost


def score_field(rec, table):
    lab = table["lab"]
    t, n, _ = lab.shape
    route = longest(rec["neighbors"])
    # Only the individual traffic counters and public adjacency enter here.
    increment = lab[:, route[:-1], POS] - lab[:, route[1:], NEG]
    change = np.zeros((t, n), dtype=int)
    change[:, route[:-1]] -= increment
    change[:, route[1:]] += increment
    d = change.cumsum(axis=0)
    need(np.all(d.sum(axis=1) == 0) and np.all(np.abs(d) <= 1), "charge loss")
    ordinary = _codes(rec)[:, 2::3].T.astype(int) // 3 % 3 - rec["initial_loads"]
    _, order, slot, _, _ = appointments(rec)
    i, j = np.array(order).T
    # Subtract the ordinary primary reading's known contribution first.
    contrast = d[:, i] - d[:, j]
    observed = float(np.sum(contrast * table["close"][:, slot]) - np.sum(d * ordinary))
    return dict(
        observed=observed,
        expected=int(np.sum(d * d)),
        variance=3 * int(np.sum(contrast * contrast)),
    )


def check_clocks(info, table):
    lab = table["lab"]
    row = score(info, lab)
    route = longest(info["neighbors"])
    # Independent display gain and origin. Destroy every shared row position.
    altered = lab[::-1].copy()
    for x, h in enumerate(route):
        altered[:, h] = np.roll(altered[:, h], h, axis=0)
        if x not in (0, 23):
            continue
        for k in DISPLAY:
            values = altered[:, h, k]
            altered[:, h, k] = np.where(values != 0, (h + 2) * values + 907, 0)
    need(row == score(info, altered), "uses hidden ordering")
    if row["status"] == "full":
        n = row["n"]
        # Tamper separately with the private watch, second station, impulse,
        # work, last chirp and independent distance readings.
        for key in [ARRIVE, OUT_B, BANK_IN, WORK, FLASH + 2 + 2 * n, SOURCE_OTHER]:
            forged = lab.copy()
            at = np.argwhere(forged[:, :, key] != 0)
            need(len(at) > 0, "no observation to corrupt")
            u, h = at[0]
            forged[u, h, key] += 1
            try:
                score(info, forged)
            except ArithmeticError:
                pass
            else:
                raise ValueError("missed alteration " + str(key))
        # Two comparison watches. Neither one step per admission nor waiting
        # only while stationary matches the returned beat count.
        need(0 < row["carried"] < row["elapsed"], "unresolved clock")
    return row


def verify(root, seed):
    baseline = None
    summaries = {}
    for hand in ("spindle", "loom"):
        folder = root / hand
        buf = (folder / "manifest.json").read_bytes()
        manifest = json.loads(buf)
        need(
            manifest["kernel"] == PIN
            and manifest["hand"] == hand
            and manifest["law"] == "Unison Relay",
            "law",
        )
        labels = [
            f"{seed}_{i}_{s}"
            for i in range(len(SETTINGS))
            for s in ((1, 0) if not i else (1,))
        ]
        need([r["name"] for r in manifest["releases"]] == labels, "panel")
        results = {}
        paired = None
        groups = {}
        public = {}
        for row in manifest["releases"]:
            name = row["name"]
            path = folder / name
            need(
                row["files"]
                == {p.name: sha256(p.read_bytes()).hexdigest() for p in path.iterdir()},
                "file change",
            )
            sample = load(path)
            need(sample[0]["level"] == 2 and sample[0]["seed"] == seed, "booking")
            info, table, hands, receipt = observer.delivered(
                *sample, who=319, corner_bundle=True
            )
            primary = observer.delivered(*sample, who=0, corner_bundle=True)[-1]
            need(
                [primary, receipt] == row["receipts"]
                and receipt["active_sha256"] == primary["active_sha256"],
                "custody",
            )
            choice = int(name.split("_")[1])
            # A closed trip is part of the domain. Do not send the
            # capture reading itself to the traffic reader.
            answer = None
            if np.any(table["lab"][:, :, ARRIVE]):
                f = hide(info, table["lab"])
                answer = invert(profile(f))
                need(answer == invert(profile(rotate(f))), "address labels")
            clock = check_clocks(info, table)
            if clock["status"] == "full":
                need(answer and answer[0] == clock["rest"], "wrong rest")
                need(
                    any(
                        (a, b, n) == (*clock["release"], clock["n"])
                        for r, m, a, b, n in answer[1]
                    ),
                    "lost route",
                )
            elif clock["status"] in ("rest", "refused"):
                need(answer is None, "spurious response")
            if hand == "spindle":
                for shuffle in (13, 109):
                    data, _ = local(info, SETTINGS[choice], shuffle)
                    np.testing.assert_array_equal(
                        data, table["lab"][:, longest(info["neighbors"])]
                    )
            if name.endswith("_1"):
                route = longest(info["neighbors"])
                lab = table["lab"]
                steps = lab[:, route[:-1], POS] - lab[:, route[1:], NEG]
                groups.setdefault(steps.tobytes(), []).append(choice)
                h = sha256(json.dumps(info, sort_keys=True).encode())
                for k in ("close", "rate", "lo", "hi"):
                    h.update(table[k].tobytes())
                h.update(hands.tobytes())
                public.setdefault(h.digest(), []).append(choice)
            tests = score_field(info, table)
            results[name] = dict(
                clock=clock,
                traffic=answer,
                field=tests,
                cost=local_cost(info),
                passes=info["passes"],
            )
            if name == labels[0]:
                paired = (info, table)
            if name == labels[1]:
                need(
                    info == paired[0]
                    and np.array_equal(table["lab"], paired[1]["lab"]),
                    "neutral control",
                )
                diff = results[labels[0]]["field"]["observed"] - tests["observed"]
                need(abs(diff - tests["expected"]) < 1e-8, "coupled source")
            if hand == "spindle":
                print(
                    name,
                    clock["status"],
                    clock.get("rest"),
                    clock.get("n"),
                    tests,
                    flush=True,
                )
        need(list(groups.values()) == list(public.values()), "field equivalence")
        need(any(1 in g and 2 in g for g in groups.values()), "field alias")
        if baseline is not None:
            need(results == baseline, "parent disagreement")
        baseline = results
        summaries[hand] = sha256(buf).hexdigest()
    print("verified", seed, summaries, flush=True)
    return dict(releases=results, manifests=summaries, groups=list(groups.values()))


def main():
    base = Path(sys.argv[1])
    for s in sys.argv[2:] or list(map(str, [6093, *LIVE])):
        seed = int(s)
        root = base / ("pilot" if seed == 6093 else "panel-" + s)
        report = verify(root, seed)

        def asint(x):
            if isinstance(x, Fraction) and x.denominator == 1:
                return int(x)
            raise TypeError(x)

        (root / "audit.json").write_text(
            json.dumps(report, indent=2, default=asint, allow_nan=False) + "\n",
            encoding="utf-8",
            newline="\n",
        )


if __name__ == "__main__":
    print("Unison Strip Relay. The final law remains open.")
    main()
