"""Co-fund two authenticated return routes and vary only a local output marker."""

import argparse
from dataclasses import replace
import gzip
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("oph_triangle_acquisition", HERE.parent / "measure.py")
native = module_from_spec(spec)
spec.loader.exec_module(native)

ROUTES = {66: 95, 126: 95, 93: 126, 64: 93}
HOMES = (43, 45, 64, 66, 93, 95, 126)


def start_at_ninth(cut, ordinary):
    bank = native.reserve(cut, native.PROBE + [66] * 3)
    side = cut.near[45].tolist().index(66)
    ticket = [45, side, int(cut.sent[45, side]) + 9]
    native.advance_reserved(bank, native.PROBE, limit=0)
    while True:
        native.advance_reserved(bank, limit=1)
        if bank.sent[45, side] >= ticket[2] and any(
            e[2:5] == ["receive", 45, ticket] for e in native.events(bank, cut, 66)
        ):
            break
        assert not bank.settled
    for h, prefix in native.actions(native.paid_words(cut, bank)).items():
        assert prefix == ordinary[h][: len(prefix)]
    bank.mask[66] |= native.GO
    native.advance_reserved(bank, [66] * 3, limit=1)
    assert (
        len(
            [
                e
                for e in native.events(bank, cut, 95)
                if e[2:4] == ["receive", 66] and e[5] & native.GO
            ]
        )
        == 1
    )
    return bank


def acquire_arm(cut, started, policy, pulse):
    # Early/late/silent output changes labels only. All grant triggers use native.OUT.
    budgets = {95: 3, 66: 3, 126: 3, 93: 3, 64: 6}
    bank = native.reserve(started, budgets)
    assert not native.np.any(bank.mask & (native.OUT | native.BACK))
    bank.mask[95] |= native.OUT
    pending = [95] * 3
    cursor = {h: len(bank.words(h)) for h in ROUTES}
    triggered = {}
    second = None
    while True:
        native.advance_reserved(bank, pending, limit=1)
        pending = []
        for h, predecessor in ROUTES.items():
            end = len(bank.words(h))
            if end == cursor[h]:
                continue
            for entry, w in enumerate(bank.words(h)[cursor[h] : end], cursor[h] + 1):
                op = int(w) & 7
                if (
                    op >= 3
                    and h not in triggered
                    and bank.priority[h, op - 3] == predecessor
                    and (int(w) >> 3) & native.OUT
                ):
                    triggered[h] = entry
                    pending.extend([h] * 3)
                    if h == 64 and policy == "now":
                        bank.mask[64] |= native.BACK
                elif (
                    h == 64
                    and h in triggered
                    and second is None
                    and entry > triggered[h]
                    and (
                        (pulse == 8 and op >= 3)
                        or (pulse == 9 and op < 3 and bank.near[h, op] == 43)
                    )
                ):
                    second = entry
                    pending.extend([h] * 3)
                    if policy in ("next", "skip"):
                        bank.mask[64] |= native.BACK
            cursor[h] = end
        if bank.settled and not pending:
            break
    mechanical = native.actions(native.paid_words(cut, bank))
    words = {str(h): bank.words(h)[len(cut.words(h)) :].tobytes().hex() for h in HOMES}
    funding = {str(h): n - bank.remaining[h] for h, n in budgets.items()}
    return mechanical, dict(
        triggers={str(h): entry for h, entry in triggered.items()},
        additional64=second,
        grants=funding,
        words=words,
    )


def acquire(pulse):
    out = {}
    for seed in (1500, 1501):
        original = native.load(
            (native.CUT if seed == 1500 else native.CUT / "nested_sources")
            / f"books-202-{seed}.json.gz"
        )
        probe = native.load(
            native.CUT / f"entropy_volume/material_probe/paired-{seed}.json.gz"
        )
        setup = native.prepare(202, seed=seed, stock=4, reverse_priority=True)
        root = native.Settlement(
            replace(setup, mask=setup.mask & native.np.uint8(3))
        ).advance()
        rows = out[str(seed)] = {}
        for mask in ("10", "11"):
            cut = native.settle(
                root, native.grants(int(mask), original["sourcePairs"], "location")
            )
            assert native.actions(native.paid_words(root, cut)) == native.actions(
                original["modes"]["location"]["runs"][mask]["words"]
            )
            launcher = native.start if pulse == 8 else start_at_ninth
            started = launcher(cut, native.actions(probe[mask]["11+10"]))
            policies = rows[mask] = {}
            for policy in ("now", "next" if pulse == 8 else "skip", "silent"):
                doors, arm = acquire_arm(cut, started, policy, pulse)
                if policy == "now":
                    reference = doors
                else:
                    assert (
                        reference == doors
                    )  # EVERY home, even off the enrolled routes
                    assert all(
                        arm[k] == policies["now"][k]
                        for k in ("triggers", "additional64", "grants")
                    )
                policies[policy] = arm
            print(
                seed,
                mask,
                "three native policies; all mechanical words identical",
                flush=True,
            )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--pulse", type=int, choices=(8, 9), default=8)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification uses assertions")
    raw = json.dumps(
        acquire(args.pulse), separators=(",", ":"), sort_keys=True
    ).encode()
    path = HERE / ("books.json.gz" if args.pulse == 8 else "pulse9-books.json.gz")
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
