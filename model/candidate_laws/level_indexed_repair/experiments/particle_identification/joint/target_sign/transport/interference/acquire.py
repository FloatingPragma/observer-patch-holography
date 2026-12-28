"""Forward the actual return from U and interfere it with a separately funded pulse."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
base = runpy.run_path(str(HERE.parent / "charging/acquire.py"))
lab, sphere, relay, post, U, S, T, P, N, R, Z = (
    base[k]
    for k in ("lab", "sphere", "relay", "post", "U", "S", "T", "P", "N", "R", "Z")
)
D, W, M = 32676894, 32676868, 32674307
CUTS = (
    0.001,
    0.05,
    0.065,
    0.99,
    1.01,
    1.99,
    2.01,
    2.20,
    2.21,
    2.26,
    2.27,
    3.999,
    4.001,
)


def report(parent, ids, early):
    bank = post(parent, ids, [R] * 4 + [M] * 4)
    before = lab["counts"](bank)
    order = (R, M) if early else (M, R)
    assert lab["mounted"](bank, [ids[u] for u in order for _ in range(3)]) == 0
    return lab["delta"](bank, before)


def run_arm(bank, ids, roster, reporters, phase, mode, signal, reference):
    terminal = {"late": 20, "matched17": 17}.get(mode, 14)
    cp = post(bank, ids, [D] * 61 + [P] * 2)

    def try_issue(u):
        status = int(lab["mounted"](cp, [ids[u]]))
        assert status in (0, 8)
        return status

    before = lab["counts"](cp)
    assert try_issue(P) == try_issue(P) == 0
    prime = lab["delta"](cp, before)
    start = lab["counts"](cp)
    slots = []
    aperture = None
    for tick in range(1, terminal + 1):
        initial = lab["counts"](cp)
        attempts = []
        delivered = False
        if tick in (1, 4, 7) and mode != "blocked":
            old_credit = int(cp.credit[ids[P]])
            attempts.append([U, try_issue(U)])
            if cp.credit[ids[P]] > old_credit:
                assert aperture is None
                aperture = dict(
                    tick=tick,
                    doors=lab["inventory"](cp, ids, reporters),
                    price=base["price"](cp, ids, [U])[str(U)],
                )
        if (
            signal
            and tick in (1, 4, 7)
            and (not mode.startswith("matched") or tick == 7)
        ):
            status = try_issue(P)
            attempts.append([P, status])
            delivered = status == 0
        if tick == terminal:
            cp = post(cp, ids, [P if reference else Z] * 3)
            if reference:
                assert lab["mounted"](cp, [ids[P]] * 3) == 0
                delivered = True
        if not delivered:
            assert lab["mounted"](cp, [ids[D]] * 3) == 0
        slots.append(dict(attempts=attempts, words=lab["delta"](cp, initial)))
    science = lab["delta"](cp, start)
    receiver = bytes.fromhex(science[str(R)])
    coupled = 3 + roster[str(R)][1].index(P)
    amp = 0j
    count = 0
    for byte in receiver:
        side = byte % 8
        assert 3 <= side < 6
        amp *= phase
        if side == coupled:
            amp += 1
            count += 1
    assert len(receiver) == terminal and count <= 2
    reports = [
        [report(cp, ids, value > threshold) for threshold in CUTS]
        for value in (abs(amp) ** 2, count)
    ]
    return dict(
        prime=prime,
        slots=slots,
        receiver=science[str(R)],
        reports=reports,
        aperture=aperture,
    )


def run(width, phase):
    archive = base["read"](HERE.parent / "books.json.gz")
    old = base["read"](PI / "joint/recurring_charge/books.json.gz")
    cases = {}
    for pr in (0, 1):
        bare, ids, roster = lab["apparatus"](width, pr, False, old["reporters"])
        reverse = {idx: u for u, idx in ids.items()}
        touched = {U, S, T, P, N, R, D, W, M}
        for z in touched | {v for u in touched for v in sphere.chart(u)}:
            charts = list(sphere.chart(z))
            priorities = [reverse[int(i)] for i in bare.priority[ids[z]] if i >= 0]
            assert all(bare.near[ids[z], j] == ids[v] for j, v in enumerate(charts))
            assert roster.setdefault(str(z), [charts, priorities]) == [
                charts,
                priorities,
            ]
        for source in ("live", "local", "turn"):
            for x in (-1, 0, 1):
                key = f"{pr}/{source}/{x}"
                bank = relay(
                    bare,
                    ids,
                    old["reporters"],
                    archive[key],
                    "live" if source == "live" else "local",
                    x,
                )
                for mode in (
                    ("normal", "late", "matched", "matched17", "blocked")
                    if source == "live"
                    else ("normal",)
                ):
                    for sig in (0, 1):
                        for ref in (0, 1):
                            cases[f"{key}/{mode}/{sig}{ref}"] = run_arm(
                                bank,
                                ids,
                                roster,
                                old["reporters"],
                                phase,
                                mode,
                                sig,
                                ref,
                            )
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    phase = runpy.run_path(str(PI / "photon/resonance/acquire.py"))["radial_step"]()[4]
    cases = run(5, phase)
    assert run(9, phase) == cases
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        f"{len(cases)} four-shutter exposures and {len(cases) * len(CUTS) * 2} paid reports reproduced on both collars."
    )
