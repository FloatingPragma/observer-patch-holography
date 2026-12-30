"""Run the original three science visits beside two independently funded motors."""

from dataclasses import replace
import ctypes
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE.parent / "acquire.py"))
sphere = p["sphere"]
native = p["lab"]["upstream"]
C, N, L, X = (p[bridge_turns] for bridge_turns in ("C", "N", "W", "G"))
counts, delta = p["counts"], p["delta"]
MODES = {"clock": (6, 12), "short": (3, 12), "no_bridge": (0, 12), "spill": (6, 12)}


def shot(cold, ids, source, mode, roster):
    bridge_turns, pilot_turns = MODES[mode]
    bridge, pilot, detector, terminal = (ids[u] for u in (N, L, C, X))
    motors = {bridge: N, pilot: L}
    inv = {i: u for u, i in ids.items()}
    origin = int(mode != "no_bridge")
    reserve = {
        ids[source]: 1,
        bridge: 3 * (bridge_turns + 2 * origin),
        pilot: 3 * (pilot_turns + 1) + 1,
    }
    b = sphere.reserve(cold, reserve)
    assert b.stock[bridge] == 1 and b.stock[pilot] == 0
    b.stock[pilot] += 4
    b.stock[bridge] += 3 * origin
    b.progress[1] = 0
    # Retain both pilot and science words, including their actual local order.
    view = native["View"](
        *(getattr(b, field).ctypes.data for field in native["FIELDS"])
    )
    for _ in range(2):
        old = counts(b)
        assert (
            native["native"]().advance(
                ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
            )
            == 0
        )
        origin_books = delta(b, old)
        if origin_books:
            break
    assert len(bytes.fromhex(origin_books[str(L)])) == 3
    for i in [pilot, bridge] if origin else [pilot]:
        for j in b.near[i]:
            b.stock[j] -= 1
            b.stock[b.a.sink] += 1
    assert all(b.stock[j] == cold.stock[j] + int(j == pilot) for j in ids.values())
    b.stock[pilot] += 3 * pilot_turns
    b.stock[bridge] += 3 * origin
    b.stock[ids[source]] += 1
    b.progress[1] = 0
    primed = False
    remaining = {bridge: origin, pilot: pilot_turns}
    frames = []
    retired = []
    for _ in range(90):
        before = counts(b)
        nc = int(b.credit[detector])
        error = native["native"]().advance(
            ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
        )
        if error:
            raise RuntimeError(f"Native half-service failed ({error})")
        frame = delta(b, before)
        if not frame and b.settled:
            break
        if not frame:
            continue
        frames.append(frame)
        for i, name in motors.items():
            if not remaining[i]:
                continue
            slots = [v for v in bytes.fromhex(frame.get(str(name), "")) if v < 3]
            if not slots:
                continue
            assert sorted(slots) == [0, 1, 2]
            remaining[i] -= 1
            for door in slots:
                j = int(b.near[i, door])
                assert j != b.a.sink
                if mode == "spill" and j == terminal:
                    continue
                b.stock[j] -= 1
                b.stock[b.a.sink] += 1
                assert b.stock[j] >= 0
                retired.append([len(frames), name, inv[j]])
        if (
            not primed
            and int(b.credit[detector]) > nc
            and len([w for w in bytes.fromhex(frame.get(str(N), "")) if w < 3]) == 1
        ):
            primed = True
            b.stock[bridge] += 3 * bridge_turns
            remaining[bridge] = bridge_turns
    assert b.settled and primed and not any(remaining.values()), (
        mode,
        len(frames),
        primed,
        b.settled,
        remaining,
    )
    assert int(b.stock.sum()) == int(cold.stock.sum()) + sum(reserve.values())
    extras = {}
    for frame in [origin_books, *frames]:
        for key, words in frame.items():
            u = int(key)
            physical = list(sphere.chart(u))
            for word in bytes.fromhex(words):
                if word < 3:
                    v = physical[word]
                    assert b.near[ids[u], word] == (
                        b.a.sink if sphere.drain(v // 2) else ids[v]
                    )
            if key not in roster:
                order = [inv[int(v)] for v in b.priority[ids[u]] if v >= 0]
                assert set(order) == {v for v in physical if not sphere.drain(v // 2)}
                extras[key] = [physical, order]
    return {
        "origin": origin_books,
        "extra_roster": extras,
        "frames": frames,
        "retired": retired,
        "terminal": int(b.stock[terminal]),
    }


def science(cold, ids, source):
    bank = sphere.reserve(cold, {ids[source]: 1})
    sphere.advance_reserved(bank, {ids[source]: 1}, limit=0)
    frames = []
    while not bank.settled:
        old = counts(bank)
        bank.advance(limit=1)
        if frame := delta(bank, old):
            frames.append(frame)
    return frames


def campaign(width, original, held=False):
    cases = {}
    for panel in original["panels"]:
        priority, gap = panel["priority"], panel["gap"]
        cold, ids, roster = p["apparatus"](width, priority, gap, original["reporters"])
        assert roster == panel["roster"]
        if held:
            if gap:
                continue
            counterpart = next(
                row
                for row in original["panels"]
                if row["priority"] != priority and not row["gap"]
            )
            entry = counterpart["roster"][str(X)]
            arr = cold.priority.copy()
            arr[ids[X]] = [ids[u] for u in entry[1]]
            cold = sphere.Settlement(replace(cold.a, priority=arr)).advance()
            roster = roster | {str(X): entry}
            for name in ("plus", "zero"):
                source = p[name.upper()]
                case = shot(cold, ids, source, "clock", roster)
                case["science"] = science(cold, ids, source)
                cases[f"{priority}/0/{name}/clock"] = case
            continue
        for name in ("plus", "zero"):
            for mode in MODES if not gap and name == "plus" else ("clock",):
                cases[f"{priority}/{int(gap)}/{name}/{mode}"] = shot(
                    cold, ids, p[name.upper()], mode, roster
                )
    return cases


if __name__ == "__main__":
    options = sys.argv[1:]
    if not __debug__ or sorted(options) not in (
        [],
        ["--held"],
        ["--record"],
        ["--held", "--record"],
    ):
        raise SystemExit(
            "Enable assertions. Use --held for the held archive; --record creates a missing archive."
        )
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    for held in (False, True) if not options else ("--held" in options,):
        data = campaign(5, old, held)
        assert data == campaign(9, old, held)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        archive = HERE / ("held.json.gz" if held else "books.json.gz")
        if "--record" in options:
            with archive.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == raw
        print(len(data), "runs agree on both physical collars.")
