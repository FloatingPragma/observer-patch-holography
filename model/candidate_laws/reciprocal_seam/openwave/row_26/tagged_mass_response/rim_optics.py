"""Current, field energy and three clocked pulse receivers on the two charged catalogue paths."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json

import numpy as np

from ....electric import ElectricField, swap_term
from ...row_02.energy_exchange.route_field_clocks import clock_decoder
from .measure import ARCHIVE, HERE, RELEASE

RUN = "level202-r7904"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
TAPS = [(249, 202), (40, 228), (53, 42)]
LAUNCH = (248, 251)
SOURCE = (52, 40)
WINDOW = 8


def load_faces():
    folder = ARCHIVE / RELEASE / "observations" / RUN
    raw = (folder / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == MANIFEST
    meta = json.loads(raw)

    def data(file, width, dtype):
        return np.memmap(
            folder / "material" / file,
            dtype=dtype,
            mode="r",
            shape=(meta["owners"], width),
        )

    graph = data("neighbors.u32", 3, "<u4")
    back = data("reverse.u8", 3, "u1")
    core = data("core-mask.u8", 1, "u1")
    electric = data("electric.i8", 8, "i1")
    rows = data("rows.u8", 48, "u1")
    keys = data("keys.u64", 1, "<u8")
    seen = set()
    openings = []
    initial = {}

    def raw_link(u, v):
        s = graph[u].tolist().index(v)
        t = int(back[u, s])
        assert graph[v, t] == u and back[v, t] == s and core[u, 0] and core[v, 0]
        value = int(electric[u, s])
        assert value != -128 and -value == int(electric[v, t])
        assert rows[u, 4 + s] >> 4 != 3 and rows[v, 4 + t] >> 4 != 3
        return value

    for entry in (LAUNCH, SOURCE, SOURCE[::-1]):
        u, v = entry
        s = graph[u].tolist().index(v)
        face = []
        while u not in face:
            face.append(u)
            assert len(face) <= 6
            seen.add(u)
            v = int(graph[u, s])
            f = raw_link(u, v)
            initial[tuple(sorted((u, v)))] = f if u < v else -f
            u, s = v, (int(back[u, s]) + 1) % 3
        assert len(face) == 6 and face[0] == u and int(graph[u, s]) == entry[1]
        openings.append(face)
    assert openings[1] == [52, 40, 228, 248, 200, 20]
    # The two changed weak stocks have the same load and every other incident end is colour.
    neighbours = sorted(
        (set(map(int, graph[52])) | set(map(int, graph[40]))) - set(SOURCE)
    )
    assert len(neighbours) == 4 and all(
        int(electric[u, 6]) == 1 and int(rows[u, 1]) == 1 for u in neighbours
    )
    assert [int(electric[u, 6]) for u in (*SOURCE, *LAUNCH)] == [0, -3, 1, 0]
    assert all(int(rows[u, 1]) == 1 for u in (*SOURCE, *LAUNCH))
    # All three colours give the same signed current on the exit.
    assert all(swap_term(c, 4, 0).flux == -1 for c in (1, 2, 3))
    assert raw_link(*SOURCE) == 3 and raw_link(*LAUNCH) == 0
    return (
        openings,
        initial,
        {str(u): int(keys[u, 0]) for u in sorted(seen)},
        rows[52, 0:3].tolist(),
    )


def run():
    faces, initial, offsets, stage = load_faces()
    source_alternative = dict(initial)
    source_alternative[tuple(sorted(SOURCE))] = -swap_term(4, 5, 3).flux

    def energy(e):
        return sum(Q(x * x, 18) for x in e.values())

    assert energy(initial) - energy(source_alternative) == Q(1, 2)

    def read(e, launch, delay, shutter):
        field = ElectricField(
            e, e, faces=faces if not shutter else [faces[0], faces[2]]
        )
        if launch == -1:
            field.apply_term(*LAUNCH, swap_term(1, 4, field.read(*LAUNCH)))
        started = [field.read(*pair) for pair in TAPS]
        trail = [started]
        for i in range(WINDOW):
            if i == delay and launch:
                stocks = (1, 4) if launch > 0 else (4, 1)
                field.apply_term(*LAUNCH, swap_term(*stocks, field.read(*LAUNCH)))
            field.step()
            trail.append([field.read(*pair) for pair in TAPS])
        return trail

    # In the reverse-current panel the sham starts with the same already displaced outlet.
    decoder = clock_decoder()
    for face, tap in zip(faces, TAPS, strict=True):
        assert any((u, face[(j + 1) % 6]) == tap for j, u in enumerate(face))
    clocks = []
    for face, tap in zip(faces, TAPS, strict=True):
        cycle = list(zip(face, face[1:] + face[:1], strict=True))
        clock = ElectricField(cycle, dict.fromkeys(cycle, 1), faces=[face])
        marks = [(clock.read(*tap), Q(0))]
        for i in range(WINDOW):
            old = clock.read(*tap)
            clock.step()
            now = clock.read(*tap)
            marks.append((now, (now - old) * 3))
        assert [decoder[m] for m in marks] == list(range(WINDOW + 1))
        clocks.append([list(map(str, m)) for m in marks])
    arms = {}
    for label, e in (("native_rim", initial), ("weak_exchange", source_alternative)):
        result = {}
        forward_sham = read(e, 0, 0, False)
        for name, launch, delay, shutter in (
            ("send", 1, 0, False),
            ("inverse", -1, 0, False),
            ("delay", 1, 2, False),
            ("shutter", 1, 0, True),
        ):
            baseline = dict(e)
            if launch == -1:
                baseline[LAUNCH] = -1
            blank = read(baseline, 0, 0, shutter)
            pulse = read(e, launch, delay, shutter)
            differential = [
                [p - b for p, b in zip(ps, bs, strict=True)]
                for ps, bs in zip(pulse, blank, strict=True)
            ]
            onsets = [
                next((i for i, ap in enumerate(differential) if ap[j]), None)
                for j in range(3)
            ]
            result[name] = dict(
                first_marks=onsets,
                first_readings=[
                    str(differential[n][j]) if n is not None else None
                    for j, n in enumerate(onsets)
                ],
                signed_trace_by_mark=[list(map(str, ap)) for ap in differential],
            )
        arms[label] = dict(
            field_work_on_three_faces=str(energy(e)),
            raw_sham=[list(map(str, ap)) for ap in forward_sham],
            comparisons=result,
        )
    pw, alt = arms.values()
    assert pw["comparisons"] == alt["comparisons"] and pw["raw_sham"] != alt["raw_sham"]
    ctr = pw["comparisons"]
    assert ctr["send"]["first_marks"] == [1, 2, 3] and ctr["delay"]["first_marks"] == [
        3,
        4,
        5,
    ]
    assert ctr["shutter"]["first_marks"] == [1, None, None]
    assert [str(-Q(v)) for v in ctr["send"]["first_readings"]] == ctr["inverse"][
        "first_readings"
    ]
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=MANIFEST,
        component=79044077650042,
        faces=faces,
        offsets_for_native_rows=offsets,
        weak_swap_rows=SOURCE,
        colour_exit_rows=LAUNCH,
        raw_source_load_stage=stage,
        receiver_taps=TAPS,
        complete_source_material_change="0",
        local_clock_words=clocks,
        arms=arms,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    content = json.dumps(run(), indent=2) + "\n"
    target = HERE / "rim-optics.json"
    if opts.verify:
        assert content == target.read_text()
    else:
        target.write_text(content)
    print(
        "Verified both charged rims, electrical weighing and three source-matched clock receivers."
    )
