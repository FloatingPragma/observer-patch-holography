"""Check first deliveries and the complete intervening chain without the simulator."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
relay = run_path(str(HERE.parent / "relay.py"))
m = relay["m"]
far = m["FAR"]
load = m["load"]


def guides():
    data = load(HERE / "labels.json.gz")
    controls = load(HERE.parent / "service.json.gz")
    phase = load(HERE.parents[1] / "phase.json.gz")
    assert len(data) == 16 and data.keys() == controls.keys()
    count = 0
    for key, row in data.items():
        bare = phase[key]["bare"]
        path = relay["L"]["R"]["free_path"](bare, 1950)
        assert (
            len(set(path)) == len(path) - 1
            and path[:2] == [1950, 1947]
            and path[-1] == 1950
        )
        normal = controls[key]["normal"]["2/0"]
        assert row["0"] == normal
        marks = relay["measure"](normal, path, bare, "normal")
        assert marks[1950] == (2, (len(path) - 1) // 2)
        if key == "1/4/2/189":
            assert marks[1950] == (2, 24)
        quiet, _ = relay["L"]["signed"](row["quiet"], False)
        assert all(not tag for book in quiet.values() for _, _, tag in book)
        for u in path[:-1]:
            assert len(quiet[u]) == 36 and all(
                s == "in" and not z for s, _, z in quiet[u]
            )
        for ink in range(4):
            raw = row[str(ink)]
            assert far["strip"](raw) == normal
            log, matched = relay["L"]["signed"](raw, False)
            # Verify all pilot issues against the suppressed-launch control.
            for u in log.keys() - set(path):
                assert log[u] == quiet[u]
            for i, (u, v) in enumerate(zip(path, path[1:])):
                (j,) = [n for n, (s, w, z) in enumerate(log[v]) if s == "in" and w == u]
                a, b = matched[v, j]
                assert a == u and log[u][b] == ("out", v, ink if i else ink & 1)
                received = log[v][j][2]
                prior = {1950: ink & 1, 1947: ink & 2}.get(v, 0)
                for _, _, bits in log[v][:j]:
                    prior |= bits
                if ink == 3:
                    assert received & ~prior & (2 if i else 1)
                    count += 1
    assert count == 688
    print("16 guides, first deliveries with both bits present", count)


def train():
    cases = load(m["TRAIN"] / "on_ticket/survey.json.gz")
    rec = load(HERE.parent / "contacts.json.gz")
    F, R, P = far["F"], far["R"], far["P"]
    U, V, B = 62739, 62748, 62832
    # One-based local receipt and issue numbers. Zero cost on the two
    # intermediate returns. The final return from B is also left free.
    chain = [
        (F, 47, R, 46, 1),
        (R, 47, U, 45, 4),
        (U, 48, V, 48, 4),
        (V, 52, U, 49, 0),
        (U, 51, R, 51, 0),
        (R, 52, F, 53, 4),
        (F, 54, B, 54, 4),
        (B, 55, F, 56, 0),
    ]
    for win in (0, 1):
        prefix = f"{win}/2/three/"
        row = cases[prefix + "prompt"]
        far["blind"](row, "prompt")
        raw = row["cuts"]["zero"]
        assert far["strip"](raw) == cases[prefix + "plain"]["cuts"]["zero"]
        copy = rec[prefix + "period"]
        assert all(
            far["strip"](copy["books"]["zero"])[k] == x
            for k, x in far["strip"](raw).items()
        )
        chart = {int(u): v for u, v in copy["chart"].items()}
        assert all(chart[int(u)] == v for u, v in row["chart"].items())
        ds = far["WORK"]["table"](copy, tuple(map(int, row["chart"])), chart, -1, 96)
        events = far["decode"](row, raw)
        words = far["directions"](events)
        assert words[F][44] == words[F][56] == -P
        assert words[F][:45].count(-P) == 8 and words[F][:57].count(-P) == 10
        assert row["authored"] == [[F, 1, 45], [R, 4, 46], [F, 2, 57], [R, 8, 58]]
        total = Q(0)
        last, n = F, 45
        for u, i, v, j, bit in chain:
            assert last == u and n < i
            dest, z = events[u][i - 1]
            assert dest == v and events[v][j - 1] == (-u, z)
            assert words[u][:i].count(v) == words[v][:j].count(-u)
            if bit:
                assert z & bit
                assert not any(b & bit for _, b in events[v][: j - 1])
                assert not any(
                    a == v and k < j and b & bit for a, b, k in row["authored"]
                )
                total += m["root"](ds[u, v])[0]
            last, n = v, j
        assert (last, n) == (F, 56)
        assert total > Q(4084, 1000) and 2 / total < Q(48965, 100000)
        print(
            "window",
            win,
            "minimum distance",
            float(total),
            "maximum conversion",
            float(2 / total),
        )


def long_return():
    key = "4/2/189"
    route = m["LOCAL"]["R"]["free_path"](
        load(HERE.parents[1] / "phase.json.gz")["1/" + key]["bare"], 1950
    )
    purchases = load(m["TRAIN"] / "echo/aperture/common.json.gz")[key]
    a, b = m["path_bounds"](purchases, route)
    assert len(route) == 49 and b < Q(39045, 1000)
    assert 23 / b > Q(589, 1000)
    assert 23 - Q(48965, 100000) * b > Q(388, 100)
    print(
        "long guide total",
        float(a),
        float(b),
        "lower conversion without service",
        float(23 / b),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    guides()
    train()
    long_return()
