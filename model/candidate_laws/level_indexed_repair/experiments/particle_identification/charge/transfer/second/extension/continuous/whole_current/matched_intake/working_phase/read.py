"""Recover the phase from five observers' latest paid doors, including the controls."""

import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
V = 32674326
PATH = (32674321, 32674416, 32674423, 32674418, 32674429)
SOURCES = (33360904, 32674377, 32674420, 32674325, 32674404)
GAIN = (1, 3, 8, 21, 55)
SENSE = (1, 2, 3, 4, 4)
HALF = (0, 2, 2, 4)
# -1 means spend the original at C, previously placed in local custody.
COMMANDS = {
    "caught": (-1,),
    "parked": (),
    "replacement": (0,),
    "middle": (2,),
    "three-end": (-1, 0, 0),
    "both-second": (-1, 1, 1),
    "both-middle": (-1, 2, 2),
    "mixed": (-1, 1, 2),
    "mixed-reverse": (-1, 2, 1),
    "parked-mixed": (1, 2),
    "plus": (*SENSE, 1),
    "minus": (*SENSE, 0),
    "caught-plus": (-1, *SENSE, 1),
    "caught-minus": (-1, *SENSE, 0),
    "replacement-plus": (0, *SENSE, 1),
    "replacement-minus": (0, *SENSE, 0),
    "half": HALF,
    "two-halves": 2 * HALF,
}


def read_trial(trial, doors, priority, admissions, release, external):
    credits, issues, last_door = {}, {}, {}

    def ticket(row):
        u, v, outgoing, incoming, out_slot, in_slot = row
        assert 0 <= out_slot < 3 and 3 <= in_slot < 6
        assert doors[u][out_slot] == v and priority[v][in_slot - 3] == u
        if u in issues:
            assert outgoing == issues[u] + 1 and out_slot == (last_door[u] + 1) % 3
        if v in credits:
            assert incoming == credits[v] + 1
        issues[u], credits[v], last_door[u] = outgoing, incoming, out_slot

    assert [t[:4] for t in trial["incoming"]] == release
    assert release[-1] == [V, PATH[0], 3, 1]
    for key in ("incoming", "enrollment", "emitter_setup"):
        for row in trial[key]:
            ticket(row)

    def state():
        return tuple(doors[u][last_door[u]] for u in PATH)

    start = state()
    assert all(v not in PATH for v in start)
    positions = [start]
    for pulse, (feed, path) in zip(admissions, trial["pulses"], strict=True):
        j = max(0, pulse)
        u = PATH[j]
        if external and pulse >= 0:
            assert len(feed) == 3
            assert all(t[0] == SOURCES[j] for t in feed)
            assert feed[0][1] == u and all(t[1] not in PATH for t in feed[1:])
            assert {t[1] for t in feed} == set(doors[SOURCES[j]])
        else:
            assert not feed
        for row in feed:
            ticket(row)
        assert path
        for row in path:
            assert row[0] == u and u in PATH
            ticket(row)
            u = row[1]
        assert u not in PATH
        positions.append(state())
    return positions


def next_state(doors, current, inlet):
    """Follow one real moving surplus until it crosses the parked boundary."""
    latest = dict(zip(PATH, current, strict=True))
    u = PATH[inlet]
    visited = set()
    while u in latest:
        key = (u, tuple(latest.values()))
        assert key not in visited
        visited.add(key)
        v = doors[u][(doors[u].index(latest[u]) + 1) % 3]
        latest[u] = v
        u = v
    return tuple(latest.values())


def verify():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert set(archive) == {"0", "1"}
    for mount, data in archive.items():
        doors = {int(u): v for u, v in data["neighbours"].items()}
        priority = {int(u): v for u, v in data["priority"].items()}
        for i, u in enumerate(PATH):
            assert set(doors[u]).intersection(PATH) == {
                v for j, v in enumerate(PATH) if abs(i - j) == 1
            }

        def observe(trial, sequence, case, external=True):
            return read_trial(
                trial, doors, priority, sequence, old[mount][case]["release"], external
            )

        positions = observe(data["calibration"]["cycle"], 144 * (0,), "direct", False)
        assert len(set(positions)) == 144 and positions[0] == positions[-1]
        dial = {s: n for n, s in enumerate(positions[:-1])}
        for n, state in enumerate(positions[:-1]):
            for j, step in enumerate(GAIN):
                assert dial[next_state(doors, state, j)] == (n + step) % 144
        secondary = observe(
            data["calibration"]["other-sites"], (1, 2, 3, 4), "direct", False
        )
        assert [dial[s] for s in secondary] == [0, 3, 11, 32, 87]
        assert set(data["cases"]) == {
            "direct",
            "mixed-returned",
            "AA",
            "AB",
            "BA",
            "BB",
        }
        for name, studies in data["cases"].items():
            assert set(studies) == set(COMMANDS)
            answers = {}
            for key, steps in COMMANDS.items():
                states = observe(studies[key], steps, name)
                phase = 0
                assert dial[states[0]] == phase
                for j, state in zip(steps, states[1:], strict=True):
                    phase = (phase + GAIN[max(0, j)]) % 144
                    assert dial[state] == phase
                answers[key] = phase
            for prefix in ("", "caught-", "replacement-"):
                fwd, back = (studies[prefix + s]["pulses"] for s in ("plus", "minus"))
                assert fwd[:-1] == back[:-1]
                assert fwd[-1][0][0][0] == SOURCES[1]
                assert back[-1][0][0][0] == SOURCES[0]
            assert [
                answers[s] for s in ("parked", "caught", "replacement", "middle")
            ] == [0, 1, 1, 8]
            assert [
                answers[s]
                for s in (
                    "three-end",
                    "both-second",
                    "mixed",
                    "mixed-reverse",
                    "both-middle",
                )
            ] == [3, 7, 12, 12, 17]
            assert [
                answers[s]
                for s in (
                    "plus",
                    "minus",
                    "caught-plus",
                    "caught-minus",
                    "replacement-plus",
                    "replacement-minus",
                    "half",
                    "two-halves",
                )
            ] == [1, 143, 2, 0, 2, 0, 72, 0]
            # W reports its latest own payee. An odd response to field sense
            # appears with the retained payment and also with an ordinary one.
            assert [
                positions[answers[s]][1]
                for s in (
                    "plus",
                    "minus",
                    "caught-plus",
                    "caught-minus",
                    "replacement-plus",
                    "replacement-minus",
                )
            ] == [SOURCES[1], SOURCES[1], PATH[0], SOURCES[1], PATH[0], SOURCES[1]]
    for n in range(1, 6):
        shifts = {sum(batch) % 144 for batch in combinations_with_replacement(GAIN, n)}
        assert not {1, 143} <= shifts
    print(
        "144 distinct paid positions; 720 single-input transitions checked per mounting."
    )
    print(
        "Physical reference senses +1 and -1 cost six accepted tickets each. Four make a half-turn."
    )
    print(
        "W distinguishes the two senses with the caught or replacement unit, and agrees when it is parked."
    )
    print(
        "All six inlet preparations give 1 singly; three actual payments give 3, 7, 12 or 17."
    )


if __name__ == "__main__":
    assert __debug__
    verify()
