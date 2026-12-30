"""Follow bilateral science tickets to clearance and date only the launcher's own events."""

from collections import defaultdict, deque
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COMMON = (
    HERE.parents[3] / "particle_identification/energy/rest_pair/optical_x/common_radar"
)
RADAR = run_path(str(COMMON / "read.py"))
MOTION = run_path(str(HERE.parent / "read.py"))


def paired_words(path, pages):
    records = {int(h): deque(bytes.fromhex(raw)) for h, raw in pages.items()}
    words = []
    for h, v in zip(path, path[1:]):
        send, hear = records[h].popleft(), records[v].popleft()
        assert send % 8 < 3 <= hear % 8 < 6 and send >> 3 == hear >> 3
        words.append((send, hear))
    assert not any(records.values())
    return words


def science_pages(shot, motor):
    pages = defaultdict(bytearray)
    for text, raw in shot["pages"].items():
        for w in bytes.fromhex(raw):
            op = w % 8
            source = int(text) if op < 3 else shot["priority"][text][op - 3]
            if not (shot["power"] and source == motor):
                pages[text].append(w)
    return {h: buf.hex() for h, buf in pages.items()}


def check_shot(name, shot, h, motor, path, original):
    caller, science = RADAR["read_shot"](shot, h, motor)
    if name == "motor_only":
        assert not science
        assert len(caller) == 10 and all(clock for _, clock in caller)
        return None
    actual, _ = RADAR["walk"](science, h)
    back = next((j for j in range(1, len(path)) if path[j] == h), None)
    count = len(path) - 1 if name == "cleared" or back is None else back + 1
    assert actual == path[: count + 1]
    paid = paired_words(actual, science_pages(shot, motor))
    if name in ("off", "natural", "cleared"):
        differences = [j for j, (a, b) in enumerate(zip(paid, original)) if a != b]
        if name == "off" or h != 12 or back is None:
            assert not differences
        else:
            assert differences[0] == back
            assert original[back][0] == 41 and paid[back][0] == 57
    # Changing the local intake priority can change its slot code, so compare
    # the physical peer, direction and signed payload on the returning prefix.
    end = count if back is None else back
    assert [s >> 3 for s, _ in paid[:end]] == [s >> 3 for s, _ in original[:end]]
    clock = 0
    events = []
    for (operation, peer), tick in caller:
        if tick:
            clock += 1
        else:
            events.append((operation, peer, clock))
    assert events[0][:2] == ("sent", path[1])
    if back is None:
        assert len(events) == 1
        return None
    assert events[1][:2] == ("received", path[back - 1])
    assert events[2][:2] == ("sent", path[back + 1])
    return events[1][2] - events[0][2], events[2][2] - events[0][2]


def main():
    fresh = MOTION["load"](HERE / "books.json.gz")
    frozen = MOTION["load"](HERE.parent / "books.json.gz")
    assert set(fresh) == {"blank", "C3", "direct"}
    for width, panel in frozen.items():
        for arm, sources in fresh.items():
            for text, case in sources.items():
                h, motor = int(text), case["motor"]
                all_paths = []
                for a in MOTION["ARMS"]:
                    s = panel["arms"][a]["shots"][text]
                    all_paths.append(
                        MOTION["flight"](h, s["words"], panel["roster"], s["loss"])
                    )
                visited = set().union(*all_paths)
                assert set(panel["roster"][text]["doors"]) - visited == {motor}
                s = panel["arms"][arm]["shots"][text]
                path = MOTION["flight"](h, s["words"], panel["roster"], s["loss"])
                original = paired_words(path, s["words"])
                assert (
                    case["cleared"]["settled"] and len(case["cleared"]["turns"]) == 10
                )
                readings = {
                    key: check_shot(key, shot, h, motor, path, original)
                    for key, shot in {
                        **case["shots"],
                        "cleared": case["cleared"],
                    }.items()
                }
                if arm == "C3":
                    next_issue = 2 if h == 12 else 4
                    arrival = 2 if h == 12 else 3
                    assert readings == {
                        "natural": (arrival, next_issue),
                        "off": (0, 0),
                        "first": (next_issue, next_issue),
                        "last": (next_issue - 1, next_issue),
                        "motor_only": None,
                        "cleared": (arrival, next_issue),
                    }
                else:
                    assert all(v is None for v in readings.values())
                print(
                    f"Width {width}, {arm}, {h % 1_000_000}: "
                    f"{len(original)} natural payments, arrival and reissue {readings['natural']}."
                )
    print("Archive SHA-256", sha256((HERE / "books.json.gz").read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
