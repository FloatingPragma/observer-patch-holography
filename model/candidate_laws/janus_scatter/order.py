"""First-return order for all translated three-launch preparations."""

from collections import deque
from hashlib import sha256
import json
from multiprocessing import Pool
import subprocess
import sys

from . import law, reader, trial


def charts(near):
    """Propagate a rooted oriented contact, rejecting inconsistencies."""
    for root in range(len(near)):
        for slot in range(3):
            mapping = {}
            pending = deque([(0, root, slot)])
            while pending:
                h, image, offset = pending.popleft()
                if h in mapping:
                    if mapping[h] != (image, offset):
                        break
                    continue
                mapping[h] = image, offset
                for i, peer in enumerate(near[h]):
                    other = near[image][(offset+i) % 3]
                    shift = near[other].index(image)-near[peer].index(h)
                    pending.append((peer, other, shift % 3))
            else:
                if len({h for h, _ in mapping.values()}) == len(near):
                    yield mapping


def launches(frame, case):
    positions = ((0, 0), (0, 1), (10, 1))
    return tuple(3*frame[h][0] + (frame[h][1]+k) % 3
                 for i, (h, k) in enumerate(positions) if case & (1 << i))


def read_local(book, slots, offset):
    """Only incoming pages at one home. No opening copies or route history."""
    return [[r, (k-offset) % 3] for r in range(1, len(book))
            for k, (word, back) in enumerate(zip(book[r][1], slots, strict=True))
            if reader.labels(word)[back] < 0]


def study(data, frame, rule):
    inverse = {j: i for i, (j, _) in frame.items()}
    h, shift = frame[0]
    slots = [data["near"][j].index(h) for j in data["near"][h]]
    arrivals = read_local(data["books"][h], slots, shift)
    meetings = []
    for r, _, incoming, _ in reader.audit(data, rule):
        for j, bits in enumerate(incoming):
            if sum(bits) < 0:
                i = inverse[j]
                contacts = [k for k in range(3) if bits[(k+frame[i][1]) % 3] < 0]
                meetings.append([r, i, contacts])
    return dict(arrivals=arrivals, meetings=sorted(meetings))


def scheduled(frames):
    for i, frame in enumerate(frames):
        for case in range(8):
            yield frame, case, 44210000+8*i+case, launches(frame, case)


def independent(task):
    level, seed, rule, marks = task
    books = law.settle(level, seed, rule, order=seed % 3, negatives=marks)
    return trial.canonical(law.turn.record(level, books))


def verified(kernel, rule, args, pool, level=1):
    command = ["node", str(trial.HERE / "launch.mjs"), kernel, rule, str(level)]
    # Pass one small list of launch instructions to the Collider.
    jobs = ((level, seed, rule, marks) for seed, marks in args)
    with subprocess.Popen(command, stdout=subprocess.PIPE, stdin=subprocess.PIPE) as proc:
        proc.stdin.write(json.dumps(args).encode())
        proc.stdin.close()
        local = pool.imap(independent, jobs)
        for (seed, _), raw, expected in zip(args, proc.stdout, local, strict=True):
            line = raw.rstrip(b"\r\n") + b"\n"
            if line != expected:
                raise ValueError(f"Different journal for {seed=} {rule=}")
            data = json.loads(line)
            reader.turn.validate(data, level)
            yield line, data
        if proc.wait():
            raise ValueError("Collider run failed")


def batch(kernel, rule, frames, pool):
    schedule = list(scheduled(frames))
    args = [[seed, marks] for _, _, seed, marks in schedule]
    records = []
    digest = sha256()
    journals = verified(kernel, rule, args, pool)
    for (frame, case, seed, _), (line, data) in zip(schedule, journals, strict=True):
        digest.update(line)
        outcome = study(data, frame, rule)
        if len(records) <= case:
            records.append(outcome)
        elif outcome != records[case]:
            raise ValueError(f"Translated outcomes differ at {seed=}")
    return dict(rule=rule, count=len(schedule), digest=digest.hexdigest(), subsets=records)


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    frames = list(charts(near))
    if len(frames) != 60:
        raise ValueError("Expected 60 oriented charts")
    with Pool(4) as pool:
        return [batch(kernel, rule, frames, pool) for rule in ("scatter", "fixed")]


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
