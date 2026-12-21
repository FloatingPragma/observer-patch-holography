"""Run-length encoding for repeated questions. Local stamps are recovered exactly."""

import json


def encode(x):
    return json.dumps(x, separators=(",", ":")).encode()


def pack(raw):
    out = []
    for chunk in raw[1:-1].replace(b"]],[[", b"]]\n[[").splitlines():
        runs = []
        masks = []
        for row in json.loads(chunk):
            if not masks:
                key = row[:5]
            assert row[:5] == key
            n = len(key[4])
            masks.append(sum((q == "ready") << k for k, q in enumerate(row[7][:n])))
            if row[8] != "waiting":
                runs.append([key, bytes(masks).hex(), row[7][n:], row[8], row[9]])
                masks = []
        assert not masks
        out.append(runs)
    return encode(out)


def expand(packed):
    data = []
    for runs in json.loads(packed):
        trial = []
        v = [0] * 20
        t = [0] * 20
        for key, word, extra, outcome, bill in runs:
            homes = key[4]
            for mask in bytes.fromhex(word):
                ready = []
                for k, h in enumerate(homes):
                    v[h] += 1
                    bit = (mask >> k) & 1
                    t[h] += bit
                    ready.append("ready" if bit else "wait")
                ok = "wait" not in ready
                trial.append(
                    key
                    + [
                        [v[h] for h in homes],
                        [t[h] for h in homes],
                        ready + extra if ok else ready,
                        outcome if ok else "waiting",
                        bill if ok else 0,
                    ]
                )
        data.append(encode(trial))
    return b"[" + b",".join(data) + b"]"
