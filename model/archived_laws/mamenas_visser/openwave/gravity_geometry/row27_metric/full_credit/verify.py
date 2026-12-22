"""Standalone verification of the observed words and integer timing witnesses."""

import ast
import hashlib
import json
import math
from pathlib import Path
import struct
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
STOPS = (16, 32, 48, 64, 96)
MATERIAL = ((6, "quiet"), (8, "low"), (9, "high"))


def read_npy(archive, name, n):
    stream = archive.open(name + ".npy")
    if stream.read(8) != b"\x93NUMPY\x01\x00":
        raise ValueError("Expected version-one NPY array")
    size = struct.unpack("<H", stream.read(2))[0]
    header = ast.literal_eval(stream.read(size).decode("ascii"))
    assert (
        header["descr"] == "|u1"
        and header["shape"] == (n, 2)
        and isinstance(header["fortran_order"], bool)
    )
    raw = stream.read()
    assert len(raw) == 2 * n and 1 <= min(raw) <= max(raw) <= 97
    if header["fortran_order"]:
        ordered = bytearray(2 * n)
        ordered[::2], ordered[1::2] = raw[:n], raw[n:]
        return bytes(ordered)
    return raw


def times_bin(t):
    return sum(t > s for s in STOPS)


def lower(n, k, p):
    if k < 0:
        return 0.0
    if k >= n or p == 0:
        return 1.0
    if p == 1:
        return 0.0
    if k >= n * p:
        return 1 - lower(n, n - k - 1, 1 - p)
    term = math.exp(
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + k * math.log(p)
        + (n - k) * math.log1p(-p)
    )
    total = term
    for j in range(k, 0, -1):
        term *= j * (1 - p) / ((n - j + 1) * p)
        total += term
        if term < total * 1e-16:
            break
    return total


def intervals_admit(k, n, mass, total):
    p = mass / total
    tail = 0.005 / (2 * 432)
    return lower(n, k, p) >= tail and lower(n, n - k, 1 - p) >= tail


def unpack_hex(value):
    return [(v >> s) & 1 for v in bytes.fromhex(value) for s in range(8)]


def vectors(triples):
    pulse = [0] * 36
    source = [0] * 36
    received = [0] * 36
    for b, p, mass in triples:
        assert 0 <= b < 36 and 0 <= p < 36 and isinstance(mass, int) and mass > 0
        both = 6 * min(b // 6, p // 6) + min(b % 6, p % 6)
        source[b] += mass
        pulse[p] += mass
        received[both] += mass
    return [source, received], pulse


def compare_pulses(raw, witnesses):
    denom = witnesses["denominator"]
    for d, direction in enumerate(("forward", "return")):
        v = witnesses["results"][direction]
        by_world = []
        for world in ("high_later", "common", "high_earlier"):
            pulses = []
            for code, name in MATERIAL:
                source = v["sources"][name]
                model, latent = vectors(source[world])
                assert (
                    sum(latent) == denom
                    and model == source["admissible_receiver_masses"]
                )
                pulses.append(latent)
                for on in (0, 1):
                    sample = raw[(0, d, code, on)] + raw[(1, d, code, on)]
                    counts = [0] * 36
                    for i in range(0, len(sample), 2):
                        cell = 6 * times_bin(sample[i]) + times_bin(sample[i + 1])
                        counts[cell] += 1
                    assert counts == source["observed_counts"][on]
                    assert all(
                        intervals_admit(k, 6144, m, denom)
                        for k, m in zip(counts, model[on], strict=True)
                    )
            if world == "common":
                assert pulses[0] == pulses[1] == pulses[2]
            by_world.append(sum(pulses[2][:18]) - sum(pulses[1][:18]))
        assert by_world == v["high_minus_low_internal_by_48_mass"]
        assert by_world[0] < -denom / 10 < 0 < denom / 10 < by_world[2]
        print(
            direction,
            "common, earlier and later pulse-time witnesses pass exact sum checks",
        )


def check_decoder(raw, radar):
    for det, instrument in enumerate(("internal", "polarimeter")):
        for code, label in MATERIAL:
            for k in (8, 16, 64):
                for t in STOPS:
                    record = radar["results"][f"{instrument}_{label}_t{t}_k{k}"]["held"]
                    words = {
                        s: unpack_hex(encoded)
                        for s, encoded in record["bits_hex"].items()
                    }
                    read = (words["received"], words["returned"])
                    sent = (
                        words["challenge"],
                        [
                            a ^ b
                            for a, b in zip(
                                read[0], words["private_reply"], strict=True
                            )
                        ],
                    )
                    for d in (0, 1):
                        off = raw[(1, d, code, 0)][det::2]
                        on = raw[(1, d, code, 1)][det::2]
                        for block, (x, out) in enumerate(
                            zip(sent[d], read[d], strict=True)
                        ):
                            start = block * k
                            end = start + k
                            delta = sum(j <= t for j in on[start:end]) - sum(
                                j <= t for j in off[start:end]
                            )
                            if delta:
                                assert out == (x if delta > 0 else 1 - x)
                    answer = [x ^ y for x, y in zip(sent[0], read[1], strict=True)]
                    assert answer == words["answer"]
                    errors = [
                        sum(x != y for x, y in zip(a, b, strict=True))
                        for a, b in (
                            (sent[0], read[0]),
                            (sent[1], read[1]),
                            (answer, words["private_reply"]),
                            (words["shuffled_answer"], words["private_reply"]),
                        )
                    ]
                    assert errors == record["forward_return_exchange_control_errors"]


def private_signal_gate(radar):
    tail = 0.005 / (2 * 480)
    for _, source in MATERIAL:
        key = f"internal_{source}_t64_k16"
        primary = radar["results"][key]["held"]
        errors, shuffled = primary["forward_return_exchange_control_errors"][2:]
        count = primary["frames"]
        if not (errors < count / 2 and lower(count, errors, 0.5) < tail):
            raise ValueError(
                "Private reply fails the registered fair-channel comparison"
            )
        if min(lower(count, shuffled, 0.5), lower(count, count - shuffled, 0.5)) < tail:
            raise ValueError("Shuffled-rail control differs from a fair channel")


def check_helicity():
    receipt = json.loads((HERE / "helicity.json").read_bytes())
    cells = receipt["chamber_cells"]
    graph = {c: set() for c in cells}
    for a, b in receipt["chamber_live_links"]:
        graph[a].add(b)
        graph[b].add(a)
    assert len(cells) == 19 and sorted(map(len, graph.values())) == [1, 1] + [2] * 17
    start, middle, end = receipt["station_ids"]

    def distances(start):
        dist = {start: 0}
        queue = [start]
        for c in queue:
            for n in graph[c]:
                if n not in dist:
                    dist[n] = dist[c] + 1
                    queue.append(n)
        return dist

    left = distances(start)
    assert (
        len(left) == 19
        and left[end] == 12
        and left[middle] == distances(end)[middle] == 6
    )
    for entries in receipt["results"].values():
        paired = entries["paired"]
        assert (
            paired["every_mark_and_record_equal"]
            and len(paired["per_trial_digests"]) == 64
        )
        assert (
            paired["public_marks_compared"] == 64 * 96 * receipt["contacts_per_sweep"]
        )
        for obs in entries["independent"]:
            for hist, hits in zip(obs["time_histograms"], obs["hits"], strict=True):
                assert len(hist) == 98 and sum(hist) == 512 and sum(hist[:49]) == hits
    assert len(receipt["results"]) == 4
    a, b = receipt["isolated_contact"]
    assert a["negative_hits"] == 0 and b["trials"] == a["trials"] == 8192
    assert (
        lower(8192, b["negative_hits"], 0.5) > 0.01 / 4
        and lower(8192, 8192 - b["negative_hits"], 0.5) > 0.01 / 4
    )
    print("Helicity receipt and unique twelve-link material path verified.")


def main():
    radar = json.loads((HERE / "radar.json").read_bytes())
    witnesses = json.loads((HERE / "witnesses.json").read_bytes())
    raw = {}
    with ZipFile(HERE / "native-times.npz") as z:
        for bank, n in enumerate((2048, 4096)):
            for d in (0, 1):
                for c, _ in MATERIAL:
                    for on in (0, 1):
                        k = (bank, d, c, on)
                        name = "b%d_d%d_c%d_s%d" % k
                        raw[k] = read_npy(z, name, n)
                        assert (
                            hashlib.sha256(raw[k]).hexdigest()
                            == radar["raw_sha256"][name]
                        )
    check_decoder(raw, radar)
    private_signal_gate(radar)
    compare_pulses(raw, witnesses)
    check_helicity()
    print(
        "All 73,728 histories, 90 decoder settings and 432 count constraints verified."
    )


if __name__ == "__main__":
    main()
