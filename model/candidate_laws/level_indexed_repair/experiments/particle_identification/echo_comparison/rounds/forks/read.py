"""Verify the clock comparison from the payment books alone."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = (HERE.parents[3] / "source_cone_geometry/free_release/ow26_closure/enclosed_current"
       / "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep"
       / "higher_dose/signed_clock/source_transfer/source_reading/adjacent_response"
       / "same_flight_prices/work_chart/turnaround/interval_clocks"
       / "carried_source/exterior_balance/three_readers")

RECORDS = run_path(str(HERE / "records.py"))
MATH = run_path(str(HERE / "timing.py"))
BLIND = run_path(str(HERE / "blind.py"))
turns = MATH["turns"]
combine = MATH["combine"]
difference = MATH["difference"]
reduce_row = MATH["reduce_row"]
DIGESTS = {
    "original": "d1d79c04e15f5b202ffb66e930d1f27a9013ea4bc8a8a2e6cf69a17b4c432e96",
    "parked": "f5161a1ad2fbb41b2f426a7528f8c24c8162426a080fa938532e6fbe1b27a96e",
    "calibration": "7c5c97bf641da177533ce707c3961773a3af8544dedefa3eb7191bcfba2abecc",
}


def load(name):
    raw = decompress((HERE / f"{name}.json.gz").read_bytes())
    print(name, sha256(raw).hexdigest())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    return json.loads(raw)


def calibration():
    panel = load("calibration")
    assert panel["arm"] == "original" and len(panel["hashes"]) == 32
    assert panel["occurrences"] == 1258
    pairs = set()
    for key, (ticket, books) in panel["runs"].items():
        assert ticket[0] == int(key.split("/")[0]) and ticket[-1] == 2
        pairs.update(RECORDS["meetings"](panel["roster"], books))
    basis = MATH["span"](pairs)
    print("short forks", len(pairs), "rank", len(basis))
    assert len(pairs) == 513 and len(basis) == 468
    return sorted(pairs), basis


def target(basis):
    # Rebuild the old source readings without their proposed timing accounts.
    loops = run_path(str(LAB / "loops.py"))["paths"]()
    route = loops[178]
    a, b, c = [i for i, v in enumerate(route) if v == 69]
    x, y = turns(route[a-1:b+1]), turns(route[b-1:c+1])
    assert not reduce_row(combine((1, x), (-6, y)), basis)
    edges = set()
    for path in loops.values():
        assert path[0] == path[-1] == 46
        edges.update(turns([31]+path))
    offsets = MATH["potential"](basis, edges, y)
    assert len(edges) == 67 and len(offsets) == 24
    assert set(offsets) == set(BLIND["DESTINATIONS"])
    for path in loops.values():
        duration = turns([31]+path)
        assert not reduce_row(combine((6, duration), (1-len(path), y)), basis)
    print("turns", len(edges), "stations", len(offsets))
    return loops, x, y


def hidden(panel, sign):
    results = Counter()
    seen = set()
    all_routes = set()
    counts = Counter()
    for key, (ticket, books) in panel["runs"].items():
        u = int(key.split("/")[0])
        assert ticket[0] == u and ticket[-1] == 2
        calls = list(BLIND["eligible"](panel["roster"], books, u))
        assert calls
        predictions = [(h, a, b, sign(difference(a, b))) for h, (a, b) in calls]
        nodes, positions = RECORDS["records"](panel["roster"], books)
        for h, a, b, call in predictions:
            # At every interior reader the first receipt finances its first issue.
            left = positions[a[-2], h, 1][1]
            right = positions[b[-2], h, 1][1]
            actual = (left > right) - (left < right)
            # Contiguous receipts at an empty home need not be simultaneous.
            # Both tested positions are followed by as many issues as receipts.
            for pos in (left, right):
                incoming, outgoing = nodes[h, pos]
                assert len(incoming) == len(outgoing)
            if actual == 0:
                assert len(nodes[h, left][0]) == 2
            all_routes.add((a, b))
            results[call, actual] += 1
            counts["lower"] += actual < 0
            counts["tie"] += actual == 0
            counts["steps"] += actual == (len(a) > len(b)) - (len(a) < len(b))
            if call is not None:
                seen.add((a, b))

    print("eligible", sum(results.values()), "distinct routes", len(all_routes),
          "distinct covered", len(seen), results, counts)
    return results, len(seen), counts


def main():
    pairs, basis = calibration()
    loops, x, y = target(basis)
    sign = MATH["compass"](basis, y)
    for name, earlier, later, ties, skip_a, skip_b, distinct in (
            ("original", 40, 36, 16, 6, 0, 66), ("parked", 41, 39, 12, 6, 2, 67)):
        panel = load(name)
        assert panel["arm"] == name and len(panel["hashes"]) == 32
        assert panel["preparation"][0][0] == 178 and panel["preparation"][0][-1] == 1
        results, covered, counts = hidden(panel, sign)
        expected = Counter({(-1, -1): earlier, (1, 1): later, (0, 0): ties, (None, -1): skip_a})
        if skip_b:
            expected[None, 1] = skip_b
        assert results == expected and covered == distinct
        assert counts == {"lower": earlier+skip_a, "tie": ties, "steps": sum(results.values())}
    run_path(str(HERE / "receivers.py"))["audit"](pairs, loops, x, y)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Require assertions.")
    main()
