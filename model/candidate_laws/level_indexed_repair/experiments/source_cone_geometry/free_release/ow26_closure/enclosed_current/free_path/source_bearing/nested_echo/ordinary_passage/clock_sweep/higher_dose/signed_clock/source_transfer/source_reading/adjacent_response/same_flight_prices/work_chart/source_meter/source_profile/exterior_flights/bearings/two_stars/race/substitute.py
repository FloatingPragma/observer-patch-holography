"""Replace the launch while keeping the first response at 52 available."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "blind.py"))
R = P["R"]
F = R["F"]
RAW = decompress((HERE / "books.json.gz").read_bytes())
assert sha256(RAW).hexdigest() == R["DIGEST"]
PRIOR = json.loads(RAW)


def capture():
    import numpy as np
    Q = run_path(str(HERE / "acquire.py"))
    lab = Q["S"]
    trains = lab["P"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    readings = {False: {}, True: {}}
    peers = [Q["peer_openings"](h, 7) for h in (18, 52)]
    for ordinary, *twins in zip(lab["sources"](), *peers, strict=True):
        mesh, rev, label, source, _ = ordinary
        copies = [(np.arange(mesh.sink+1), source)]
        for idx, reverse, key, bank in twins:
            assert (reverse, key) == (rev, label)
            copies.append((idx, bank))
        trained = Q["fork"](copies, [7, 20]*20)
        for i, shot in enumerate(trains[label]["train"]["shots"][:40]):
            assert Q["release"](trained, (7, 20)[i%2], rev) == shot["books"]
        Q["compare"](trained)
        panel = {}
        for u in (33, 52):
            for emitter in (7, 33):
                grants = (u, emitter, 20)
                runs = Q["fork"](trained, grants)
                words = [Q["release"](runs, x, rev) for x in grants]
                Q["compare"](runs)
                b = runs[0][1]
                reports = {str(h): bank.front[0, trained[0][1].credit[h]:b.credit[h]].tolist()
                           for h, (_, bank) in zip((18, 52), runs[1:], strict=True)}
                panel[f"{u}/{emitter}"] = dict(words=words, reports=reports,
                                                observer=list(b.journal(52)))
        readings[rev][label] = panel
        print(label, rev, "checked payments", flush=True)
    assert readings[False] == readings[True]
    return json.dumps(readings[False], sort_keys=True, separators=(",", ":")).encode()


def identify(response, mark):
    # Only the response at 52 and the locally carried report, on this panel.
    assert mark in (137, 140)
    if mark == 137:
        return 9, 139
    return P["two_doors"](response)[:2]


def check(data):
    old = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    assert old.keys() == data.keys()
    for label, panel in data.items():
        roster = {int(k): v for k, v in old[label]["roster"].items()}
        for u in (33, 52):
            prior = PRIOR[label][f"21-{u}-1"]
            control = panel[f"{u}/7"]
            assert control["words"] == prior["words"]
            assert control["reports"]["18"] == R["stamps"](prior, "18/7", 18)
            assert control["observer"] == R["journal"](prior, 52)
            first = []
            for emitter in (7, 33):
                row = panel[f"{u}/{emitter}"]
                assert row["words"][0] == control["words"][0]
                paths = [F["R"]["route"](v, tape, roster, old[label]["sink"])[0]
                         for v, tape in zip((u, emitter, 20), row["words"], strict=True)]
                assert not set(paths[0][1:]) & {18, 52}
                j = paths[1].index(52)
                assert paths[1][j-1] == 33
                book = row["observer"]
                k, = [i for i, e in enumerate(book) if e["kind"] == "credit" and R["tick"](e) == 66]
                first.append(book[:k+2])
                assert tick_and_door(book[k+1]) == (66, 7 if u == 33 else 0)
                assert j < paths[1].index(18)
                witness = row["reports"]["52"][0]
                observed = (R["entry"](paths[1])[0], row["reports"]["18"][0])
                assert witness == (140 if emitter == 7 else 137)
                assert observed == identify(first[-1], witness)
                assert (observed == P["two_doors"](first[-1])[:2]) == (emitter == 7)
                if emitter == 33:
                    assert 7 not in paths[1][:paths[1].index(18)]
                    assert observed == (9, 139)
                    if u == 33:
                        assert paths[1][:5] == [33, 52, 33, 16, 33]
                print(label, u, emitter, "report at 52", witness, "reading at 18", observed)
            assert first[0] == first[1]


def tick_and_door(event):
    assert event["kind"] == "debit"
    return R["tick"](event), event["gateway"]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--native"]):
        raise SystemExit("Enable assertions. Use --native to repeat the archive.")
    path = HERE / "substitute.json.gz"
    if sys.argv[1:]:
        raw = capture()
        if sys.argv[1:] == ["--record"]:
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
    data = decompress(path.read_bytes())
    assert sha256(data).hexdigest() == "0e606f907a95ec9e771a48d6ef013f69643024972c0596ee0077bf477a0c507c"
    check(json.loads(data))
