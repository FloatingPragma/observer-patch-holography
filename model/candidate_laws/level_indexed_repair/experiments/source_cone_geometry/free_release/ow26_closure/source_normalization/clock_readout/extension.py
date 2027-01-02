"""Continue the same bounded source comparison to W's 52nd launch."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TARGET = HERE / "later.json.gz"


def extend(width):
    survey = run_path(str(HERE / "acquire.py"))["capture"](width, launches=52)
    survey = json.loads(json.dumps(survey))
    old = json.loads(decompress((HERE / "sealed.json.gz").read_bytes()))
    assert survey["visitor"] == old["visitor"]
    roster = survey["roster"]
    for u, v in old["roster"].items():
        assert roster.pop(u) == v
    cases = {}
    assert survey["cases"].keys() == old["cases"].keys()
    for key, observed in survey["cases"].items():
        before = old["cases"][key]
        assert observed["readings"] == before["readings"]
        assert observed["shots"][:17] == before["shots"]
        cases[key] = observed["shots"][17:]
        assert len(cases[key]) == 35
    return {"roster": roster, "cases": cases}


def compare_edge(data):
    # At width ten a border worker has only part of the incoming door list.
    # Compare by actual partner, without assigning a slot to an absent neighbour.
    lab = run_path(str(HERE / "acquire.py"))
    shortened = set()

    def slots(mesh, u):
        k = mesh.names.index(u // 2) * 2 + u % 2
        incoming = [
            2 * mesh.names[i // 2] + int(i) % 2 for i in mesh.priority[k] if i >= 0
        ]
        doors = lab["CHART"](u)
        assert set(incoming) <= set(doors)
        if len(incoming) < 3:
            shortened.add(str(u))
        return dict(doors=doors, incoming=incoming)

    trial = lab["capture"](10, launches=52, read_slots=slots)
    old = json.loads(decompress((HERE / "sealed.json.gz").read_bytes()))
    roster = old["roster"] | data["roster"]
    boundary = {
        u for u in shortened if trial["roster"][u]["incoming"] != roster[u]["incoming"]
    }
    assert sorted(u[-6:] for u in boundary) == ["788118", "788124"]

    def decode(words, people):
        def ticket(x, person):
            tag, slot = divmod(x, 8)
            return (
                tag,
                slot >= 3,
                person["incoming" if slot >= 3 else "doors"][slot % 3],
            )

        return {
            u: [ticket(x, people[u]) for x in bytes.fromhex(w)]
            for u, w in words.items()
        }

    touches = []
    assert trial["cases"].keys() == data["cases"].keys()
    for key, sample in trial["cases"].items():
        ref = old["cases"][key]["shots"] + data["cases"][key]
        for n, (x, y) in enumerate(zip(sample["shots"], ref, strict=True), 1):
            assert decode(x["books"], trial["roster"]) == decode(y["books"], roster)
            assert x["close"] == y["close"]
            if boundary.intersection(x["books"]):
                touches.append(n)
    assert min(touches) == 42
    print("Width 10. All 780 decoded launches and closing records agree.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = extend(14)
    print("Width 14. All original records match.", flush=True)
    assert data == extend(18)
    compare_edge(data)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    print("Both widths, 525 later probes", len(raw), sha256(raw).hexdigest())
    if not TARGET.exists():
        with TARGET.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(TARGET.read_bytes()) == raw
