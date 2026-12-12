"""Address registration and the information in sharp holder reports."""
import argparse
import gzip
import json
import sqlite3
import sys
from cmath import exp, pi
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ID = 79044096602096
PIN = "20fc83013bc60aa78974d2a1b781f503bd2054a861594825382ec77b79d9ad49"


def profiles(data, t):
    folder = data / "profiles"
    raw = (folder / (t["run"] + ".json")).read_bytes()
    assert sha256(raw).hexdigest() == PIN
    p = json.loads(raw)
    assert p["native_manifest_sha256"] == t["manifest_sha256"]
    raw = gzip.decompress((folder / p["index"]["file"]).read_bytes())
    assert sha256(raw).hexdigest() == p["index"]["sha256"]

    def integers():
        value, shift = 0, 0
        for b in raw:
            value += (b & 127) << shift
            if b < 128:
                yield value
                value, shift = 0, 0
            else:
                shift += 7

    counts = [0] * len(p["groups"])
    group = None
    cid = 7904 * 10**10
    matches = []
    it = integers()
    for delta, n in zip(it, it, strict=True):
        assert delta > 0
        cid += delta
        counts[n] += 1
        if cid == ID:
            group = n
        if n == group:
            matches.append(cid)
    assert counts == [g["count"] for g in p["groups"]]
    g = p["groups"][group]
    assert g["first_id"] == ID and len(matches) == g["count"]
    return p, g, matches


def signed_check(root, archive, t, links, delivery, group):
    sys.path.insert(0, str(root / "science/electric_catalogue"))
    from profiles import source, checked_bytes, FIELDS
    folder, cat = source(archive, t["run"])
    assert cat["source_hashes"]["registry_sha256"] == t["manifest_sha256"]
    part, = [q for q in cat["parts"] if q["first"] <= ID <= q["last"]]
    packed = checked_bytes((folder / part["file"]).read_bytes(), part["compressed_sha256"], part["file"])
    with sqlite3.connect(":memory:") as db:
        db.deserialize(checked_bytes(gzip.decompress(packed), part["sha256"], part["file"]))
        db.row_factory = sqlite3.Row
        def rows(table):
            return list(db.execute("select * from "+table+" where component_id=?", (ID,)))
        footprint, = rows("footprints")
        assert all(footprint[k] == group[k] for k in FIELDS)
        ds, = rows("deliveries")
        for role in ("source", "partner", "receiver"):
            assert ds[role+"_offset"] == delivery[role]
        assert all(ds[k] == v for k, v in delivery.items() if k not in ("source", "partner", "receiver"))
        face = {r["face_id"]: r for r in rows("faces")}
        for name in ("A", "B"):
            f = t[name]
            assert face[f["id"]]["electric_circulation_thirds"] == sum(c["archive_thirds"] for c in f["contacts"])
        seams = rows("seams")
        assert len(seams) == len(links)
        for x in links:
            r, = [s for s in seams if s["formation_rank"] == x["rank"]]
            for i, a in enumerate(x["ends"]):
                k = "first" if a == r["first_offset"] else "second"
                for field, key in (("offset", "ends"), ("mouth", "ports"), ("slot", "slots"),
                                   ("primary_flux_thirds", "outward"), ("initial_charge_thirds", "initial"),
                                   ("settled_charge_thirds", "settled")):
                    assert r[k+"_"+field] == x[key][i]
    print("Verified signed catalogue, acquisition manifest and", part["file"], file=sys.stderr)


def audit(args):
    echo = args.echo / "tours.json"
    t = json.loads(echo.read_bytes())
    data = args.collider / "docs/LSS/data"
    p, g, match = profiles(data, t)
    hashes = {}
    def read(kind):
        file = data / "excitations" / (t["run"]+"-"+kind+".json")
        raw = file.read_bytes()
        hashes[file.name] = sha256(raw).hexdigest()
        doc = json.loads(raw)
        assert doc["component_id"] == ID
        assert doc.get("native_manifest_sha256", doc.get("run_manifest_sha256")) == t["manifest_sha256"]
        return doc
    phase = read("triple-phase")
    assert phase["catalogue_sha256"] == p["catalogue_sha256"]
    births = phase["archive"]
    old = read("two-face-field")["chart"]
    new = read("field-response-panel")["chart"]
    owners = {r["offset"]: r for r in old["owners"]}
    panel = {r["offset"]: r for r in new["owners"]}
    assert set(owners) == set(t["owners"])
    by_row = {r["row"]: r["offset"] for r in owners.values()}
    assert [by_row[j] for j in t["indices"]] == t["owners"]
    for name, ring in zip(("A", "B"), old["oriented_faces"], strict=True):
        face = t[name]
        assert face["owners"] == [by_row[j] for j, _ in ring]
        for (j, s), c in zip(ring, face["contacts"], strict=True):
            a, b = [t["owners"][i] for i in c["edge"]]
            assert a == by_row[j] and s == c["slots"][0]
            for u, v, slot, back, port, sign in ((a,b,*c["slots"],c["ports"][0],1),
                                                 (b,a,*c["slots"][::-1],c["ports"][1],-1)):
                r = owners[u]
                assert by_row[r["neighbors"][slot]] == v and r["reverse_slots"][slot] == back
                assert panel[u]["material_ports"][slot] == port and r["book_ranks"][slot] == c["rank"]
                assert r["primary_thirds"][slot] == panel[u]["primary_thirds"][slot] == sign*c["archive_thirds"]
    base = int(t["address_base"])
    strict = {(int(a)-base, int(b)-base): r for (a,b), r in zip(
        births["oriented_seams"], births["sharp_receipts"], strict=True)}
    d, = births["third_receipts"]
    delivery = {k: int(v)-base if k in ("source", "partner", "receiver") else v for k,v in d.items()}
    assert delivery["source"] == t["holders"][0] and delivery["receiver"] == t["archive_lower_receiver"]
    assert delivery["active_axis"] == "Z" and delivery["corrected_active"] == 0
    links = []
    edges, marked, signed = set(), set(), set()
    for c in t["A"]["contacts"][::2]:
        i,j = c["edge"]
        a,b = [t["owners"][k] for k in (i,j)]
        row = strict[a,b]
        assert row["formation_rank"] == c["rank"] and row["primary_flux_thirds"] == c["archive_thirds"]
        start, end = [[owners[u][stage+"_charge_thirds"] for u in (a,b)] for stage in ("initial","settled")]
        fields = [v-u for u,v in zip(start,end)]
        assert fields == [row["primary_flux_thirds"],row["reverse_primary_flux_thirds"]]
        links.append(dict(ends=[a,b], rank=c["rank"], slots=c["slots"], ports=c["ports"],
                          initial=start, settled=end, outward=fields))
        edges.add(frozenset((i,j)))
        if fields[0]:
            marked.add(frozenset((i,j)))
            signed.add((i,j) if fields[0]>0 else (j,i))
    squares = sum(x["outward"][0]**2 for x in links)
    assert squares == 9*g["moving_primary_seams"]
    # Forget IDs, ports, ranks and bookings before testing the directed landmark.
    keep = [0]*4
    for a in range(6):
        for step in (-1,1):
            perm = [(a+step*j)%6 for j in range(6)]
            tests = (True, {frozenset(perm[i] for i in edge) for edge in edges} == edges,
                     {frozenset(perm[i] for i in edge) for edge in marked} == marked,
                     {(perm[i],perm[j]) for i,j in signed} == signed)
            for j in range(4):
                keep[j] += all(tests[:j+1])
    assert keep == [12,6,2,1]
    # One sharp holder per column. Replay the two cycles on the complete charge and field words.
    cols = t["checks"]["charged"]
    assert [t["owners"][c["holder"]] for c in cols] == t["holders"]
    assert all(c["arrivals"] == [(c["holder"]+2*l)%6 for l in (1,2,3)] for c in cols)
    assert [c["after_cycle_and_delivery"]["stocks"].index(5) for c in cols] == [3,5,1]
    # Born probabilities for supplied idle/cycle comparisons; no extra pulse in the archive.
    quadratures = []
    for k in range(3):
        v = [exp(-2j*pi*k*j/3)/3**0.5 for j in range(3)]
        assert all(abs(abs(z)**2-1/3)<1e-14 for z in v)
        overlap = sum(z.conjugate()*v[j-1] for j,z in enumerate(v))
        quadratures.append([round((1+value)/2,12) for value in (overlap.real, overlap.imag)])
    assert len({tuple(q) for q in quadratures}) == 3
    if args.archive:
        signed_check(args.collider, args.archive, t, links, delivery, g)
    return dict(release=t["release"], run=t["run"], address_base=t["address_base"],
                manifest_sha256=t["manifest_sha256"], catalogue_sha256=p["catalogue_sha256"],
                profile_sha256=PIN, index_sha256=p["index"]["sha256"], collider_sha256=hashes,
                tours_sha256=sha256(echo.read_bytes()).hexdigest(), component_id=ID, group=g,
                identical_group_ids=match, strict_energy_field_units=squares/18, strict_seams=links,
                separate_booking=delivery, face_circulation_thirds={str(t[name]["id"]):sum(
                    r["archive_thirds"] for r in t[name]["contacts"]) for name in ("A","B")},
                remaining_registrations=dict(hexagon=keep[0], strict=keep[1], moving=keep[2], signed=keep[3]),
                sharp_holder_probabilities_by_tag=[["1/3"]*3 for _ in range(3)],
                supplied_idle_cycle_bright_real_imag=quadratures)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--echo", type=Path, default=HERE.parent)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(audit(args), indent=2)+"\n"
    if args.verify:
        assert (HERE/"landmarks.json").read_text() == output
        print("Echo addresses, profile, orientation and sharp holder comparison verified")
    else:
        print(output, end="")
