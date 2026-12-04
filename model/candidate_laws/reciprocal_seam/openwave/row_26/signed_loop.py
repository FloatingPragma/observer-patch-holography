"""Distinguish a signed GEM timing channel from passive electric reciprocity."""
import argparse
from contextlib import ExitStack
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ..row_29.layer2_receiver.native_line import choose_layout, MANIFEST, RELEASE, RUN
from ..row_29.spatial_carrier import prepare_wave, source
from ..row_29.finite_pulse import STEP, sides
from ..receipts import matches
from ..row_30.collective_response import HERE as WORK_CHART

HERE = Path(__file__).resolve().parent
DEFAULT = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam") / RELEASE / "observations"
WINDOW = 8


def require(yes, error):
    if not yes:
        raise ValueError(error)


def check_mount(archive, wire_sha):
    raw = (WORK_CHART/"collective-wiring.json").read_bytes()
    require(sha256(raw).hexdigest() == wire_sha,"Different wiring")
    base = archive/RUN
    manifest = json.loads((base/"manifest.json").read_bytes())
    widths = {"keys.u64":8,"rows.u8":48,"core-mask.u8":1,"neighbors.u32":12,
              "reverse.u8":3,"ports.u8":3,"electric.i8":8}
    deposit = b""
    with ExitStack() as stack:
        reads = {}
        for name,w in widths.items():
            path = base/"material"/name
            require(path.stat().st_size == manifest["files"][f"{RUN}/material/{name}"]["bytes"],
                    "Changed mounted array extent")
            reads[name] = stack.enter_context(path.open("rb"))

        def value(name, idx):
            f,w = reads[name],widths[name]
            f.seek(idx*w)
            excerpt = f.read(w)
            require(len(excerpt) == w,"Short mounted read")
            return excerpt

        def integer(raw):
            return int.from_bytes(raw,"little")

        for seam in json.loads(raw)["edges"]:
            for i,j,x,y in ((0,1,"a","b"),(1,0,"b","a")):
                idx, other = seam["archiveRows"][i],seam["archiveRows"][j]
                s, rev = seam["slot_"+x],seam["slot_"+y]
                used = {k:value(k,idx) for k in widths}
                row = used["rows.u8"]
                require(integer(used["keys.u64"]) == seam[x] and used["core-mask.u8"][0] == 1
                        and row[47] == 1 and used["reverse.u8"][s] == rev
                        and used["ports.u8"][s] == seam["port_"+x]
                        and integer(used["neighbors.u32"][4*s:4*s+4]) == other
                        and row[4+s] == seam["receipts"][i] and (row[7]>>s)&1
                        and integer(row[8+2*s:10+2*s]) == seam["rank"],
                        "Mounted reciprocal read differs from the registered circuit")
                flux = int.from_bytes(used["electric.i8"][s:s+1],"little",signed=True)
                require(flux == seam["outward"] * (1 if i == 0 else -1), "Changed archive flux")
                deposit += b"".join(used.values())
    return sha256(deposit).hexdigest()


def arm(chart, keys, parked, stocks, routes, current, launcher):
    # Bias writes opposite centre currents while restoring every stock. The
    # later outer-face probe has the same sign and strength in both bias arms.
    field = prepare_wave(chart, parked, stocks, routes, {keys[1]:current})
    rim = [tuple(sides(chart.faces[f])) for f in keys]
    prepared = [sum(field.read(*e) for e in r) for r in rim]
    if launcher is not None:
        before = [field.read(*e) for e in rim[launcher]]
        field = prepare_wave(chart, field, stocks, routes, {keys[launcher]:1})
        require([field.read(*e)-x for e,x in zip(rim[launcher],before,strict=True)] == [3]*6,
                "Probe launch mismatch")
    curls, magnetic = [], []
    b = (Q(0),)*3
    for _ in range(WINDOW):
        read = tuple(sum(field.read(*e) for e in r) for r in rim)
        b = tuple(v-STEP*x for v,x in zip(b,read,strict=True))
        field.step(STEP)
        require(b == tuple(field._magnetic[chart.faces[k]] for k in keys), "Observer read differs")
        curls.append(read)
        magnetic.append(b)
    require(field.divergence() == parked.divergence(), "Free probe changed stock charge")
    return {"before_probe_curl":prepared, "read_curl":curls, "magnetic":magnetic}


def first(xs):
    return next((i for i,x in enumerate(xs,1) if x), None)


def compare(rows):
    # Current odd and orientation odd. Constant delays at either head, as
    # well as a current-only offset in the two appointments, cancel here.
    return (first(rows[1,0])-first(rows[1,2]))-(first(rows[-1,0])-first(rows[-1,2]))


def run(archive):
    chart, keys, _, _, wire = choose_layout(archive)
    mounted = check_mount(archive, wire)
    park, stocks, routes, _ = source(chart)
    backing = {}
    traces = {}
    for current in (-1,0,1):
        blank = arm(chart,keys,park,stocks,routes,current,None)
        backing[current] = blank
        for launch in (0,2):
            other = 2-launch
            shot = arm(chart,keys,park,stocks,routes,current,launch)
            traces[current,launch] = [r[other]-b[other] for r,b in zip(shot["magnetic"],blank["magnetic"],strict=True)]
    # A second derivation using only the registered signed incidence and
    # the impulse's first two exact kicks. This predicts the held reverse.
    a = (Q(0),)*3
    b = (Q(-6),Q(1),Q(0))
    predicted = []
    for _ in range(WINDOW):
        predicted.append(b[2])
        a,b = b,(Q(4,3)*b[0]+b[1]/9-a[0], Q(4,3)*b[1]+(b[0]+b[2])/9-a[1],
                Q(4,3)*b[2]+b[1]/9-a[2])
    require(all(xs == predicted for xs in traces.values()) and first(predicted) == 2,
            "There is an unresolved current or orientation contrast")
    require(compare(traces) == 0, "Signed closure changed")

    delay = lambda line,dt: [Q(0)]*dt + line
    static_latency = {k:delay(v, 1 if k[1]==0 else 0) for k,v in traces.items()}
    injected_odd = {k:delay(v, int(k in ((1,0),(-1,2)))) for k,v in traces.items()}
    require(compare(static_latency) == 0 and compare(injected_odd) == 2,
            "The timing detector fails a known null or positive control")
    curl = [backing[s]["before_probe_curl"][1] for s in (-1,0,1)]
    require(curl[1]-curl[0] == curl[2]-curl[1] == 18, "Bias reversal was not itself resolved")
    return {"release":RELEASE,"run":RUN,"manifest_sha256":MANIFEST,"wiring_sha256":wire,
            "mounted_reciprocal_extract_sha256":mounted,
            "face_owners":[chart.faces[k] for k in keys],"source_centre_curl_minus_zero_plus":curl,
            "probe_applied_current_thirds_on_each_launcher_rim":3,
            "window":"Eight field updates, not proper duration",
            "arms":[{"source_loop_direction":s,"launcher":p,"receiver":2-p,"first_return":first(xs),
                      "park_subtracted_remote_magnetic":xs} for (s,p),xs in traces.items()],
            "first_ordinary_reciprocal_read":first(predicted),"independent_recurrence":predicted,
            "source_and_orientation_odd_difference_appointments":compare(traces),
            "instrument_controls":{"fixed_head_delay":compare(static_latency),"known_direction_reversing_delay":compare(injected_odd)}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive",type=Path,default=DEFAULT)
    cli.add_argument("--verify",action="store_true")
    args = cli.parse_args()
    report = json.loads(json.dumps(run(args.archive),default=str))
    if args.verify:
        require(matches(HERE/"signed-loop.json",report),"Signed loop replay changed")
        print("Verified both directions, both signed writes, electric reciprocity and known timing controls.")
    else:
        print(json.dumps(report,indent=2))
