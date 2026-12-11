"""Route the rank-49 neutral companion through the charged stock's parking reader."""

import argparse
from fractions import Fraction as F
import json
from hashlib import sha256
from math import asin, atan2, cos, log, sin, sqrt
from pathlib import Path
import subprocess

import numpy as np

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from . import parking


HERE = Path(__file__).resolve().parent
PORT = parking.PORT
CLOCK_COPIES = 400_000_000
SEED = 490215
HELD = F(2, 5)
AXES = ("x", "y")


def route(data):
    sites, edges = data["sites"], list(map(tuple, data["edges"]))
    initial = data["connector"]["home"]
    stocks = dict(zip(sites, initial["stocks"], strict=True))
    field = ElectricField(edges, dict(zip(edges, map(F, initial["field"]), strict=True)))
    target, reference = data["target_ring"], data["reference_ring"]
    t, r, r1, r2 = target[0], *reference[:3]

    def capture():
        return dict(stocks=[stocks[a] for a in sites], field=[str(field.read(*edge)) for edge in edges])

    def move(a, b):
        before = [stocks[a], stocks[b]]
        prior = field.read(a, b)
        term = swap_term(*before, prior)
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
        assert field.read(b, a) == -term.flux
        assert field.divergence() == {a: CHARGE_THIRDS[s] for a, s in stocks.items()}
        return dict(owners=[a, b], before=before, after=[term.left, term.right],
                    amplitude_halves=2*term.amplitude, outward_thirds=[str(prior), str(term.flux)],
                    field_work_c4=str((term.flux**2-prior**2)/36))

    assert (stocks[t], stocks[r], stocks[r1], stocks[r2]) == (5, 0, 4, 0)
    setup = [move(a, b) for a, b in ((r1, r), (t, r), (r, r1), (r1, r2))]
    assert [stocks[a] for a in target] == [4] + [0]*9
    assert (stocks[r], stocks[r1], stocks[r2]) == (0, 0, 5)
    home = capture()
    outward = move(t, r)
    reserve = capture()
    inward = move(r, t)
    assert capture() == home and home["field"] == reserve["field"]
    circuit = [move(a, b) for a, b in zip(target, target[1:]+target[:1], strict=True)]
    assert capture() == home
    assert all(m["outward_thirds"] == ["0", "0"] and m["before"] == [4, 0] for m in circuit)
    return dict(setup=setup, home=home, outward=outward, reserve=reserve, inward=inward,
                complete_circuit=circuit, lower_spectator=r2,
                setup_field_work_c4=str(sum(F(m["field_work_c4"]) for m in setup)),
                max_gauss_residual_thirds=0)


# The optional replay submits the same route to the pinned Collider's material
# columns and field instrument, checking the complete words at each endpoint.
COLLIDER_REPLAY = """
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
const {data, routed} = JSON.parse(readFileSync(0,'utf8'));
const root = resolve(process.argv[1],'docs/LSS');
const binary = readFileSync(resolve(root,'engine/lss.wasm'));
const reader = resolve(root,'electric-field.js');
const digest = x => createHash('sha256').update(x).digest('hex');
assert.equal(digest(binary),data.wasm_sha256);
assert.equal(digest(readFileSync(reader,'utf8').replaceAll('\\r\\n','\\n')),data.reader_sha256);
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField,rational,showFraction} = await import(pathToFileURL(reader).href);
const initial = data.connector.home;
const nums = x => rational(...x.split('/').map(BigInt));
const field = new ElectricField(data.edges,[],data.edges.map(([a,b],i)=>[a,b,nums(initial.field[i])]));
const stocks = new Map(data.sites.map((a,i)=>[BigInt(a),initial.stocks[i]]));
const check = word => {
  assert.deepEqual(data.sites.map(a=>stocks.get(BigInt(a))),word.stocks);
  assert.deepEqual(data.edges.map(([a,b])=>showFraction(field.read(a,b))),word.field);
};
function move(m) {
  const [a,b] = m.owners;
  const rec = field.compare(kernel,'exchange',stocks,a,b,0);
  assert.deepEqual(rec.before,m.before);
  assert.deepEqual([rec.term.left,rec.term.right],m.after);
  assert.equal(rec.term.amplitudeHalves,m.amplitude_halves);
  assert.deepEqual([rec.prior,rec.outward].map(showFraction),m.outward_thirds);
  assert.deepEqual(rec.peer,rational(-rec.outward.n,rec.outward.d));
  for (const [site, stock] of stocks)
    assert.deepEqual(field.enclosed([site]),rational(kernel.electric_charge_thirds(stock)));
}
routed.setup.forEach(move); check(routed.home);
move(routed.outward); check(routed.reserve);
move(routed.inward); check(routed.home);
routed.complete_circuit.forEach(move); check(routed.home);
"""


def neutral_row(t, gain, alternating=False):
    # The uniform vector is +1 on every exchange. The alternating vector
    # gains two odd-projector units on the ten-cycle. Both have two load contacts.
    energy = 2*gain + 2*int(alternating)
    phase = energy*float(t)
    def outcomes(mean):
        plus = round(PORT*(1+mean)/2)
        return [plus, PORT-plus, 0]
    return dict(dwell=str(t), x=outcomes(cos(phase)), y=outcomes(-sin(phase)))


def draw_rows(laws, rng):
    return [dict(dwell=row["dwell"], **{
        axis: rng.multinomial(PORT, np.array(row[axis])/PORT).tolist() for axis in AXES
    }) for row in laws]


def field_band(rows, box):
    # For |field work| <= 1 on the shared nominal clock, t <= 2 fixes the turn.
    low, high = -1., 1.
    for row in rows:
        t = float(F(row["dwell"]))
        x, y = [parking.pointer(row, axis) for axis in AXES]
        length = (x*x+y*y)**.5
        radius = sqrt(2)*box
        if abs(length-1) > radius or length <= radius:
            raise ValueError("Held field data disagree with a single sharp-field fringe")
        theta, angle = -atan2(y, x), asin(radius/length)
        low, high = max(low, (theta-angle)/t), min(high, (theta+angle)/t)
    if low > high:
        raise ValueError("No constant field work agrees with both local exposures")
    return low, high


def held_bounds(line, ground_weight):
    centre, radius = (line[0]+line[1])*float(HELD)/2, (line[1]-line[0])*float(HELD)/2
    return {axis: parking.endpoints(max(-1., ground_weight*(mean-radius)-(1-ground_weight)),
                                    min(1., ground_weight*(mean+radius)+(1-ground_weight)))
            for axis, mean in zip(AXES, (cos(centre), -sin(centre)), strict=True)}


def calibrated(nominal, clock):
    return parking.endpoints(min(v/c for c in clock for v in nominal),
                             max(v/c for c in clock for v in nominal))


def measurement(source, gain):
    neutral = [neutral_row(t, gain) for t in (*parking.DWELLS, HELD)]
    charged = source["processed"]["c4"]
    banks = [np.random.Generator(np.random.PCG64(s)) for s in np.random.SeedSequence(SEED).spawn(5)]
    observations = {"charged": draw_rows([*charged["local_hands"], charged["held"]], banks[0]),
                    "neutral": draw_rows(neutral, banks[1])}
    fields = {}
    for bank, tag in zip(banks[2:4], ("charged", "neutral"), strict=True):
        laws = []
        for field in source["sharp_field_calibration"]["c4"]:
            if tag == "neutral":
                laws.append(neutral_row(F(field["dwell"]), 0))
            else:
                bins = {axis: [field[axis+"_plus"], PORT-field[axis+"_plus"], 0] for axis in AXES}
                laws.append(dict(dwell=str(field["dwell"]), **bins))
        fields[tag] = draw_rows(laws, bank)
    dimer = int(banks[4].binomial(CLOCK_COPIES, source["clock_transfer_numerator"]/PORT))
    # Simultaneously cover 64 Ramsey signs (including held signs), eight field
    # signs, and one independent Bernoulli clock. The numerical allowance
    # includes rounded input laws and the propagated charged frame defect.
    signs = sum(2*len(rows) for rows in (*observations.values(), *fields.values()))
    assert signs == 72
    box = sqrt(2*log(2*signs/.008)/PORT) + 1e-6
    clock_box = sqrt(log(2/.002)/(2*CLOCK_COPIES)) + .5/PORT
    clock = [2*asin(sqrt(dimer/CLOCK_COPIES+s*clock_box)) for s in (-1, 1)]
    lines, field, held = {}, {}, {}
    for tag in observations:
        rows = observations[tag]
        lines[tag] = parking.infer_line(rows[:-1], box)
        field[tag] = field_band(fields[tag], box)
        held[tag] = held_bounds(lines[tag], .58 if tag == "charged" else 1.)
    # Subtract both independently read field terms on the same clock before
    # division. A single uncertain time calibration governs all four rates.
    c, u = lines["charged"], lines["neutral"]
    fc, fu = field["charged"], field["neutral"]
    residual = (c[0]-u[1]-fc[1]+fu[0], c[1]-u[0]-fc[0]+fu[1])
    return dict(neutral_probability_tickets=neutral, denominator=PORT,
                confidence=dict(family_coverage_lower=.99, signed_means=signs, signed_range=[-1, 1],
                                method="Two-sided Hoeffding, union bound", signs_failure=.008,
                                clock_failure=.002, signed_total_error_upper=round(box+1e-10, 10),
                                clock_probability_error_upper=round(clock_box+1e-10, 10),
                                signed_numeric_allowance=1e-6),
                sampling=dict(source="Independent simulated multinomial copies of rounded ternary laws",
                              rng="NumPy PCG64, SeedSequence.spawn(5)", seed=SEED,
                              streams=["charged", "neutral", "charged_field", "neutral_field", "dimer"],
                              order="Within each setting X precedes Y; the non-dyadic holdout is last",
                              counts_order=["plus", "minus", "outside"], copies_per_axis=PORT,
                              dimer_copies=CLOCK_COPIES),
                counts=observations, field_counts=fields, dimer_transfer_count=dimer,
                calibrated_time_per_sixteen_bookings=parking.endpoints(*clock),
                raw_lines={tag: calibrated(line, clock) for tag, line in lines.items()},
                measured_connector_work={tag: calibrated(band, clock) for tag, band in field.items()},
                held_signed_mean_forecasts=held, charged_minus_neutral=calibrated(residual, clock))


RECOIL_SHOTS = 2**24
RECOIL_TICKETS = 10**12
RECOIL_SEED = 490216


def bond_tickets(tag, n, ground, signed_bin):
    """Joint address and sign when a fair choice activates one of two matchings."""
    sites = n % 10
    state = ground * np.exp(2j*np.pi*signed_bin*sites/10)
    if tag == "neutral":
        left, right, starts = state, np.roll(state, -1), sites
    else:
        # Keep the physical crossing between r=9 and r=0 on the next winding.
        left, right = np.r_[0., state], np.r_[state, 0.]
        starts = np.arange(n[0]-1, n[-1]+1) % 10
    joint = []
    for r in range(10):
        a, b = left[starts==r], right[starts==r]
        # An imaginary dressed-bond bra makes the forward plane wave positive.
        # Each squared amplitude has 1/2 for the matching and 1/2 for the bra.
        joint.extend(float(np.vdot(a-1j*sign*b, a-1j*sign*b).real)/4 for sign in (1, -1))
    tickets = np.rint(np.array(joint)*RECOIL_TICKETS).astype(np.int64)
    tickets[tickets.argmax()] += RECOIL_TICKETS-int(tickets.sum())
    assert min(tickets) >= 0
    return tickets


def recoil_comparison():
    from . import inertia

    n, energies, g, odd = inertia.modes(field_gain=.5)
    inertia.certify_modes(n, energies, g, odd, F(1,2))
    sources = {"charged": (n, g), "neutral": (np.arange(10), np.ones(10)/sqrt(10))}
    streams = iter(np.random.SeedSequence(RECOIL_SEED).spawn(8))
    # Eight independently measured signs, with score -1 or +1. This bound
    # covers the rounded port tickets and the certified ground-vector error.
    error = sqrt(2*log(2*8/.01)/RECOIL_SHOTS) + 1e-8
    counts, speed, forecasts = {}, {}, {}
    for tag, (positions, ground) in sources.items():
        counts[tag] = []
        speed[tag] = {}
        for k in (1, 2):
            signed_means = []
            for sign in (1, -1):
                tickets = bond_tickets(tag, positions, ground, sign*k)
                rng = np.random.Generator(np.random.PCG64(next(streams)))
                pairs = rng.multinomial(RECOIL_SHOTS, tickets/RECOIL_TICKETS).reshape(10, 2)
                mean = int(pairs[:,0].sum()-pairs[:,1].sum())/RECOIL_SHOTS
                signed_means.append(sign*mean)
                counts[tag].append(dict(signed_bin=sign*k, bond_plus_minus=pairs.tolist(),
                                        signed_current=parking.endpoints(mean-error, mean+error)))
            response = sum(signed_means)/2
            speed[tag][str(k)] = parking.endpoints(response-error, response+error)
        ratio = sin(2*np.pi/5)/sin(np.pi/5)
        forecasts[tag] = parking.endpoints(*(v*ratio for v in speed[tag]["1"]))
    c, u = speed["charged"]["1"], speed["neutral"]["1"]
    assert c[0] > 0 and u[0] > 0
    return dict(c4_field_energy_coefficient_in_thirds="1/36", joint_coverage_lower=.99,
                source="Independent simulated copies conditioned on each partner's ground preparation",
                charged_preparation="Ideal lowest-line filter on same c4 winding release",
                neutral_preparation="Nine uniform-launch rotations on the ten-site cycle",
                plates="Multiply occupied load-one target site r by exp(2 pi i k r/10); outside held",
                gain_premise="Same dressed exchange gain on both target releases and bond meters",
                source_seed=RECOIL_SEED, sampling="PCG64 SeedSequence.spawn(8), charged then neutral, k=1,-1,2,-2",
                copies_per_setting=RECOIL_SHOTS, probability_ticket_denominator=RECOIL_TICKETS,
                signed_means=8, per_mean_total_error_upper=parking.endpoints(0.,error)[1],
                signed_numeric_allowance=1e-8, bin_one_training=True, held_bin=2,
                bond_orientation="Row r compares target_ring[r] to target_ring[(r+1) mod 10]",
                counters=counts, antisymmetric_current=speed, held_speed_magnitude_forecasts=forecasts,
                charged_over_neutral=parking.endpoints(c[0]/u[1], c[1]/u[0]),
                neutral_over_charged=parking.endpoints(u[0]/c[1], u[1]/c[0]),
                calculated_charged_over_neutral=round(float(g[:-1]@g[1:]),10),
                calculated_neutral_over_charged=round(1/float(g[:-1]@g[1:]),10))


def run(collider=None):
    raw = json.loads((HERE / "native.json").read_bytes())
    park = json.loads((HERE / "parking.json").read_bytes())
    assert all(park["source"][k] == raw[k] for k in park["source"])
    routed = route(raw)
    if collider is not None:
        subprocess.run(["node", "--input-type=module", "-e", COLLIDER_REPLAY, str(collider)],
                       input=json.dumps(dict(data=raw, routed=routed)), text=True, check=True)
    gain = park["processed"]["c4"]["load_contrast"]
    assert gain == 8
    # An exchange on the adjacent pair retains 1/(10-j) of the entering
    # probability at j. Inverse the nine rotations before reading the port.
    target = raw["target_ring"]
    pulses = [dict(owners=target[j:j+2], retained_probability=str(F(1, 10-j)))
              for j in range(len(target)-1)]
    source = dict(park["source"], reader_sha256=raw["reader_sha256"],
                  native_sha256=sha256((HERE/"native.json").read_text(encoding="utf-8").encode()).hexdigest())
    return dict(source=source, launch_owner=target[0], reserve_owner=raw["reference_ring"][0],
                route=routed, load_contrast_gain=gain, uniform_preparation=pulses,
                split_convention="Positive real amplitude at both sites; undo all nine pulses in reverse",
                target_ring=target, reference_ring=raw["reference_ring"],
                sites=raw["sites"], edges=raw["edges"],
                birth_owners=raw["birth"]["owners"], birth_rank=raw["birth"]["service_rank"],
                neutral_exact_raw_line=2*gain, alternate_phase_line=2*gain+2,
                alternating_control=neutral_row(F(1), gain, True), observed=measurement(park, gain),
                recoil=recoil_comparison())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, help="Replay every full exchange on the pinned Collider")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = HERE/"companion.json"
    result = run(args.collider)
    if args.write:
        receipt.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")
    elif result != json.loads(receipt.read_bytes()):
        raise SystemExit("Companion route, clock or detector readings differ from receipt")
    else:
        print("Verified the same-birth companion route and the clock-calibrated stationary line difference.")
