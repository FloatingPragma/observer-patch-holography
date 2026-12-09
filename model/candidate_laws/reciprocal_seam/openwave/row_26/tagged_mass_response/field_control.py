"""Send the same closed-current signal past the four coherently weighed preparations."""

import argparse
from fractions import Fraction as Q
import json

import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_02.energy_exchange.route_field_clocks import STEP, clock_decoder
from . import measure, source_patch


WINDOW = 8
MODES = {"out_and_back": [1,-1]*3, "forward": [1]*6, "reverse": [-1]*6}


def links(face):
    return list(zip(face, face[1:] + face[:1], strict=True))


def next_face(rows, a, b):
    cycle = [a]
    while b != cycle[0]:
        if b in cycle or len(cycle) >= 6 or b not in rows:
            raise ValueError("The camera did not close the registered hexagon")
        cycle.append(b)
        ports = rows[b][4]
        a, b = b, ports[(ports.index(a)+1) % 3]
    if len(cycle) != 6:
        raise ValueError("A face needs six reciprocally enrolled seams")
    for u,v in links(cycle):
        i = rows[u][4].index(v)
        j = rows[u][5][i]
        if (rows[v][4][j] != u or rows[v][5][j] != i or rows[v][8][j] != -rows[u][8][i]
                or rows[u][6][i] >> 4 == 3 or rows[v][6][j] >> 4 == 3):
            raise ValueError("A face seam is inactive or its reciprocal port record disagrees")
    ports = rows[b][4]
    if ports[(ports.index(a)+1) % 3] != cycle[1]:
        raise ValueError("Face orientation did not close")
    return cycle


def tour(word, schedule, edges, faces):
    positions, packed = word
    stocks = {owner: label for label,owner in enumerate(positions,1)}
    field = ElectricField(edges, {(a,b): v for a,b,v in packed}, faces=faces)
    rim = faces[0]
    pointer = 0
    for direction in schedule:
        following = (pointer+direction) % len(rim)
        a, b = rim[pointer], rim[following]
        if stocks.get(a,0) != 5 or stocks.get(b,0) != 0:
            raise ValueError("The original lower charge needs a vacant next stop")
        term = swap_term(5, 0, field.read(a,b))
        if (term.amplitude,term.left,term.right,term.flux-term.prior_flux) != (1,0,5,3):
            raise ArithmeticError("The tagged current differs from the native dressed exchange")
        field.apply_term(a,b,term)
        stocks[a], stocks[b] = 0, 5
        if any(field.enclosed([u]) != CHARGE_THIRDS[stocks.get(u,0)]
               for u in (set(stocks) | {v for edge in edges for v in edge})):
            raise ArithmeticError("A paired current failed the local Gauss reading")
        pointer = following
    if pointer != 0 or any(stocks[u] != label for label,u in enumerate(positions,1)):
        raise ValueError("The tour must return every stock to its original owner")
    final = tuple((a,b,field.read(a,b)) for a,b in edges if field.read(a,b))
    return positions, final


def clock_hand(face, tap):
    """Successive local seam readings and their signed increments on an isolated reference."""
    field = ElectricField(links(face), dict.fromkeys(links(face), 1), faces=[face])
    past = field.read(*tap)
    while True:
        now = field.read(*tap)
        yield now, (now-past)/STEP
        past = now
        field.step(STEP)


def trace(edges, fields, faces, taps, reference_faces, offsets=(0, 0)):
    apparatus = ElectricField(edges, fields, faces=faces)
    hands = [clock_hand(face, tap) for face, tap in zip(reference_faces, taps, strict=True)]
    for hand, lead in zip(hands, offsets, strict=True):
        for _ in range(lead):
            next(hand)
    tapes = [[] for _ in taps]
    for _ in range(WINDOW+1):
        for tape, hand, tap in zip(tapes, hands, taps, strict=True):
            tape.append((next(hand), apparatus.read(*tap)))
        apparatus.step(STEP)
    return tapes


def incidence_trace(edges, fields, faces, taps):
    # Independent linear map on the same oriented chart. Columns are oriented
    # face boundaries in the canonical seam orientation.
    d = sp.zeros(len(edges),len(faces))
    for col,face in enumerate(faces):
        for a,b in links(face):
            d[edges.index(tuple(sorted((a,b)))), col] = 1 if a < b else -1
    e = sp.Matrix([fields.get(edge,0) for edge in edges])
    b = sp.zeros(len(faces),1)
    series = []
    for _ in range(WINDOW+1):
        series.append([Q((1 if u<v else -1)*e[edges.index(tuple(sorted((u,v))))]) for u,v in taps])
        b -= STEP*d.T*e
        e += STEP*d*b
    return series


def decode_tape(tape, first=0):
    decoder = clock_decoder()
    readings = {}
    for word, flux in tape:
        mark = decoder.get(word)
        if mark is None or not first <= mark <= first+WINDOW:
            raise ValueError("The clock word lies outside the declared local aperture")
        if mark in readings:
            raise ValueError("Duplicate local clock mark")
        readings[mark] = flux
    if len(readings) != WINDOW+1:
        raise ValueError("Missing local clock mark")
    return readings


def first_departures(signal, sham):
    marks, values = [], []
    for trial, blank in zip(signal, sham, strict=True):
        if trial.keys() != blank.keys():
            raise ValueError("The receiving clock apertures differ")
        mark = next((k for k in sorted(trial) if trial[k] != blank[k]), None)
        marks.append(mark)
        values.append(None if mark is None else trial[mark]-blank[mark])
    return marks, values


def projected_material(acts, words):
    columns = [measure.propagate(acts,{w: Q(1)},0) for w in words]
    return sp.Matrix([[col.get(w,0) for col in columns] for w in words])


def run():
    graph, variants, _ = source_patch.load_sources()
    rows = {r[0]:r for r in json.loads(source_patch.PATCH.read_bytes())["nodes"]}
    rim = measure.stage.RIM
    first = next_face(rows,*rim[:2])
    if first != rim:
        raise ValueError("Wrong orientation for the tagged charge's reported route")
    second = next_face(rows,rim[5],rim[4])
    third = next_face(rows,second[4],second[3])
    faces = [first,second,third]
    taps = [(face[2],face[3]) for face in faces[1:]]
    labels = ["park", *sorted((k for k in variants if k != "park"), key=int)]
    words = [variants[k] for k in labels]
    if any(w[0][4] != rim[0] or set(w[0][:4]) & set(rim) for w in words):
        raise ValueError("The four-word subspace must have one common charge on an otherwise empty rim")
    edges = sorted({tuple(sorted(link)) for face in faces for link in links(face)}
                   | {(a,b) for _,packed in words for a,b,_ in packed})
    # For each step the isolated material block is 8I+(I-S)/2, with S the
    # dressed swap. Its pi pulse is S since exp(-8 pi i)=1 on every branch.
    # No field-energy phase or other material bond is active during this gate.
    acts = measure.generator(graph)
    before = projected_material(acts, words)
    amplitudes = sp.Matrix([sp.sqrt(2)/2,*([sp.sqrt(6)/6]*3)])
    reversed_phase = amplitudes.copy()
    reversed_phase[0] *= -1
    energies = [sp.simplify((v.T*before*v)[0]) for v in (amplitudes,reversed_phase)]
    if sp.simplify(energies[1]-energies[0]) != sp.sqrt(3):
        raise ArithmeticError("The field comparison did not use the extremal material sources")
    panels = {}
    word_marks = clock_decoder()
    recorded_clocks = None
    live = {}
    advanced = {}
    field_work = {}
    for mode,schedule in MODES.items():
        after = [tour(w,schedule,edges,faces) for w in words]
        if [w[0] for w in after] != [w[0] for w in words] or len({w[1] for w in after}) != 1:
            raise ArithmeticError("The tour altered the matter basis or entangled its field")
        if projected_material(acts,after) != before:
            raise ArithmeticError("Winding changed the projected material-energy operator")
        fields = {(a,b):v for a,b,v in after[0][1]}
        field_work[mode] = sum(v*v for v in fields.values())/Q(18)
        panels[mode] = {}
        for name,active in (("live",faces), ("middle_shuttered",[first,third])):
            tapes = trace(edges, fields, active, taps, faces[1:])
            if [[flux for _, flux in pair] for pair in zip(*tapes, strict=True)] != incidence_trace(edges,fields,active,taps):
                raise ArithmeticError("Independent curl evolution gives different observer records")
            panel = [decode_tape(tape) for tape in tapes]
            # Share the clock-word columns in the receipt only after comparing
            # the paired records from each receiver, tour and shutter setting.
            words_seen = []
            for tape in tapes:
                ordered_words = sorted((word for word, _ in tape), key=word_marks.__getitem__)
                words_seen.append([[str(a), str(b)] for a, b in ordered_words])
            if recorded_clocks is not None and words_seen != recorded_clocks:
                raise ArithmeticError("Matched tours gave different local reference words")
            recorded_clocks = words_seen
            sample = [[readings[mark] for readings in panel] for mark in sorted(panel[0])]
            panels[mode][name] = sample
            if name == "live":
                live[mode] = panel
        if mode in ("out_and_back", "forward"):
            # Give only the far reference a head start; the signal is untouched.
            leads = (0, 1)
            tapes = trace(edges, fields, faces, taps, faces[1:], leads)
            advanced[mode] = [decode_tape(tape, first=lead)
                              for tape, lead in zip(tapes, leads, strict=True)]
    if (field_work["out_and_back"] != Q(23,18) or
            any(field_work[k]-field_work["out_and_back"] != 3 for k in ("forward","reverse"))):
        raise ArithmeticError("The signed tours need the same independently measured electric work")
    residuals = {}
    for aperture in panels["forward"]:
        blank, pos, neg = (panels[k][aperture] for k in ("out_and_back","forward","reverse"))
        signed = [[p-b for p,b in zip(probe,ref,strict=True)] for probe,ref in zip(pos,blank,strict=True)]
        if any(n-b != -r for oppose,ref,line in zip(neg,blank,signed,strict=True)
               for n,b,r in zip(oppose,ref,line,strict=True)):
            raise ArithmeticError("Reversing the source current failed to reverse the observed signal")
        residuals[aperture] = signed
    first_marks, arrivals = first_departures(live["forward"], live["out_and_back"])
    advanced_marks, advanced_arrivals = first_departures(advanced["forward"], advanced["out_and_back"])
    if (first_marks != [1,2] or arrivals != [Q(1,3),Q(1,27)]
            or any(any(line) for line in residuals["middle_shuttered"])):
        raise ArithmeticError("The receiving seams failed their marked arrivals or shutter control")
    if advanced_marks != [1,3] or advanced_arrivals != arrivals:
        raise ArithmeticError("Advancing the far reference failed to shift its recorded arrival")
    return dict(release=measure.RELEASE, run=measure.RUN, manifest_sha256=measure.MANIFEST,
                camera_sha256=source_patch.CAMERA_SHA256, faces=faces, receiver_seams=taps,
                neutral_word_order=[w[0][3] for w in words], lower_charge=measure.ROOT,
                aligned_and_reversed_material=list(map(str,energies)),
                field_energy={k:str(v) for k,v in field_work.items()},
                local_clock_words=recorded_clocks,
                first_local_marks=first_marks, positive_first_signed_flux=list(map(str, arrivals)),
                far_reference_one_turn_ahead=dict(first_local_marks=advanced_marks,
                                                   first_signed_flux=list(map(str, advanced_arrivals))),
                raw_flux_by_local_mark={
                    k:{a:[list(map(str,line)) for line in s] for a,s in readings.items()}
                    for k,readings in panels.items()})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    options = cli.parse_args()
    payload = (json.dumps(run(),indent=2,allow_nan=False)+"\n").encode()
    path = measure.HERE / "field-control.json"
    if options.verify:
        if path.read_bytes() != payload:
            raise SystemExit("The same-source field readings differ from the retained report")
    else:
        path.write_bytes(payload)
