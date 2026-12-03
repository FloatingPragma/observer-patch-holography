"""Compare clocks read locally on the parked and moving Level 202 timing copies."""

from fractions import Fraction as F

from ....electric import CHARGE_THIRDS, ElectricField, LinkTerm, flux_after, repair_terms, swap_term
from . import staged_echo as stage


PARK = [stage.SOURCE, 1597149957, 1597149959, 1597149958, 1597149964, stage.PARTNER]
FACES = (PARK, stage.RIM)
STEP = F(1, 3)
# Includes the delayed-read control at the longest, fourteen-appointment reunion.
WINDOW = 15


def clock_decoder():
    """Invert the finite two-channel word without knowing any route or booking count."""
    words = {}
    electric, magnetic = F(1), F(0)
    for reading in range(WINDOW + 1):
        if (electric, magnetic) in words:
            raise ValueError("Clock winding is ambiguous within the declared aperture")
        words[electric, magnetic] = reading
        magnetic -= 6 * STEP * electric
        electric += STEP * magnetic
    return words


def clock_copies(edges, initial, *, seeded_faces=FACES):
    # A uniform circulation offsets all six outward-oriented face edges,
    # including those already carrying the balanced charge reference.
    oriented = {tuple(sorted((a, b))): v if a < b else -v for (a, b), v in initial.items()}
    all_edges = list(edges)
    seeded = dict(oriented)
    for face in FACES:
        for a, b in stage.closed_loop(face):
            all_edges.append((a, b))
            edge = tuple(sorted((a, b)))
            if face in seeded_faces:
                seeded[edge] = seeded.get(edge, 0) + (1 if a < b else -1)
    fields = [ElectricField(all_edges, values, faces=FACES) for values in (oriented, seeded)]
    return fields


def outbound_edge(owner):
    face, = [face for face in FACES if owner in face]
    return owner, face[(face.index(owner) + 1) % len(face)]


class LocalFieldClocks:
    """Two sharp preparations with identical currents and different clock seeds."""

    def __init__(self, edges, initial, stocks, decoder):
        self.fields = clock_copies(edges, initial)
        self.magnetic = [{owner: F(0) for face in FACES for owner in face} for _ in self.fields]
        self.stocks = dict(stocks)
        self.decoder = decoder
        self.check_charge()

    def check_charge(self):
        for field in self.fields:
            for owner, flux in field.divergence().items():
                assert flux == CHARGE_THIRDS[self.stocks.get(owner, stage.VACANT)]

    def step(self):
        for field, magnetic in zip(self.fields, self.magnetic, strict=True):
            before = {owner: field.read(*outbound_edge(owner)) for owner in magnetic}
            field.step(STEP)
            for owner, old in before.items():
                # Each measured edge belongs to exactly one enrolled face.
                # Each owner infers that face's magnetic word from its own kick.
                magnetic[owner] = (field.read(*outbound_edge(owner)) - old) / STEP
            for face in FACES:
                assert len({magnetic[owner] for owner in face}) == 1
        self.check_charge()

    def word(self, owner):
        a, b = outbound_edge(owner)
        baseline, seed = self.fields
        raw = [(field.read(a, b), mag[a]) for field, mag in zip(self.fields, self.magnetic, strict=True)]
        difference = tuple(s - r for r, s in zip(*raw, strict=True))
        assert difference[0] == baseline.read(b, a) - seed.read(b, a)
        return {"owner": owner, "outwardPeer": b, "baseline": list(map(str, raw[0])),
                "seeded": list(map(str, raw[1])), "difference": list(map(str, difference)),
                "clock": self.decoder[difference]}

    def compare(self, a, b, operation):
        left, right = self.stocks[a], self.stocks[b]
        outcomes = []
        for field in self.fields:
            prior = field.read(a, b)
            term = operation(left, right, prior)
            field.apply_term(a, b, term)
            assert field.read(b, a) == -term.flux
            outcomes.append((term.left, term.right, term.flux - prior))
        assert outcomes[0] == outcomes[1]
        self.stocks[a], self.stocks[b], _ = outcomes[0]
        self.check_charge()


def calibration(decoder):
    hands = LocalFieldClocks([], {}, {}, decoder)
    rows = []
    for event in range(3):
        park = hands.word(stage.SOURCE)
        move = hands.word(stage.RECEIVER)
        assert all(hands.word(owner)["clock"] == park["clock"] for face in FACES for owner in face)
        rows.append({"label": event, "park": park, "move": move})
        if event < 2:
            hands.step()
    p, m = [[row[arm]["clock"] for row in rows] for arm in ("park", "move")]
    assert p[:2] == m[:2] == [0, 1]
    # Fix the affine conversion on the first two labelled pulses. Check the
    # third pulse before opening any timing preparation.
    gain = F(p[1] - p[0], m[1] - m[0])
    origin = p[0] - gain * m[0]
    assert gain * m[2] + origin == p[2] == 2
    # Separately mark just one face. Copying one apparatus-wide reading to
    # both holders would fail both of these reciprocal calibration controls.
    controls = {}
    for name, marked in (("park", PARK), ("move", stage.RIM)):
        baseline, flagged = clock_copies([], {}, seeded_faces=(marked,))
        baseline.step(STEP)
        flagged.step(STEP)
        measured = []
        for owner in (stage.SOURCE, stage.RECEIVER):
            a, b = outbound_edge(owner)
            difference = flagged.read(a, b) - baseline.read(a, b)
            assert difference == baseline.read(b, a) - flagged.read(b, a)
            assert difference == (F(1, 3) if owner in marked else 0)
            measured.append(str(difference))
        controls[name] = measured
    return {"events": rows, "moveToParkScale": str(gain), "moveToParkOffset": str(origin),
            "thirdEventResidual": "0", "parkMoveOutwardAfterMarkingOnlyOneFace": controls}


def quiet_term(left, right, prior):
    term, = repair_terms(left, right, prior)
    assert (term.left, term.right, term.flux, term.amplitude) == (left, right, prior, 1)
    return term


def route(stage_word, amplitude, dwell, decoder, *, late_read=False):
    _, _, home, peer, current = stage_word
    moving = peer == stage.WEAK_DOWN
    edges, initial, stocks = stage.form(0)
    hands = LocalFieldClocks(edges, initial, stocks, decoder)
    launch = hands.word(stage.SOURCE)

    def staged_write(left, right, prior):
        flux = flux_after(left, right, home, peer, prior)
        assert flux - prior == current
        return LinkTerm(home, peer, flux, amplitude, None, prior)

    hands.compare(stage.SOURCE, stage.RECEIVER, staged_write)
    active = stage.RECEIVER if moving else stage.SOURCE
    assert hands.stocks[active] == stage.WEAK_DOWN
    departure = hands.word(active)
    assert launch["clock"] == departure["clock"]

    position = 0
    exchange_reads = []
    appointments = []
    for hops in [0] * dwell + stage.CALENDAR:
        for _ in range(abs(hops)):
            arrival = (position + (1 if hops > 0 else -1)) % len(stage.RIM)
            a, b = stage.RIM[position], stage.RIM[arrival]
            depart_owner, arrive_owner = (a, b) if moving else (stage.SOURCE, stage.SOURCE)
            before = hands.word(depart_owner)
            assert hands.stocks[depart_owner] == stage.WEAK_DOWN
            hands.compare(a, b, swap_term)
            after = hands.word(arrive_owner)
            assert hands.stocks[arrive_owner] == stage.WEAK_DOWN
            # There is no face appointment between these two local readings.
            assert before["clock"] == after["clock"] and before["difference"] == after["difference"]
            exchange_reads.append([depart_owner, arrive_owner, before["clock"], after["clock"]])
            position = arrival
        for a, b in ((stage.SOURCE, stage.PARTNER), outbound_edge(stage.RIM[position])):
            hands.compare(a, b, quiet_term)
        holder = stage.RIM[position] if moving else stage.SOURCE
        assert hands.stocks[holder] == stage.WEAK_DOWN
        hands.step()
        appointments.append(hands.word(holder))

    assert position == 0 and len(exchange_reads) == 20
    before_reunion = hands.word(active)

    def staged_return(left, right, prior):
        flux = flux_after(left, right, stage.WEAK_DOWN, stage.VACANT, prior)
        assert flux - prior == -current
        return LinkTerm(stage.WEAK_DOWN, stage.VACANT, flux, amplitude.conjugate(), None, prior)

    hands.compare(stage.SOURCE, stage.RECEIVER, staged_return)
    assert hands.stocks == stocks
    reunion = hands.word(stage.SOURCE)
    assert reunion["clock"] == before_reunion["clock"]
    if late_read:
        hands.step()
        return hands.word(stage.SOURCE)
    return {"launch": launch, "afterStage": departure, "exchangeReads": exchange_reads,
            "afterFaceAppointments": appointments, "beforeReturn": before_reunion, "reunion": reunion,
            "elapsed": reunion["clock"] - launch["clock"]}


def field_clock_comparison(dwell):
    """Local elapsed readings on the commissioned parked and moving clock copies."""
    if dwell not in (0, 5, 10):
        raise ValueError("The registered dwell panels are 0, 5 and 10")
    _, graph = stage.graph_for(stage.CAMERAS, "face")
    assert set(PARK).isdisjoint(stage.RIM)
    assert all(b in graph[a] for face in FACES for a, b in stage.closed_loop(face))
    for a, b in [(stage.SOURCE, stage.PARTNER), (stage.SOURCE, stage.RECEIVER),
                 *zip(stage.REFERENCE[:-1], stage.REFERENCE[1:], strict=True)]:
        assert b in graph[a]
    decoder = clock_decoder()
    reference = calibration(decoder)
    stages = stage.staged_columns()
    arms = {("move" if word[3] == stage.WEAK_DOWN else "park"): route(word, amplitude, dwell, decoder)
            for word, amplitude in stages.items()}
    moving, = [word for word in stages if word[3] == stage.WEAK_DOWN]
    control = route(moving, stages[moving], dwell, decoder, late_read=True)
    park, move = (arms[arm]["elapsed"] for arm in ("park", "move"))
    assert move == park == dwell + len(stage.CALENDAR)
    late_contrast = control["clock"] - arms["move"]["launch"]["clock"] - park
    assert late_contrast == 1
    return {"parkFace": PARK, "moveFace": stage.RIM, "calibration": reference, "arms": arms,
            "moveMinusPark": move - park,
            "delayedMoveReadControl": {"word": control, "moveMinusPark": late_contrast},
            "scope": "Local matched seed-minus-baseline field-clock readings on two edge-disjoint faces. "
                     "The charge calendar is shared. A rim booking before the next face appointment "
                     "has zero measured face-clock advance. The control delays the moving bank's "
                     "final read by one free field appointment after reunion."}
