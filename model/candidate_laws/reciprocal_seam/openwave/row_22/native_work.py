"""Drive the archived fractional booking while restoring the complete spectator permutation."""

import argparse
from fractions import Fraction
import json

from model.experiments.joined_seam.replay import LOADS
from ...electric import CHARGE_THIRDS, ElectricField
from ..receipts import matches
from .field_control import H, WorkReader, controller, opening, oriented, rim, shortest
from .source_chart import CAMERA_SHA256, HERE, MANIFEST_SHA256, load_chart, require


def exchange_path(path):
    """Implement just the endpoint transposition through the given sequence of contacts."""
    forward = list(zip(path, path[1:]))
    return forward + forward[:-1][::-1]


def circulation_program(chart, face, count):
    """Coincident inverse transpositions write a cycle and return every original stock."""
    if not count:
        return []
    require(len(face) == len(set(face)) and len(face)>=3, "The drive needs a simple circuit")
    order = face[::-1] if count>0 else face
    a, b = order[:2]
    # After the booked opening the one-third and neutral witnesses are at home and donor.
    send_colour = exchange_path(shortest(chart, chart.home, a))
    neutral = chart.home if a==chart.donor else chart.donor
    send_neutral = exchange_path(shortest(chart, neutral, b))
    placement = send_colour + send_neutral
    # A direct exchange and a second exchange returning around the complementary arc.
    closed = [(a, b)] + exchange_path(list(order[1:]) + [a])
    return placement + closed*abs(count) + placement[::-1]


def stocks_from_archive(chart):
    stocks = {}
    for site, row in chart.rows.items():
        possible = [s for s,q in enumerate(CHARGE_THIRDS) if q==row.electric[6] and LOADS[s]==row.material[1]]
        require(bool(possible), "Settled charge and load have no port representative")
        stocks[site] = possible[0]
    return stocks


def snapshot_contrast(chart, field, reference):
    e = {edge:field.read(*edge)-reference.read(*edge) for edge in chart.edges}
    b = {f:field._magnetic[f]-reference._magnetic[f] for f in chart.faces}
    cross = 0
    for face, value in b.items():
        for a, z in rim(face):
            edge, sign = oriented(a, z)
            cross += value*sign*e[edge]
    return (sum(x*x for x in e.values())+sum(x*x for x in b.values())-H*cross)/2


def drive(chart, schedule):
    reader = WorkReader(chart, 1, chart.primary)
    reader.stocks = stocks_from_archive(chart)
    reference = ElectricField(chart.edges, chart.primary, faces=chart.faces)
    before = reader.budget()
    reader.book(chart.donor, chart.home)
    require(reader.field.read(chart.home, chart.donor)-reference.read(chart.home,chart.donor)
            == chart.booked_delta, "Archive and replay disagree at the signed opening")
    post_booking = reader.stocks.copy()
    names = {p:p for p in chart.owners}
    opening_cost = reader.work
    for t, drives in enumerate(schedule):
        if t:
            reader.field.step()
            reference.step()
        for face, count in sorted(drives.items()):
            for a,b in circulation_program(chart, face, count):
                reader.book(a,b)
                names[a],names[b] = names[b],names[a]
            require(all(p==q for p,q in names.items()) and reader.stocks == post_booking,
                    "A face drive moved an original material stock")
    difference = snapshot_contrast(chart, reader.field, reference)
    active_div, sham_div = reader.field.divergence(), reference.divergence()
    require(all(active_div.get(p,0)-sham_div.get(p,0) == (p==chart.home)-(p==chart.donor)
                for p in chart.owners), "Changed terminal charge")
    require(reader.work == reader.budget()-before, "Local transfers do not pay the terminal budget")
    return {"bookings":reader.swaps, "initial_payment":str(opening_cost),
            "net_payment":str(reader.work), "field_contrast_budget":str(difference)}


def report():
    source = load_chart(4)
    route = opening(source, 1)
    schedule, minimum = controller(source, route, 1)
    trials = []
    for radius in (4,8,12,24):
        chart = load_chart(radius)
        sham_schedule = [{} for _ in schedule]
        bare = drive(chart, sham_schedule)
        driven = drive(chart, schedule)
        require(Fraction(bare["field_contrast_budget"]) == Fraction(1,2)
                and Fraction(driven["field_contrast_budget"]) < Fraction(1,2),
                "The drive failed to lower the cost at the same booked endpoints")
        trials.append({"radius":radius, "wait_only":bare, "closed_drives":driven})
    return {"run":"level202-r7904", "manifest_sha256":MANIFEST_SHA256,"camera_sha256":CAMERA_SHA256,
            "donor":source.donor, "home":source.home, "training_face_sector_infimum":str(minimum),
            "drive_by_tick":[[[list(face),n] for face,n in sorted(row.items()) if n] for row in schedule],
            "trials":trials}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "native-work.json", result), "Different native booked work")
        print("Verified the calibrated bookings and every spectator return on four field charts.")
    else:
        print(json.dumps(result, indent=2))
