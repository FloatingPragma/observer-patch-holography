"""What the extra turns of a Spindle hand imply on the static shell."""
import json
from math import log, pi

from flint import arb, ctx

from . import charged_flight as cf, clock, compress, remote, winding

N = 60
M = winding.fibonacci(N)
B = 20*winding.fibonacci(N-8)


def diameter(p, turns):
    # Largest direct round trip, in proper periods of a shell clock.
    k = 4*arb.pi()**2*turns/arb(3).log()
    a = (320*6*arb(3).sqrt()/(16*arb.pi()*9*p)).sqrt()
    return 4*(k*a).asinh()/k


def limits():
    signal = remote.result()
    if signal["homes"] != [43, 319] or signal["write"] != 62:
        raise ValueError("wrong echo endpoints")
    key = signal["key"]
    product = json.loads((clock.HERE/"spacing.json").read_bytes())[key]["all"]["interval"]
    fit = json.loads((clock.HERE/"profile.json").read_bytes())[key]["branches"]
    if product[0] <= .07716 or any(str(j) in fit for j in range(1, 21)):
        raise ValueError("check the calibration range")
    # remote.result checks both upper endpoints and the ordinary lower
    # delay to one target, a quarter of the two-target return bound.
    with ctx.workprec(160):
        minimum = arb(7716)/100000
        whole = diameter(minimum, 1)
        admitted = diameter(minimum, 21)
        nominal = diameter(arb(1)/9, 55)
        if not (whole < arb(73)/100 and admitted < arb(51)/1000 and nominal < arb(22)/1000):
            raise ArithmeticError("slow return")
        return dict(first=str(whole), after_profile=str(admitted), common=str(nominal),
                    ordinary_quarter=signal["bound"]["delay_lower"])


def budget(size, model):
    """Leave every radial crossing intact. Only the stationary wait changes."""
    if model["turns"] != M or winding.SLOTS != 20:
        raise ArithmeticError("wrong itinerary")
    with ctx.workprec(192):
        delta = arb(12*B)/(12*M+1)
        if not arb(4257)/10000 < delta < arb(4258)/10000:
            raise ArithmeticError("time difference")
        k = 2*arb.pi()**2*(1+12*M)/(6*arb(3).log())
        a = (size*6*arb(3).sqrt()/(16*arb.pi())).sqrt()
        z = k*a
        chi = z.asinh()
        lapse = 1/chi.cosh()
        for label, item in model["profiles"].items():
            i, j = map(int, label.split("-"))
            f = arb(j-i)/20
            if (item["whole_turns"]*20 != (j-i)*M or
                    item["opening"] != int(i == 0) or (j-i)*B % 20):
                raise ArithmeticError("different port phase")
            offset = (int(i == 0)-f)*k*lapse/(1+12*M)

            def surplus(u):
                return 2*z.atan()*u-2*chi*lapse*(1+u*u).sqrt()-offset

            limit = arb(1)/1000
            if not (surplus(arb(0)) < 0 < surplus(limit) and
                    2*chi*(1+limit**2).sqrt() < f*k/100 and 2*delta < arb(99)/100):
                raise ArithmeticError("insufficient stationary wait")
        return float(delta)


def schedule(key, low):
    info, tape, signs = cf.delivery(key)
    legs, rounds = winding.plan(info)
    model = winding.itinerary(len(legs), legs, rounds, N)
    row = dict(reduction=budget(len(legs), model),
               squared=int(sum(compress.ages(info, signs)**2)))
    if key.startswith("L2"):
        d = clock.design(info, tape["lo"][:clock.STOP]-tape["hi"][:clock.STOP], signs[:clock.STOP])
        ref = clock.score(d, clock.LOW, clock.LOW*clock.RHO)
        row["loss"] = ref-clock.score(d, low, (low+110*pi)*clock.RHO)
        if not row["loss"] < log(20):
            raise ArithmeticError("lost common rate")
    return row


def report():
    fits = json.loads((clock.HERE/"profile.json").read_bytes())
    low = fits["L2"]["branches"]["55"]["witness_low"]
    rows = {k: schedule(k, low) for k in cf.bookings()}
    pooled = sum(row.get("loss", 0.) for row in rows.values())
    if not pooled < log(20):
        raise ArithmeticError("pooled signs")
    squares = sum(row["squared"] for row in rows.values())
    with ctx.workprec(192):
        slip = 20*((arb(5).sqrt()-1)/2)**(N-8)
        tv = arb.pi()*slip*arb(squares).sqrt()
        if not tv < arb(215)/10**8:
            raise ArithmeticError("phase budget")
        upper = str(tv)
    return dict(echo=limits(), fractional_angle=low, histories=rows, pooled=pooled,
                squared=squares, bound=upper)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
