"""All-birth, continuously tilted uniform launch on the balanced six-address face."""

import argparse
from cmath import exp
from fractions import Fraction
from hashlib import sha256
import json
from math import asin, ceil, cos, floor, log, sin, sqrt
from pathlib import Path
import re

import numpy as np

from . import display, flight


HERE = Path(__file__).resolve().parent
SHOTS = 2**26
SEED = 490275
ANGLES = (.71,1.36)
CAP = 12.
# Two laws each use one idle and 2 opposite kicks x 2 angles x 4 analyzers.
# Two confidence tails per signed mean and per reciprocal neutral bank.
# Each law also has 5 preparation and 5 analyzer settings, each run both ways.
TAILS = 2*(2*(1+2*2*4+10*2)+10)
EPS = 1e-10
SPLITS = ((2,1,2,6),(2,3,3,4),(1,0,1,2),(3,4,2,3),(4,5,1,2))


def uniform_launch():
    amplitude = np.zeros(6,dtype=complex)
    amplitude[display.LAUNCH] = 1.
    for source, target, carried, available in SPLITS:
        angle = 2*asin(sqrt(carried/available))
        a,b = amplitude[source],amplitude[target]
        common = exp(-.5j*angle)
        c,s = cos(angle/2),1j*sin(angle/2)
        amplitude[source],amplitude[target] = common*(c*a+s*b), common*(s*a+c*b)
        # The odd projector's phase occurs only on the active pair. Both
        # site plates undo it; the target's extra quarter turn removes i.
        amplitude[source] *= common.conjugate()
        amplitude[target] *= -1j*common.conjugate()
    return amplitude


def pulse_calibrations(rng):
    """Sharp stock-to-vacancy transfer at each supplied pulse setting, both ways."""
    settings = [("preparation",src,dst,carried/available) for src,dst,carried,available in SPLITS]
    settings += [("balanced analyzer",i,i+1,.5) for i in range(5)]
    return [dict(kind=kind, owners=[display.PATH[a],display.PATH[b]],
                 target_transfer=p, transfers=rng.binomial(SHOTS,p,2).tolist())
            for kind,a,b,p in settings]


def calibrated_pulses(rows):
    radius = sqrt(log(TAILS/.01)/(2*SHOTS))+EPS
    expected = [("preparation",display.PATH[s],display.PATH[t],m/n) for s,t,m,n in SPLITS]
    expected += [("balanced analyzer",display.PATH[i],display.PATH[i+1],.5) for i in range(5)]
    if len(rows) != len(expected):
        return False
    for row,(kind,source,target,probability) in zip(rows,expected,strict=True):
        if (row["kind"] != kind or row["owners"] != [source,target]
                or row["target_transfer"] != probability or len(row["transfers"]) != 2):
            return False
        if any(type(count) is not int or not 0<=count<=SHOTS or abs(count/SHOTS-probability)>radius
               for count in row["transfers"]):
            return False
    return True


def address_law(amplitude, analyzer, wave):
    """Two matchings by six actual final addresses, including unpaired owners."""
    law = np.empty((2,6))
    for parity in (0,1):
        p = abs(amplitude)**2
        for i in range(parity,5,2):
            a,b = amplitude[i:i+2]
            coherence = 2*a.conjugate()*b
            z0 = abs(b)**2-abs(a)**2
            if analyzer == "x":
                signal = coherence.real
            elif analyzer == "y":
                signal = coherence.imag*wave.real-z0*wave.imag
            elif analyzer == "z":
                signal = z0*wave.real+coherence.imag*wave.imag
            else:
                raise ValueError("Unknown dressed-bond analyzer")
            pair = abs(a)**2+abs(b)**2
            p[i],p[i+1] = (pair-signal)/2,(pair+signal)/2
        law[parity] = p/2
    assert np.min(law) > -EPS and abs(law.sum()-1) < EPS
    return np.maximum(law,0.)


def bank(rng, amplitude, analyzer, rate, timed=False):
    if timed:
        tail = exp(-CAP).real
        ended = exp(1j*rate*CAP)
        before = (1-tail*ended)/((1-1j*rate)*(1-tail))
        capped = int(rng.binomial(SHOTS,tail))
        stages = (("before_cap",SHOTS-capped,before),("at_cap",capped,ended))
    else:
        stages = (("immediate",SHOTS,1.),)
    out = {}
    for key,count,wave in stages:
        p = address_law(amplitude,analyzer,wave)
        tickets = np.rint(p.ravel()*10**12).astype(np.int64)
        tickets[tickets.argmax()] += 10**12-tickets.sum()
        probs = np.tile(tickets/(4*10**12),4)
        out[key] = rng.multinomial(count,probs).reshape(4,2,6).tolist()
    return out


def band(pair):
    return [floor(pair[0]*1e8)/1e8,ceil(pair[1]*1e8)/1e8]


def multiply(a,b):
    v = [x*y for x in a for y in b]
    return min(v),max(v)


def quotient(a,b):
    if b[0] <= 0 <= b[1]:
        return None
    return multiply(a,(1/b[1],1/b[0]))


def subtract(a,b):
    return a[0]-b[1],a[1]-b[0]


def sign_interval(bank, shots, timed=False):
    total = observed = censored = 0
    if set(bank) != ({"before_cap","at_cap"} if timed else {"immediate"}):
        raise ValueError("Unexpected dwell setting or incomplete timer outcomes")
    for stage,counts in bank.items():
        bins = np.asarray(counts)
        if bins.shape != (4,2,6) or bins.dtype.kind not in "iu" or np.any(bins<0):
            raise ValueError("Incomplete branch, matching or address record")
        total += int(bins.sum())
        if stage == "at_cap":
            censored = int(bins.sum())
            continue
        for parity in (0,1):
            for i in range(parity,5,2):
                observed += int(bins[:,parity,i+1].sum())-int(bins[:,parity,i].sum())
    if total!=shots:
        raise ValueError("Missing commissioning outcomes")
    err = sqrt(2*log(TAILS/.01)/shots)+EPS
    return max(-1.,(observed-censored)/shots-err),min(1.,(observed+censored)/shots+err)


def signed_pair(rows,key,shots):
    positive,negative = [sign_interval(r[key],shots,timed=key.startswith("timed_")) for r in rows]
    return tuple(x/2 for x in subtract(positive,negative))


def measure(plate,clock,shots):
    if clock is None or not 0 < clock[0] <= clock[1]:
        return dict(status="unresolved neutral clock")
    idle = sign_interval(plate["idle_x"],shots)
    data = plate["pairs"]
    # On a matched bond the dwell rotates Y towards Z. For an exponential
    # timer E[sin(Jt)] / E[cos(Jt)] = J*T, for every real J.
    in_phase = signed_pair(data[0],"timed_y",shots)
    transported = signed_pair(data[0],"timed_z",shots)
    rotation = quotient(transported,in_phase)
    if rotation is None:
        return dict(status="unresolved bond rotation")
    gain = quotient(rotation,clock)
    if gain[0] <= 0:
        return dict(status="zero or reversed gain",matched_rate=band(gain))
    readings = []
    training_slope = None
    for q,rows in zip(ANGLES,data,strict=True):
        x1,x2 = [sign_interval(row["x"],shots) for row in rows]
        work = subtract(idle,tuple((a+b)/2 for a,b in zip(x1,x2,strict=True)))
        current = signed_pair(rows,"y",shots)
        from_work = multiply(gain,tuple(v/(1-cos(q)) for v in work))
        from_current = multiply(gain,tuple(v/sin(q) for v in current))
        slope = (max(from_work[0],from_current[0]),min(from_work[1],from_current[1]))
        held_y = signed_pair(rows,"timed_y",shots)
        held_z = signed_pair(rows,"timed_z",shots)
        expected_z = multiply(multiply(gain,clock),held_y)
        comparison = "overlap" if max(expected_z[0],held_z[0])<=min(expected_z[1],held_z[1]) else "disjoint"
        supported = 0 < slope[0] <= slope[1]
        if training_slope is None and not supported:
            return dict(status="incompatible work and current response",matched_rate=band(gain))
        if training_slope is None:
            training_slope = slope
        readings.append(dict(kick_radians=q, work=band(multiply(gain,work)),velocity=band(multiply(gain,current)),
                             slope_from_work=band(from_work),slope_from_current=band(from_current),
                             susceptibility=band(slope) if supported else None,
                             inverse_susceptibility=band((1/slope[1],1/slope[0])) if supported else None,
                             inferred_hopping_rate=band(multiply(slope,(6/5,6/5))) if supported else None,
                             timed_z=band(held_z),timed_z_forecast=band(expected_z),comparison=comparison))
    # Reserve both new immediate ports at the second, non-eigenmode angle.
    # Positive sine fixes orientation. No held terminal enters these forecasts.
    q = ANGLES[1]
    for key,factor in (("work",1-cos(q)),("velocity",sin(q))):
        prediction = multiply(training_slope,(factor,factor))
        observed = readings[1][key]
        readings[1][key+"_forecast"] = band(prediction)
        readings[1][key+"_comparison"] = ("overlap" if max(prediction[0],observed[0])
                                         <= min(prediction[1],observed[1]) else "disjoint")
    # A common offset can cancel in the folded Y and the inverse fold can
    # hide unequal works. Test the actual four signed targets on fresh banks.
    by_sign = []
    for sign,row in zip((1,-1),data[1],strict=True):
        work = multiply(gain,subtract(idle,sign_interval(row["x"],shots)))
        velocity = multiply(gain,sign_interval(row["y"],shots))
        signed = dict(sign=sign)
        for key,factor,observed in (("work",1-cos(q),work),("velocity",sign*sin(q),velocity)):
            forecast = multiply(training_slope,(factor,factor))
            signed[key] = band(observed)
            signed[key+"_forecast"] = band(forecast)
            signed[key+"_comparison"] = ("overlap" if max(forecast[0],observed[0])
                                         <= min(forecast[1],observed[1]) else "disjoint")
        by_sign.append(signed)
    held = readings[1]
    held["by_sign"] = by_sign
    passed = (held["susceptibility"] is not None and held["comparison"] == "overlap"
              and all(record[key+"_comparison"] == "overlap"
                      for record in [held,*by_sign] for key in ("work","velocity")))
    return dict(status="positive finite response" if passed else "held forecast rejected",
                matched_rate=band(gain),training=readings[0],held=held)


def screened_measure(plate,markers,clock,shots):
    if not calibrated_pulses(markers):
        return dict(status="incompatible commissioned pulse areas")
    return measure(plate,clock,shots)


def report():
    raw = (HERE/"words.json").read_bytes().replace(b"\r\n",b"\n")
    words = json.loads(raw)
    slopes = flight.instruments(words)
    assert slopes["balanced"] == [Fraction(0)]*6
    assert tuple(words["path"]) == display.PATH
    assert len(words["branches"]) == 4 and all(b["write"]["amplitude_halves"]**2==1 for b in words["branches"])
    flight_tape = json.loads((HERE/"flight.json").read_text())
    assert flight_tape["words_sha256"] == sha256(raw).hexdigest()
    timer = {k:flight_tape["timer"][k] for k in ("arm_directions","counts_by_arm_direction")}
    clock_n = flight_tape["shots_per_panel"]
    clock,_ = display.reference_clock(timer,clock_n,sqrt(log(TAILS/.01)/(2*clock_n))+EPS)
    uniform = uniform_launch()
    rng = np.random.default_rng(SEED)
    plates = {}
    calibration_rng = np.random.default_rng(SEED+1)
    for name,j in (("printed",1.),("changed_charged_exchange",.5)):
        plate = dict(idle_x=bank(rng,uniform,"x",j),pairs=[])
        for q in ANGLES:
            rows = []
            for sign in (1,-1):
                kicked = uniform*np.exp(1j*sign*q*np.arange(6))
                rows.append(dict(x=bank(rng,kicked,"x",j),y=bank(rng,kicked,"y",j),
                                 timed_y=bank(rng,kicked,"y",j,True),timed_z=bank(rng,kicked,"z",j,True)))
            plate["pairs"].append(rows)
        markers = pulse_calibrations(calibration_rng)
        plates[name] = dict(counters=plate,scale=screened_measure(plate,markers,clock,SHOTS),
                            pulse_calibrations=markers,pulses_agree=calibrated_pulses(markers))
    return dict(manifest_sha256=words["manifest_sha256"],words_sha256=sha256(raw).hexdigest(),
                path=words["path"],launch=display.PATH[display.LAUNCH],seed=SEED,shots_per_bank=SHOTS,
                preparation_splits=SPLITS,preparation="Commissioned odd-projector rotation angles and local plates on both laws",
                contact_calendar="Six load-contrast contacts on throughout (two unequal loads at every address), flat c4 retained; unbooked odd exchanges parked",
                pulse_areas="Signed fractional powers of each dressed swap, positive angles up to pi, with supplied site phase plates; the same angular setting can require different actuation times",
                calibration_protocol="Separate sharp incident vacancy/stock transfers check the rotation magnitudes in both directions. The positive branch and relative phases of the site plates are supplied settings. Neither pulse times nor calibration gain enter the mass reduction.",
                angular_gain_premise="Five charged-empty odd projectors have a common released gain, with the same gain on each timed matching",
                pulse_calibration_seed=SEED+1,
                neutral_timer=timer,neutral_shots_per_bank=clock_n,
                neutral_duration=band(clock) if clock else None,coverage_at_least=.99,
                confidence_tails=TAILS,plates=plates)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    path = HERE/"tilt.json"
    # Keep one six-address counter row on each line of the committed tape.
    text = json.dumps(report(),indent=2,allow_nan=False)
    text = re.sub(r"\[\s*(\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*(\d+)\s*\]",r"[\1, \2, \3, \4, \5, \6]",text)+"\n"
    if args.write:
        path.write_text(text,encoding="utf-8",newline="\n")
    elif text != path.read_text(encoding="utf-8"):
        raise ValueError("The continuous tilt tape has changed")
