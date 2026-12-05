"""Exact interval decisions for an independently emitting beacon."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
BISECTIONS = 36
MAX_CONDITIONAL_SPAN = 2048


def require(ok, why):
    if not ok:
        raise ValueError(why)


def bounds(values):
    lo, hi = map(Q, values)
    require(lo <= hi, "Inverted interval")
    return lo, hi


def time_bounds(times):
    out = [tuple(map(Q, t)) for t in times]
    require(all(a <= b and a.denominator == b.denominator == 1 for a,b in out),
            "Use outward time intervals in an integer clock lattice")
    n = [(int(a),int(b)) for a,b in out]
    # A common shift of the receiver's origin is harmless.
    shift = n[0][0]
    n = [(a-shift,b-shift) for a,b in n]
    require(all(b < c for (_,b),(c,_) in zip(n,n[1:])), "Reception order unresolved")
    require(n[-1][1] <= MAX_CONDITIONAL_SPAN,
            "Choose a coarser outward integer clock lattice for this exact implementation")
    return n


def inverse(frequency):
    a,b = bounds(frequency)
    require(a > 0, "Unresolved positive carrier frequency")
    return 1/b,1/a


def intersection(bands):
    return max(a for a,_ in bands),min(b for _,b in bands)


def difference(a,b):
    return a[0]-b[1],a[1]-b[0]


def sums(g,l,r):
    # g=1 is the continuous difference-ratio limit, not the spectrum of a
    # distinct moving emitter. For g=1 flat comoving reception is constant.
    require(l < r and l >= 0 and g >= 1, "Invalid geometric sum")
    return Q(r-l) if g == 1 else (g**r-g**l)/(g-1)


def ratio(g, ta, tb, tc):
    return sums(g,tb,tc)/sums(g,ta,tb)


def bracket_root(fn, target):
    """Outward exact dyadic enclosure of the inverse of a monotone ratio."""
    target = Q(target)
    if target <= fn(Q(1)):
        return Q(1),Q(1)
    lo,hi = Q(1),Q(2)
    for _ in range(16):
        if fn(hi) >= target:
            break
        hi *= 2
    else:
        raise ValueError("No finite exact numerical bracket within the solver domain")
    for _ in range(BISECTIONS):
        mid = (lo+hi)/2
        if fn(mid) < target:
            lo = mid
        else:
            hi = mid
    return lo,hi


def feasible_at_fixed_growth(g, times, inverse_bands, carrier_inv):
    """Exact interval-box feasibility with a calibrated stable carrier.

    For a positive comoving separation use A+B*g^t with B>0.
    Eliminate A via lower/upper interval comparisons, and solve the
    remaining single-variable linear inequalities in B. A supplied
    receiver-clock interval is not a claim that the native hand is proper.
    """
    require(len(times) == len(inverse_bands) and times, "Unmatched receptions")
    require(g > 1, "Fixed feasibility here is for expanding nonzero separation")
    ca,cb = bounds(carrier_inv)
    require(ca > 0, "Emitter band does not resolve a positive inverse frequency")
    t = time_bounds(times)
    support = [(bounds(y), (g**a,g**b)) for (a,b),y in zip(t,inverse_bands,strict=True)]
    support.append(((ca,cb),(Q(0),Q(0))))
    blo,bhi = Q(0),None
    for (yl,_),(_,qu) in support:
        for (_,yu),(ql,_) in support:
            coeff, rhs = qu-ql,yl-yu
            if coeff > 0:
                blo = max(blo,rhs/coeff)
            elif coeff < 0:
                candidate = rhs/coeff
                bhi = candidate if bhi is None else min(bhi,candidate)
            elif rhs > 0:
                return False
    return bhi is None or bhi > 0 and blo <= bhi


def forecast(times, inverse_bands, held_time, carrier_inv=None):
    """Forecast the held frequency using its time but never its value.

    H=log(g)/clock_quantum_duration.
    A returned finite interval is a conservative enclosure, not a claim of
    feasibility of every interior g; uncertain reads can be correlated.
    """
    require(len(times)==len(inverse_bands)==3, "Book exactly three fitting receptions")
    ts = time_bounds([*times, held_time])
    y = [bounds(a) for a in inverse_bands]
    require(all(a > 0 for a,_ in y), "Inverse-carrier signal must be positive")
    certified = {"first_three_constant_reception_possible":
                 max(a for a,_ in y)<=min(b for _,b in y)}
    a = None if carrier_inv is None else bounds(carrier_inv)
    if a is not None:
        require(a[0] > 0, "Unresolved emitter inverse frequency")
        lo,hi = intersection([*y,a])
        certified["flat_comoving_same_carrier_possible"] = lo <= hi
        if any(hi<=a[0] for _,hi in y):
            return {"status":"excluded_positive_redshift", **certified}
    d0,d1 = difference(y[1],y[0]), difference(y[2],y[1])
    if min(d0[1],d1[1]) <= 0:
        return {"status":"excluded_positive_drift", **certified}
    if min(d0[0],d1[0]) <= 0:
        return {"status":"unresolved_first_three_increments", **certified}
    (t0,t0h),(t1,t1h),(t2,t2h),(t3,t3h) = ts
    rlo,rhi = (y[2][0]-y[1][1])/(y[1][1]-y[0][0]), (y[2][1]-y[1][0])/(y[1][0]-y[0][1])
    lower = lambda g: ratio(g,t0,t1h,t2)
    upper = lambda g: ratio(g,t0h,t1,t2h)
    if rhi <= lower(Q(1)):
        return {"status":"excluded_expanding_branch", **certified}
    glo = bracket_root(upper,rlo)[0]
    ghi = bracket_root(lower,rhi)[1]

    # Independent emitter frequency can constrain the fit without
    # normalizing to the receiver fit or to the proposed horizon rate.
    if a is not None:
        al,ah = a
        for i,j in ((0,1),(1,2),(0,2)):
            if y[i][0] <= ah:
                continue
            e0,e1 = ts[j][0]-ts[i][1],ts[j][1]-ts[i][0]
            rl = (y[j][0]-al)/(y[i][1]-al)
            rh = (y[j][1]-ah)/(y[i][0]-ah)
            glo = max(glo,bracket_root(lambda g:g**e1,rl)[0])
            ghi = min(ghi,bracket_root(lambda g:g**e0,rh)[1])
    if ghi < glo or ghi <= 1:
        return {"status":"excluded_calibrated_source_or_clock", **certified}

    # All three fitted increments bound the held reception. Intersect
    # the enclosures rather than selecting whichever fit looks nicest.
    preds = []
    for i,j,k in ((0,1,1),(0,1,2),(0,2,2),(1,2,2)):
        ilo,ihi = ts[i]
        jlo,jhi = ts[j]
        klo,khi = ts[k]
        dlo,dhi = difference(y[j],y[i])
        # The extrapolation numerator lives after the denominator. Any
        # shared endpoint affects both in the same direction of inequality.
        l = sums(glo,khi,t3)/sums(glo,ilo,jhi)
        u = sums(ghi,klo,t3h)/sums(ghi,ihi,jlo)
        preds.append((y[k][0]+dlo*l,y[k][1]+dhi*u))
    if a is not None:
        al,ah = a
        for i,(ta,tb) in enumerate(ts[:3]):
            if y[i][0] > ah:
                preds.append((ah +(y[i][0]-ah)*glo**(t3-tb),
                              al +(y[i][1]-al)*ghi**(t3h-ta)))
    p = intersection(preds)
    if p[0] > p[1]:
        return {"status":"excluded_inconsistent_extrapolation", **certified}
    n = 10**6
    # Output manageable exact outward intervals. No floating point is used
    # for a rate/sign, interval check, or held-data rejection.
    outward = lambda band:(Q((n*band[0]).__floor__(),n),Q((n*band[1]).__ceil__(),n))
    return {"status":"bounded" if glo>1 else "positive_drift_without_resolved_growth_sign",
            "gain_per_clock_quantum":outward((glo,ghi)),
            "held_inverse_frequency":outward(p), **certified}


def validate(est, held_inverse):
    held = bounds(held_inverse)
    if "held_inverse_frequency" not in est:
        return est["status"]
    lo,hi = intersection([est["held_inverse_frequency"],held])
    return "compatible_not_proved" if lo<=hi else "excluded_by_held_read"


def log_gain_interval(gain):
    """Outward bounds on H times the independently calibrated clock quantum."""
    lo,hi = bounds(gain)
    require(lo>=1, "Only the expanding branch is supported")

    def series(g):
        z = (g-1)/(g+1)
        n = 24
        v = 2*sum(z**(2*i+1)/Q(2*i+1) for i in range(n))
        return v,v+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))

    a,b = series(lo)[0],series(hi)[1]
    q = 10**9
    return Q((q*a).__floor__(),q),Q((q*b).__ceil__(),q)


def finite_mark_null_band(gain, times, emitted, received):
    """Necessary common-null-distance bounds using actual finite periods.

    Under the calibrated-clock, fixed comoving separation, reception
    and emission mark identities, and prompt optical hypotheses,
    K = ( (1-g^(-p_r)) / (1-g^(-p_s)) - 1 ) * g^(-t_r).
    Applies also when emitted mark periods are not equal. Gain and
    every integer clock interval are outward boxes.
    """
    gl,gh = bounds(gain)
    require(gl>1 and len(times)==len(emitted)==len(received)>0,
            "Need a resolved expanding gain and aligned mark periods")
    result = []
    for (tl,th),(sl,sh),(rl,rh) in zip(time_bounds(times),emitted,received,strict=True):
        require(0<sl<=sh and 0<rl<=rh, "Clock lattice lost positive mark width")

        def z(g,r,s):
            return (1-g**(-r))/(1-g**(-s))-1

        # For r>s, P(r)/P(s)=1 + upper exponential integral / lower
        # exponential integral, strictly decreasing in log(g)>0. Reverse
        # the monotonicity for r<s by taking the reciprocal. Endpoints
        # in r,s follow from monotonicity of P for fixed g.
        a = z(gh if rl>=sh else gl,rl,sh)
        b = z(gl if rh>=sl else gh,rh,sl)
        u,v = gh**(-th),gl**(-tl)
        dl,dh = min(a*u,a*v),max(b*u,b*v)
        require(dl<=dh,"Incorrect finite period enclosure")
        q = 10**6
        result.append((Q((q*dl).__floor__(),q),Q((q*dh).__ceil__(),q)))
    return result


def all_expanding_gains_certificate(cut, source_period, received, gaps):
    """Exact two-sided rejection at a single cut in positive gain.

    Under equal emitted phase spacing, the null-distance ratios of two
    consecutive periods are strictly decreasing in positive gain. The
    first useful comparison is periods 1->2 (indices start at zero) and
    the independent held comparison is 2->3. Ordered measurements
    strictly above the source period are needed for this certificate.
    """
    require(cut>1 and len(received)==4 and len(gaps)==3,"Wrong cut or panel")
    sl,sh = source_period
    require(0<sl<=sh<received[1][0] and
            all(received[i][1]<received[i+1][0] for i in (1,2)),
            "Separated received periods required at these marks")

    def ratio(g, s, p, q, dt):
        return (1-g**(s-q))/(1-g**(s-p))*g**(-dt)

    # Increasing in source period and later received period, decreasing
    # in earlier received period and start-to-start spacing.
    lower = ratio(cut,sl,received[1][1],received[2][0],gaps[1][1])
    upper = ratio(cut,sh,received[2][0],received[3][1],gaps[2][0])
    n = 10**6
    return {"cut_in_gain_per_clock_quantum":cut,
            "first_ratio_lower_for_all_gains_at_most_cut":Q((n*lower).__floor__(),n),
            "held_ratio_upper_for_all_gains_at_least_cut":Q((n*upper).__ceil__(),n),
            "excludes_all_expanding_gains":lower>1>upper}


def control_replay(path):
    """Apply the same finite rule to the booked native Level 1 mark train."""
    raw = path.read_bytes()
    data = json.loads(raw,parse_float=Q)
    require(data["release"]=="20261203-electric-seams-v1",
            "Wrong comparison release")

    def emitted_periods(r):
        return [bounds(p) for p in r["source_periods_verified_from_counts_outward"]]

    def observer_inputs(r,site):
        periods = [bounds(p) for p in r[site+"_periods_verified_from_counts_outward"]]
        times = [(0,0)]
        lo = hi = Q(0)
        for pa,pb in map(bounds,r[site+"_start_gaps_verified_from_counts_outward"]):
            lo += pa
            hi += pb
            # One booked quantum is 1/100 of the imposed exposure unit.
            times.append(((100*lo).__floor__(),(100*hi).__ceil__()))
        return times,periods

    arms = {}
    for name,row in data["active_trials"].items():
        tt,p = observer_inputs(row,"receiver")
        ft,f = observer_inputs(row,"held_remote")
        src = intersection(emitted_periods(row))
        near_est = forecast(tt[:3],p[:3],tt[3])
        far_est = forecast(ft[:3],f[:3],ft[3])
        out = {"near_only_gaps_outward_clock_quanta":tt,
               "near_only_fit":near_est, "near_only_held":validate(near_est,p[3]),
               "all_four_source_can_share_constant_period":src[0]<=src[1],
               "all_four_held_remote_can_share_constant_period":
                   intersection(f)[0]<=intersection(f)[1],
               "held_remote_fit":far_est}
        if src[0]<=src[1]:
            out["independent_source_fit"] = forecast(tt[:3],p[:3],tt[3],src)
        if "gain_per_clock_quantum" in near_est and near_est["gain_per_clock_quantum"][0]>1:
            gl,gh = near_est["gain_per_clock_quantum"]
            d0,d1 = difference(p[1],p[0])
            al = p[0][0]-d1/(gl**tt[1][0]-1)
            ah = p[0][1]-d0/(gh**tt[1][1]-1)
            out["unconstrained_source_period_inferred_from_near_only"] = (
                Q((1000000*al).__floor__(),1000000),Q((1000000*ah).__ceil__(),1000000))
            round_width = lambda b: ((100*b[0]).__floor__(),(100*b[1]).__ceil__())
            finite = finite_mark_null_band(
                (gl,gh),tt,[round_width(b) for b in emitted_periods(row)],[round_width(b) for b in p])
            l,u = intersection(finite[:3])
            out["exact_finite_period_null_distance_over_naive_gain_band"] = finite
            out["exact_finite_period_positive_common_distance_first_three_possible"] = u>0 and l<=u
            if name=="receiver_duty":
                out["exact_finite_period_all_positive_gain_cut"] = all_expanding_gains_certificate(
                    Q(2507,2500),round_width(src),[round_width(b) for b in p],
                    [round_width(bounds(b)) for b in row["receiver_start_gaps_verified_from_counts_outward"]])
        arms[name] = out
    require(arms["stationary"]["near_only_held"]=="unresolved_first_three_increments"
            and arms["stationary"]["all_four_source_can_share_constant_period"],
            "Stationary booked controls must not produce a rate")
    require(all(arms[a]["near_only_held"]=="compatible_not_proved"
                for a in ("source_chirp","receiver_duty")),
            "Both apparent near-only held predictions should survive")
    require(not arms["source_chirp"]["all_four_source_can_share_constant_period"]
            and arms["receiver_duty"]["all_four_source_can_share_constant_period"]
            and arms["receiver_duty"]["all_four_held_remote_can_share_constant_period"]
            and arms["receiver_duty"]["independent_source_fit"]["status"]==
                "excluded_calibrated_source_or_clock"
            and not arms["receiver_duty"]["exact_finite_period_positive_common_distance_first_three_possible"]
            and arms["receiver_duty"]["exact_finite_period_all_positive_gain_cut"]["excludes_all_expanding_gains"],
            "Independent source and receiver must distinguish the booked alternatives")
    return {"scope":"Booked Level 1 mark periods, not proper time or optical frequencies. "
                    "The naive receiver-only fit treats finite periods as instantaneous at window starts; "
                    "the finite-null-distance bands use the exact finite mark relation.",
            "release":data["release"],"level1_manifest_sha256":data["level1_manifest_sha256"],
            "clocked_train_sha256":sha256(raw).hexdigest(),"clock_quantum_in_exposure_units":"1/100",
            "arms":arms}


def report():
    g,a,b = Q(101,100),Q(1),Q(1,4)
    true_times = (0,20,50,80)
    ts = [(0,0),*( (k-1,k+1) for k in true_times[1:])]
    width = Q(1,10000)
    exact = [a+b*g**t for t in true_times]
    readings = [(x-width,x+width) for x in exact]
    ca = (a-width,a+width)
    c = forecast(ts[:3],readings[:3],ts[3],ca)
    require(c["status"]=="bounded" and c["gain_per_clock_quantum"][0]<=g<=c["gain_per_clock_quantum"][1],
            "Did not recover the expanding reference gain")
    require(feasible_at_fixed_growth(g,ts,readings,ca), "Exact fit rejected the reference")
    passing = validate(c,readings[3])
    wrong = validate(c,(Q(175,100),Q(176,100)))
    without_source = forecast(ts[:3],readings[:3],ts[3])
    constant = [(Q(12499,10000),Q(12501,10000))]*3
    stationary = forecast(ts[:3],constant,ts[3],constant[0])
    # Paired positive fourth read, translated-clock invariance, false
    # hypothesis rejection, and a source chirp with exact matching readout.
    shifted = [(x+217,y+217) for x,y in ts]
    require(c==forecast(shifted[:3],readings[:3],shifted[3],ca), "Clock origin entered the fit")
    require(passing=="compatible_not_proved" and wrong=="excluded_by_held_read",
            "Held positive and negative controls did not separate")
    require(not feasible_at_fixed_growth(Q(106,100),ts[:3],readings[:3],ca),
            "Independent carrier and known proper-clock test failed to reject a wrong gain")
    require(stationary["first_three_constant_reception_possible"] and stationary["flat_comoving_same_carrier_possible"]
            and stationary["status"]=="unresolved_first_three_increments",
            "A stationary clock manufactured expansion")
    flat_delay = 7
    programmed = {t-flat_delay:y for t,y in zip(true_times,exact,strict=True)}
    flat_received = [programmed[t-flat_delay] for t in true_times]
    require(flat_received==exact and len(set(programmed.values()))>1,
            "Control did not separate stable source from a matching chirp")
    return {"scope":"Analytic input controls, not native clocks, sources or rates",
            "nonuniform_time_intervals":ts,"inverse_frequency_halfwidth":width,
            "true_gain_per_quantum":g,"independently_calibrated_inverse_carrier":ca,
            "calibrated_fit":c,"fit_without_absolute_source_scale":without_source,
            "H_clock_quantum_exact_bounds":log_gain_interval(c["gain_per_clock_quantum"]),
            "held_positive":passing,"held_wrong_1p75_to_1p76":wrong,
            "steady_source_on_flat_fixed_path":stationary,
            "flat_chirp_control":{"delay_in_clock_quanta":flat_delay,
                                  "receiver_inverse_frequencies_equal_reference":flat_received==exact,
                                  "stable_source_check_passes":len(set(programmed.values()))==1,
                                  "first_vs_last_inverse_carrier_strictly_disjoint":readings[0][1]<readings[3][0]}}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    p.add_argument("--native",action="store_true")
    args = p.parse_args()
    output = json.dumps(control_replay(HERE/"native/clocked-train.json") if args.native else report(),
                        indent=2,default=str)+"\n"
    target = "frequency-native.json" if args.native else "frequency-band.json"
    if args.verify:
        require(output==(HERE/target).read_text(),"Different exact forecast receipt")
        print("Verified nonuniform exact frequency fit, held prediction and calibration controls")
    else:
        print(output,end="")
