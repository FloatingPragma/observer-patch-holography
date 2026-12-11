"""Compare target-free native return laws with the charged-lepton benchmarks."""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import cos, exp, isqrt, pi, sin, sqrt
import json
from pathlib import Path

from mpmath import iv
import numpy as np
from scipy.optimize import brentq, root

from model.candidate_laws.reciprocal_seam.openwave.row_31.loop_phase import loop_phase as phase
from model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.blind_spectroscopy.phase_access import port_pulses
from model.experiments.joined_seam.current_epoch import oriented_cell_frames

HERE = Path(__file__).resolve().parent
BALANCE = 1/sqrt(2)


def ratios(angle, modulus=BALANCE):
    roots = sorted(1+2*modulus*cos(angle+2*k*pi/3) for k in range(3))
    if roots[0] <= 0:
        return None
    return [(root/roots[0])**2 for root in roots]


def benchmark(target, errors):
    e, mu, tau = target
    de, dm, dt = errors
    mu_limits = [(mu-dm)/(e+de), (mu+dm)/(e-de)]
    tau_limits = [(tau-dt)/(e+de), (tau+dt)/(e-de)]
    def solve(r):
        return brentq(lambda angle: ratios(angle)[1]-r, 0, pi/12-1e-5,xtol=5e-16)
    intervals = list(map(solve,mu_limits))
    delta = solve(mu/e)
    adjusted = brentq(lambda r: ratios(2/9,r)[1]-mu/e,BALANCE-.0001,BALANCE+.0001,xtol=5e-16)
    def from_two_spacings(span):
        if span<=7+4*sqrt(3):
            return None
        def residual(z):
            return (3*z+1+span)/(sqrt(z)+sqrt(z+1)+sqrt(z+span))**2-2/3
        hi=1.
        while residual(hi)>0:
            hi*=2
        z=brentq(residual,0,hi,xtol=1e-15)
        return [1,(z+1)/z,(z+span)/z]
    planted=ratios(.12)
    planted_span=(planted[2]-1)/(planted[1]-1)
    assert np.allclose(from_two_spacings(planted_span),planted,rtol=3e-12)
    assert from_two_spacings(12) is None
    return dict(mu_over_e_box=mu_limits,tau_over_e_box=tau_limits,
                historical=ratios(2/9),balanced_phase_from_mu=delta,balanced_phase_box=intervals,
                balanced_tau_holdout_MeV=e*ratios(delta)[2],modulus_at_fixed_phase_from_mu=adjusted,
                fixed_phase_tau_holdout_MeV=e*ratios(2/9,adjusted)[2],
                balanced_ratios_from_empirical_gaps=from_two_spacings((tau-e)/(mu-e)))


def field_test(data, lab):
    rows = data["measurements"]
    low,high=lab["balanced_phase_box"]
    def fold(angle):
        # Reversing the circle and cycling the three names leave the spectrum invariant.
        return abs((angle+pi/3)%(2*pi/3)-pi/3)
    def compare(column, subset):
        samples = [(abs(F(row["flux"][column]))/18,row["face_id"]) for row in subset if row["flux"][column] is not None]
        spectrum = Counter(v for v,_ in samples)
        numeric = [(fold(float(v)),v,face) for v,face in samples]
        _, v, face = min(numeric,key=lambda t:(abs(t[0]-lab["balanced_phase_from_mu"]),t[2]))
        compatible=sum(low<=x<=high for x,_,_ in numeric)
        return dict(faces=len(samples),distinct_magnitudes=len(spectrum),mu_compatible=compatible,
                    exact_two_ninths=spectrum[F(2,9)],nearest_fraction=str(v),example=face,
                    nearest_ratio=ratios(float(v)),min_phase=str(min(spectrum)),max_phase=str(max(spectrum)))
    # A local maximum is determined from adjacent records and is unchanged by orientation reversal.
    def crest(row):
        now=[abs(F(x)) for x in row["flux"] if x is not None]
        for t in (1,2):
            if t+1<len(now) and now[t-1]<now[t]>now[t+1]:
                return t
        return None
    extreme=[row for row in rows if abs(row["primary_circulation_thirds"])==9]
    read_crest=[(row,crest(row)) for row in rows if crest(row)]
    crest_sample=[dict(row,flux=[row["flux"][t]]) for row,t in read_crest]
    # Each primary strict edge transfers at most three thirds. On any native
    # k-gon the strict edges are disjoint. Adding its k/6 area across a merged
    # face therefore gives |neighbour curl|/area <= 9 for every completion.
    unknown=[]
    for row in rows:
        if row["flux"][2] is None:
            bound=(F(4*abs(row["primary_circulation_thirds"]),9)+2)/18
            unknown.append(dict(face_id=row["face_id"],angle_upper_bound=str(bound),
                                below_benchmark=float(bound)<low))
    return dict(complete_three_updates=sum(r["flux"][3] is not None for r in rows),incomplete_neighbourhoods=data["incomplete_neighbourhoods"],
                original_counts=data["raw_circulation_counts"],
                all_by_update=[compare(t,rows) for t in (1,2,3)],
                extrema_by_update=[compare(t,extreme) for t in (1,2,3)],
                crests=compare(0,crest_sample),crest_updates=dict(Counter(t for _,t in read_crest)),
                second_interval_only=unknown,
                lower_z_second=compare(2,[r for r in rows if r["lower_z"]]),
                extreme_records=extreme,
                named_example=next(r for r in rows if r["face_id"]==4096602096))


def exact_sqrt_bounds(q):
    # Bounds with rational endpoints, also for experimental error propagation.
    denominator=10**18
    low=isqrt(q.numerator*denominator**2//q.denominator)
    return F(low,denominator),F(low+1,denominator)


def normalized_root_bounds(target,errors):
    masses=[(F(str(m))-F(str(e)),F(str(m))+F(str(e))) for m,e in zip(target,errors,strict=True)]
    roots=[(exact_sqrt_bounds(lo)[0],exact_sqrt_bounds(hi)[1]) for lo,hi in masses]
    low=sum(x for x,_ in roots)
    high=sum(y for _,y in roots)
    return [(3*a/high,3*b/low) for a,b in roots]


def winding_witness(target,errors):
    (x0,x1),(y0,y1),(z0,z1)=normalized_root_bounds(target,errors)
    p0,p1=x0*z0,x1*z1
    minimum=(y0+p0)**2-4*p1
    maximum=(y1+p1)**2-4*p0
    assert minimum>0
    return [float(minimum),float(maximum)]


def winding_comparison(target,errors):
    # Use the existing Weyl solver and the finite closed-chart covariance.
    links=[(j,(j+1)%6) for j in range(6)]
    chart=phase.FieldChart(range(6),links,[[(j,1) for j in range(6)]],[1])
    vacuum=phase.Vacuum(chart)
    charge=phase.CHARGE_THIRDS[5]
    neutral=phase.CHARGE_THIRDS[4]
    plus=[(tuple(F(-charge*(i==j)) for i in range(6)),2) for j in range(6)]
    blank=chart.zero()
    background=tuple(F(x) for x in (3,0,3,0,3,0))
    def overlap(left,right):
        theta=phase.phase_kappa(chart,background,left,right)/phase.KAPPA
        checks=phase.phase_kappa_from_records(chart,background,left,right)/phase.KAPPA
        assert theta==checks
        return vacuum.visibility(chart,left,right,phase.KAPPA),theta
    minus=[(tuple(-x for x in delta),t) for delta,t in reversed(plus)]
    paths=[minus,[],plus]
    observed=[overlap(paths[i],paths[j]) for i,j in ((0,1),(1,2),(2,0))]
    assert [theta for _,theta in observed]==[F(2,3),F(2,3),F(-4,3)]
    V=observed[0][0]
    assert abs(V-exp(-3/(4*sqrt(5))))<1e-12
    assert np.allclose([visibility for visibility,_ in observed],[V,V,V**4])
    assert sum(angle for _,angle in observed)==0
    assert overlap([],[(blank,2)])==(1.0,0) and neutral==0
    def spectrum(v):
        large=1 + v**4/2 + sqrt(v**8/4+2*v**2)
        small=(1-v*v)**2/large
        return np.array([small,1-v**4,large])
    def normalized(v):
        values=spectrum(v)
        return ((values/values[0])**2).tolist()
    # Recover the Hermitian Gram matrix from the three phase-sensitive overlaps.
    gram=np.eye(3,dtype=complex)
    for (i,j),(v,theta) in zip(((0,1),(1,2),(2,0)),observed,strict=True):
        gram[i,j]=v*np.exp(1j*float(theta))
        gram[j,i]=gram[i,j].conjugate()
    assert np.allclose(np.linalg.eigvalsh(gram),spectrum(V))
    degauged=np.array([[V**((i-j)**2) for j in range(3)] for i in range(3)])
    assert np.allclose(np.linalg.eigvalsh(degauged),np.linalg.eigvalsh(gram))
    fitted=brentq(lambda v:normalized(v)[1]-target[1]/target[0],.01,.99)
    # Allow the three copies to visit different field quadratures. This makes
    # a nonzero cyclic phase possible even with the same incident mean removed.
    delayed=[[(delta,t) for delta,_ in plus] for t in (0,1,2)]
    changed=[overlap(delayed[i],delayed[j]) for i,j in ((0,1),(1,2),(2,0))]
    assert sum(t for _,t in changed)==F(1,3)
    assert abs(changed[0][0]-changed[2][0])>.3
    staggered=np.eye(3,dtype=complex)
    for (i,j),(modulus,angle) in zip(((0,1),(1,2),(2,0)),changed,strict=True):
        staggered[i,j]=modulus*np.exp(1j*float(angle))
        staggered[j,i]=staggered[i,j].conjugate()
    eigenvalues=np.linalg.eigvalsh(staggered)
    assert eigenvalues[0]>0
    return dict(visibility=V,individual_directional_phases=list(map(str,[t for _,t in observed])),
                three_path_product_phase="0", overlap_magnitudes=[v for v,_ in observed],
                quadrature_probabilities=[list(phase.reading(v,float(t))) for v,t in observed],
                supplied_square_energy_ratios=normalized(V),fit_mu_visibility=fitted,
                fit_mu_conditional_ratios=normalized(fitted),
                all_visibility_lab_witness_box=winding_witness(target,errors),
                staggered_loops=dict(phases=[str(t) for _,t in changed],overlaps=[v for v,_ in changed],
                                     supplied_square_energy_ratios=((eigenvalues/eigenvalues[0])**2).tolist(),
                                     cyclic_phase=str(sum(t for _,t in changed))))


def gaussian_limit(target,errors):
    iv.dps=45
    # Invert the three mass readings only as an external compatibility test.
    x,y,z = [iv.sqrt(iv.mpf(str(m))+iv.mpf([-1,1])*iv.mpf(str(e)))
             for m,e in zip(target,errors,strict=True)]
    a,b = 2*z-y-x,iv.sqrt(3)*(y-x)
    r=iv.sqrt(a*a+b*b)/(2*(x+y+z))
    theta=3*iv.atan2(b,a)
    limit=-iv.sqrt(3)*iv.ln(r)
    assert theta.a>limit.b
    def out(box):
        return [float(box.a),float(box.b)]
    # An equilateral triangle in one complex mode saturates the bound; its
    # interferometric Gram is calculated directly without the bound formula.
    D=np.log(2.)
    alpha=[0.,sqrt(D),sqrt(D)*np.exp(1j*pi/3)]
    gram=np.array([[np.exp(-.5*(abs(s)**2+abs(t)**2)+np.conj(s)*t) for t in alpha] for s in alpha])
    product=gram[0,1]*gram[1,2]*gram[2,0]
    max_phase=sqrt(3)*D/2
    assert np.allclose([abs(gram[i,(i+1)%3]) for i in range(3)],BALANCE)
    assert abs(np.angle(product)-max_phase)<1e-13
    # Same overlaps evaluated via finite Fock sums (bound the discarded norm).
    from math import factorial
    fock=np.array([[np.exp(-abs(s)**2/2)*s**n/sqrt(factorial(n)) for n in range(25)] for s in alpha])
    assert np.allclose(fock.conj()@fock.T,gram,rtol=0,atol=1e-14)
    return dict(empirical_link_modulus_box=out(r),empirical_cycle_phase_box=out(theta),
                max_gaussian_phase_at_empirical_modulus=out(limit),
                least_additional_cycle_angle_if_factorized=float((theta-limit).a),
                balanced_phase_bound=max_phase,balanced_mu_tau_ratio_ceiling=ratios(max_phase/3),
                saturating_control_cycle_phase=float(np.angle(product)))


def weak_pulse_comparison(archive):
    t=archive["marked_turn"]
    i=t["birth_edge"]
    incoming,outgoing=t["rim"][i-1]["ports"][1],t["rim"][i]["ports"][0]
    frames=[np.array(f.evalf(),float).T for f in oriented_cell_frames()]
    frames=[f/np.linalg.norm(f,axis=1)[:,None] for f in frames]
    pulses=port_pulses(frames)
    negative=np.array([0,1],dtype=complex)
    trials=[negative,pulses[incoming,1][1]@negative,pulses[outgoing,1][1]@negative]
    weak=np.column_stack(trials)
    gram=weak.conj().T@weak
    assert np.linalg.matrix_rank(gram)==2
    prob=abs(weak[1])**2
    final=weak[1]/abs(weak[1])
    recovered=np.outer(final.conj(),final)
    assert np.linalg.matrix_rank(recovered)==1 and np.all(prob>0)
    return dict(source=t["rim"][i]["owners"][0],ports=[incoming,outgoing],
                raw_eigenvalues=np.linalg.eigvalsh(gram).round(13).tolist(),
                weak_cycle_phase=float(np.angle(gram[0,1]*gram[1,2]*gram[2,0])),
                negative_herald_probabilities=prob.tolist(),conditioned_rank=1,
                conditioned_loop_principal_phase=float(np.angle(recovered[0,1]*recovered[1,2]*recovered[2,0])))


def intact_birth(charges, modulus_box, winding):
    born=charges["intact_pair"]
    for coin in (0,1):
        words=sorted((w["moving_charge"],w["parked_charge"],w["amplitude_halves"])
                     for w in born if w["coin"]==coin)
        assert words==[(-3,0,-1),(0,-3,1)]
    v=winding["visibility"]
    g=[(1+v**(k*k)*np.exp(1j*k*2/3))/2 for k in (1,2)]
    # Allow the whole interval of experimental moduli, arbitrary phase and V.
    # 4|g2|² = 1+V^8+V²(1-V²+e)²-2V^4, where e=4|g1|²-2.
    # The e=0 part is at most 9/8; its excess is bounded by 2|e|+e².
    eps=max(abs(4*r*r-2) for r in modulus_box)
    bound=sqrt(9/8+2*eps+eps**2)/2
    assert bound<modulus_box[0]
    return dict(sharp_overlaps=[.5,.5],sharp_levels=[.5,.5,2.],
                isolated_extreme_example_overlaps=[abs(z) for z in g],
                maximum_second_overlap_at_exact_balance=3/(4*sqrt(2)),
                maximum_second_overlap_over_lab_moduli=bound)


def certify_birth_domain(n_target,w_target,v_upper,c_lower):
    pending=[(F(0),v_upper,c_lower,F(1))]
    excluded=0
    while pending:
        vl,vh,cl,ch=pending.pop()
        low_sq=0 if cl<=0<=ch else min(cl**2,ch**2)
        c2l,c2h=2*low_sq-1,2*max(cl**2,ch**2)-1
        def product_bound(al,ah,bl,bh):
            terms=[a*b for a in (al,ah) for b in (bl,bh)]
            return min(terms),max(terms)
        nl,nh=product_bound(2*vl**4,2*vh**4,c2l,c2h)
        wl,wh=product_bound(vl**2+vl**4,vh**2+vh**4,c2l,c2h)
        a,b=product_bound(4*vl,4*vh,cl,ch)
        c,d=product_bound(2*vl+2*vl**5,2*vh+2*vh**5,cl,ch)
        nlo=(3+2*vl**2+a+vl**8+nl)/4
        nhi=(3+2*vh**2+b+vh**8+nh)/4
        wlo=(1+vl**6+c+wl)/8
        whi=(1+vh**6+d+wh)/8
        if nhi<n_target[0] or nlo>n_target[1] or whi<w_target[0] or wlo>w_target[1]:
            excluded+=1
            continue
        assert max(vh-vl,ch-cl)>F(1,10**7), "Inconclusive box"
        if vh-vl>=ch-cl:
            m=(vh+vl)/2
            pending.extend([(vl,m,cl,ch),(m,vh,cl,ch)])
        else:
            m=(ch+cl)/2
            pending.extend([(vl,vh,cl,m),(vl,vh,m,ch)])
    return excluded


def unequal_birth(target,errors):
    # Keep the three positive response eigenvalues, but drop cyclic symmetry and
    # balance. Two invariants are enough to compare the whole spectrum at trace 3.
    roots=normalized_root_bounds(target,errors)
    sides=list(zip(*roots,strict=True))
    n_target=[(sum(x*x for x in side)-3)/2 for side in sides]
    w_target=[(x*y*z+n-1)/2 for (x,y,z),n in zip(sides,n_target,strict=True)]
    excluded=certify_birth_domain(n_target,w_target,F(1),F(2,3))
    all_phases=certify_birth_domain(n_target,w_target,F(3,4),F(-1))
    max_visibility=iv.exp(-1/(2*iv.sqrt(3)))
    assert max_visibility.b<iv.mpf('0.75')
    # Independent direct Weyl-overlap calculation on every unit hexagon of
    # the complete registered Level 1 chart tests the variance convention.
    chart=phase.level1_chart()
    vacuum=phase.Vacuum(chart)
    checks=[]
    for i in range(chart.Fn):
        column=chart.column(i)
        if chart.area[i]!=1 or sum(x*x for x in column)!=6:
            continue
        kick=[(tuple(-3*x for x in column),0)]
        visibility=vacuum.visibility(chart,[],kick,18)
        assert abs(visibility-exp(-float(vacuum.P[i,i])/4))<1e-13
        assert visibility<float(max_visibility.b)
        checks.append(visibility)
    assert len(checks)==11
    data=3*np.sqrt(target)/np.sqrt(target).sum()
    want=np.array([(data@data-3)/2,np.prod(data)])
    def matrix(parameters):
        v,theta=parameters
        g=(1+v*np.exp(1j*theta))/2
        h=(1+v**4*np.exp(2j*theta))/2
        return np.array([[1,g,h],[g.conjugate(),1,g],[h.conjugate(),g.conjugate(),1]])
    def residual(parameters):
        G=matrix(parameters)
        return np.array([2*abs(G[0,1])**2+abs(G[0,2])**2,np.linalg.det(G).real])-want
    fitted=root(residual,[.75,1.],tol=1e-12)
    assert fitted.success and np.max(abs(residual(fitted.x)))<1e-13
    levels=np.linalg.eigvalsh(matrix(fitted.x))
    ratios=(levels/levels[0])**2
    assert np.allclose(ratios,np.array(target)/target[0],atol=1e-8,rtol=1e-12)
    return dict(excluded_visibility=[0,1],excluded_cosine=["2/3","1"],
                rational_rectangles_excluded=excluded,excluded_abs_phase_radians_up_to=np.arccos(2/3),
                all_phase_exclusion=dict(visibility=[0,'3/4'],cosine=[-1,1],
                                         rational_rectangles_excluded=all_phases,
                                         c5_hexagon_visibility_ceiling=float(max_visibility.b),
                                         level1_hexagons=len(checks),level1_visibility_range=[min(checks),max(checks)]),
                fitted_visibility=float(fitted.x[0]),fitted_phase=float(fitted.x[1]),
                fitted_ratios=ratios.tolist())


def return_test(charges):
    swaps=[]
    native=charges["replay"]["charged"]
    for k in range(3):
        s=np.zeros((3,3),dtype=int)
        for col,row in enumerate(native):
            s[row["transposition_outputs"][k],col]=1
        assert np.array_equal(s,s.T) and np.array_equal(s@s,np.eye(3))
        swaps.append(s)
    h=sum((np.eye(3)-s)/2 for s in swaps)
    cycle=np.roll(np.eye(3),1,axis=0)
    assert np.array_equal(h,np.eye(3)-(cycle+cycle.T)/2)
    def read(c):
        moments=[np.diag(np.linalg.matrix_power(c,k)) for k in range(1,4)]
        assert all(np.allclose(m,m[0]) for m in moments)
        a,p2,p3=[m[0].real for m in moments]
        u=(p2/a**2-1)/2
        v=(p3/a**3-3*p2/a**2+2)/2
        assert np.allclose(np.poly(np.linalg.eigvalsh(c)/a-1),[1,0,-3*u,-2*v],atol=1e-13)
        return dict(moments=[a,p2,p3],u=u,v=v,levels=np.linalg.eigvalsh(c).round(13).tolist())
    # A nonzero chiral return on exactly the same readout. The test sets this complex link.
    b=(3+2j)/10
    c=np.eye(3)+b*cycle+b.conjugate()*cycle.T
    positive=read(c)
    assert abs(positive["u"]-abs(b)**2)<1e-13 and abs(positive["v"]-(b**3).real)<1e-13
    rephase=np.diag(np.exp(1j*np.array([.13,-.41,.92])))
    gauge=read(rephase@c@rephase.conj().T)
    for name in ("moments","u","v","levels"):
        assert np.allclose(positive[name],gauge[name])
    return dict(equal_odd_exchange=read(h),quiet_comparison=read(np.eye(3)),planted_control=positive)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("faces",type=Path)
    parser.add_argument("charge",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    old=json.loads((HERE.parent/"readings.json").read_bytes())
    faces=json.loads(args.faces.read_bytes())
    charge=json.loads(args.charge.read_bytes())
    assert faces["manifest_sha256"]==charge["manifest_sha256"]==old["archive"]["manifest_sha256"]
    target=old["pdg_2026_rest_energies_MeV"]
    errors=old["pdg_2026_quoted_errors_MeV"]
    lab=benchmark(target,errors)
    gaussian=gaussian_limit(target,errors)
    winding=winding_comparison(target,errors)
    result=dict(manifest_sha256=faces["manifest_sha256"],census_sha256=faces["census_sha256"],
                catalogue_sha256=faces["catalogue_sha256"],full_face_record_sha256=sha256(args.faces.read_bytes()).hexdigest(),
                benchmarks=lab,field=field_test(faces,lab),winding=winding,
                gaussian=gaussian,weak_single=weak_pulse_comparison(old["archive"]),
                intact_birth=intact_birth(charge,gaussian["empirical_link_modulus_box"],winding),
                unequal_intact_birth=unequal_birth(target,errors),
                return_comparison=return_test(charge),same_stock=charge)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
