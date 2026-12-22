"""Deterministic all-edge control; no random-offer average and no new source."""
import argparse
import json,math
from pathlib import Path
import numpy as np
from scipy.linalg import eig
from scipy.sparse.csgraph import shortest_path
from model.executable_model import carrier
from .bulk import STEP,gamma
HERE=Path(__file__).resolve().parent


def sweep(edges,ph):
    n=len(ph)
    running=np.eye(n,dtype=complex)
    for service,(a,b) in enumerate(edges,1):
        # Interaction picture avoids applying the entire static diagonal at
        # every service. The phase ratio is the actual accumulated field time.
        q=np.exp(1j*service*(ph[b]-ph[a]))
        x,y=running[a].copy(),running[b].copy()
        running[a]=(1+STEP/2)*x-STEP*q*y/2
        running[b]=(1+STEP/2)*y-STEP*q.conjugate()*x/2
    ret=np.exp(1j*len(edges)*ph)[:,None]*running
    assert np.linalg.norm(ret.conj().T@ret-np.eye(n))<7e-13
    return ret


def run():
    source=json.loads((HERE/'results.json').read_text())
    report={}
    for board in (carrier.cell(),carrier.federation(0)):
        data=source['boards'][str(board.cells)]
        ed=board.seams
        r=shortest_path(board.adjacency(),indices=0,unweighted=True).astype(int)
        zero=np.zeros(board.n)
        free=sweep(ed,zero)
        assert np.linalg.norm(free@np.ones(board.n)-1)<4e-13
        fr=np.linalg.eigvals(free)
        nonzero=np.angle(fr[np.abs(fr-1)>1e-8])%(2*np.pi)
        cut=float(max(nonzero)-2*np.pi)
        assert len(nonzero)==board.n-1
        near=float(min(nonzero))
        gap_windows={}
        for lab in ('ideal','311823','311857'):
            if lab=='ideal':
                ph=-gamma(np.sqrt(2)*np.array(data['source_profile']))
                mean=np.full(board.n,-float(gamma(np.sqrt(2)/board.n)))
            else:
                def decode(label):
                    book=data['labs'][lab][label]
                    s=np.sqrt(np.maximum(0,(4*np.asarray(book['ABminus'],dtype=float)
                                             -2*np.asarray(book['AAminus'],dtype=float))/source['pilot_pairs_per_public_bank']))
                    return -gamma(s)
                ph,mean=decode('source_booking'),decode('uniform_booking')
            # Choose a harmless shared frame close to zero, then measure the
            # actual uniform-source edge in this frame on the finite station.
            frame=float(mean.mean())
            comparator=sweep(ed,mean-frame)
            ur=np.linalg.eigvals(comparator)
            near_zero=ur[np.argmin(abs(ur-1))]
            reference=float(np.angle(near_zero))
            uf=np.angle(ur*np.exp(-1j*reference))%(2*np.pi)
            keep=np.abs(ur-near_zero)>1e-8
            floor=float(max(uf[keep])-2*np.pi)
            upper=float(min(uf[keep]))
            assert abs(floor-cut)<.01 and abs(upper-near)<.01
            relative=sweep(ed,ph-frame)
            u,v=eig(relative,check_finite=False)
            phases=np.angle(u*np.exp(-1j*reference))%(2*np.pi)-2*np.pi
            sel=np.flatnonzero((phases>floor+1e-9)&(phases<-1e-9))
            sel=sel[np.argsort(phases[sel])]
            bound=float(len(ed)*np.max(abs(ph-mean)))
            assert 2*bound < -floor
            # Perturbing each diagonal continuously from the uniform source to
            # the central one can move any lifted sweep eigenphase by at most
            # E times its sitewise norm. The far free edge of the same circle
            # must not be mistaken for the lower dispersive branch.
            low=sel[phases[sel]>=-bound-1e-10]
            other=sel[phases[sel]<=floor+bound+1e-10]
            assert len(low)+len(other)==len(sel)
            modes=[]
            rng=np.random.default_rng([781,board.n,int(lab) if lab!='ideal' else 103])
            for k in low[:8]:
                w=v[:,k];prob=abs(w)**2
                q=np.bincount(r,weights=prob)
                assert np.linalg.norm(relative@w-u[k]*w)<4e-13
                row={'phase':float(phases[k]),'mean_geodesic_radius':float(r@prob),
                     'core_mass':float(prob[0]),'ipr':float(prob@prob),'address_mass_by_shell':q.tolist()}
                if lab!='ideal':
                    n=2**27
                    row['fresh_mode_radius_counts']=rng.multinomial(n,q/q.sum()).tolist()
                    for name,e in [('first_edge',ed[0]),('other_edge',ed[len(ed)//2])]:
                        a,b=e;f=np.exp(1j*(ph-frame))*w
                        z=STEP*(f[a]-f[b])/2
                        f[a]+=z;f[b]-=z
                        after=np.bincount(r,weights=abs(f)**2)
                        accepted=int(rng.binomial(n,1/64))
                        row[name]=rng.multinomial(accepted,after/after.sum()).tolist()+[n-accepted]
                        assert max(abs(np.array(row[name][:-1])/accepted-after))<.0017
                modes.append(row)
            gap_windows[lab]={'negative_free_gap':[floor,0.],'next_positive_free_phase':upper,
                    'measured_uniform_reference_phase_in_shared_frame':reference,'all_negative_gap_modes':len(sel),
                    'source_phase_motion_cap':bound,'all_gap_phases':phases[sel].tolist(),
                    'low_branch_count':len(low),'other_edge_count':len(other),'lowest_gap_modes':modes}
        if board.n==12:
            h=np.array(data['source_profile']);f=-gamma(np.sqrt(2)*h)+gamma(np.sqrt(2)/board.n)
            direct=np.eye(board.n,dtype=complex)
            for a,b in ed:
                dif=(np.eye(board.n)[a]-np.eye(board.n)[b])/np.sqrt(2)
                direct=(np.eye(board.n)+STEP*np.outer(dif,dif))@np.diag(np.exp(1j*f))@direct
            assert np.linalg.norm(direct-sweep(ed,f))<1e-13
        # This terminal cohort is driven only through actual successful words.
        # The draw can equivalently be made by independent successive thinning.
        rng=np.random.default_rng([9199,board.n]);live=2**35;surv=[live]
        for _ in ed:
            live=int(rng.binomial(live,1/64));surv.append(live)
        report[str(board.cells)]={'sites':board.n,'services':len(ed),'raw_sweep_original_starts':2**35,
            'survived_after_each_edge':surv,'complete_sweep_log10_probability':-len(ed)*math.log10(64),
            'free_adjacent_gap':[cut,0.],'free_smallest_positive':near,'source_runs':gap_windows}
    return report


def compare(rebuilt,archived,path=()):
    """Count records are exact. Permit ordinary cross-BLAS spectral roundoff."""
    if type(rebuilt) is not type(archived):
        raise ValueError(f'type changed at {path}')
    if isinstance(archived,dict):
        if rebuilt.keys()!=archived.keys():raise ValueError(f'keys changed at {path}')
        for k in archived:compare(rebuilt[k],archived[k],path+(k,))
    elif isinstance(archived,list):
        if len(rebuilt)!=len(archived):raise ValueError(f'length changed at {path}')
        for k,(x,y) in enumerate(zip(rebuilt,archived,strict=True)):compare(x,y,path+(str(k),))
    elif isinstance(archived,float):
        if not math.isclose(rebuilt,archived,rel_tol=1e-10,abs_tol=1e-11):
            raise ValueError(f'floating result changed at {path}: {rebuilt}, {archived}')
    elif rebuilt!=archived:
        raise ValueError(f'exact record changed at {path}: {rebuilt}, {archived}')


if __name__=='__main__':
    from .__main__ import rounddata
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group()
    g.add_argument('--write',action='store_true');g.add_argument('--check',action='store_true')
    a=p.parse_args();f=HERE/'fixed_calendar.json'
    d=rounddata(run())
    text=json.dumps(d,indent=1)+'\n'
    if a.write:f.write_text(text)
    else:
        try:compare(d,json.loads(f.read_text()))
        except ValueError as error:raise SystemExit(str(error)) from None
    for k,b in d.items():
        m=b['source_runs']['ideal']['lowest_gap_modes']
        print(k,b['source_runs']['ideal']['low_branch_count'],[(x['phase'],x['mean_geodesic_radius']) for x in m[:5]])
