import json,math
from pathlib import Path
import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...row_30.native_record.routing import route
from .__main__ import (source,preparation,structural_audit,source_frame,probabilities,
                       velocity_square,inertia_interval)

HERE=Path(__file__).resolve().parent


def test_actual_held_source_both_signs_and_unchanged_cooled_donor():
    for s in (.12,.3,math.sqrt(2)):
        bank,summary=source(s)
        expected=np.zeros((2,4,4));expected[:,1,2]=.25;expected[:,2,1]=.25
        np.testing.assert_allclose(bank,expected,atol=2e-13)
        assert summary['full_generator_commutator']<1e-12
        assert abs(summary['same_source_Coulomb_marker_excess'])<1e-12
        m,values,h=source_frame(s)
        np.testing.assert_allclose(law.SECTORS[0]@m,m,atol=1e-14)


def test_all_native_preparation_routes_and_original_splitter_gain():
    for level in range(3):
        p=preparation(level);guide=route(level);data=set(p['A']+p['B']);labels0=list(range(guide['board'].n))
        for item in p['native_transposition_catalogue'].values():
            labels=labels0.copy();a,b=item['logical']
            for u,v in item['primitive_swaps']:
                assert v in guide['board'].neighbours[u]
                assert (labels[u] in data)!=(labels[v] in data)
                labels[u],labels[v]=labels[v],labels[u]
            assert labels[a]==b and labels[b]==a
            assert all(labels[x]==x for x in data-{a,b})
        assert abs(math.prod(g['plus_probability_given_earlier_success'] for g in p['gates'])-1/len(p['A']))<1e-14


def test_local_unresolved_polarizers_preserve_the_actual_spatial_phase():
    # Full physical 6^3 tensor calculation; a site-resolving read would
    # instead destroy the off-diagonal records checked here.
    m,values,h=source_frame(.3);e=m[:,1];f=m[:,2];rail=(m[:,0]+m[:,2])/math.sqrt(2)
    filt=np.outer(e,e.conj())+np.outer(rail,rail.conj());q=.79;n=3
    incoming=np.zeros(6**n,complex);expected=np.zeros_like(incoming)
    for j in range(n):
        vin=np.array([1.+0j]);vout=vin.copy()
        for k in range(n):
            vin=np.kron(vin,f if j==k else e);vout=np.kron(vout,rail if j==k else e)
        incoming+=np.exp(1j*q*j)*vin/math.sqrt(n)
        expected+=np.exp(1j*q*j)*vout/math.sqrt(n)
    actual=np.kron(np.kron(filt,filt),filt)@incoming
    np.testing.assert_allclose(actual,expected*np.vdot(rail,f),atol=1e-13)
    assert abs(np.linalg.norm(actual)**2-.5)<1e-13


def test_independent_rail_precession_and_native_operator_reduction():
    # Reconstruct from a simple unitary and independent Bloch current, not
    # from producer velocity estimates or a preselected positive-band ray.
    for gamma in (.0625,.25,.880436706):
        C=np.array([[math.cos(gamma),1j*math.sin(gamma)],[1j*math.sin(gamma),math.cos(gamma)]])
        for q in (.196,.78,-.39):
            U=np.diag([np.exp(-1j*q),np.exp(1j*q)])@C
            eps=math.acos(math.cos(gamma)*math.cos(q));a=(math.cos(gamma)*math.sin(q)/math.sin(eps))**2
            corrs=[]
            for n in (3,6):
                un=np.linalg.matrix_power(U,n);p=(abs(un)**2/2).ravel()
                corr=p[0]+p[3]-p[1]-p[2]
                corrs.append(corr)
                assert abs(corr-(a+(1-a)*math.cos(2*n*eps)))<1e-12
            v=velocity_square({'correlation_interval_99':[corrs[0]-1e-7,corrs[0]+1e-7]},
                              {'correlation_interval_99':[corrs[1]-1e-7,corrs[1]+1e-7]})
            lo,hi=inertia_interval([q-1e-8,q+1e-8],v)
            assert lo<math.tan(gamma)<hi
    for level in range(3):assert structural_audit(level,.3)['max_native_operator_residual']<1e-11


def test_every_original_start_and_lightness_bound_in_final_records():
    r=json.loads((HERE/'results.json').read_text())
    for levels in r['labs'].values():
        for level,data in levels.items():
            for cohort in data['cohorts'].values():
                for panel in cohort['panels'].values():
                    for tag in ('first','second'):
                        b=panel[tag]
                        assert sum(sum(row) for row in b['launch_terminal_rail_counts'])+sum(s['count'] for s in b['terminal_stops'])==b['original_starts']
                    for b in panel['spatial_phase']['banks'].values():
                        assert sum(b['draws'])+sum(s['count'] for s in b['terminal_stops'])==b['original_starts']
            if level=='2':assert max(v[1] for v in data['same_rod_time_inertial_mass_ratio_intervals_99'].values())<1/19
            assert data['controls']['position_read_spatial_fringe']['q_interval_99'] is None
            if level=='2':
                assert min(p['ratio_to_fixed_reference_interval_99'][0] for p in data['controls']['same_weak_source_eight_native_turns']['panels'].values())>3.56
