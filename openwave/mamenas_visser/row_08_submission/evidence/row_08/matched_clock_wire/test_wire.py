import math
import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import federation
from ..particle_hole.__main__ import references
from .__main__ import SWAP,compile_wire,source_fates,full_fates,coherent_rows,operator_audit


def test_full_unknown_entangled_payload_in_both_native_signs():
    # Independent unknown source/ancilla columns, not just native clock rays.
    rng=np.random.default_rng(858091)
    for b in (0,1):
        state=np.zeros((6,6,5),complex)
        state[3*b:3*b+3,3*(1-b):3*(1-b)+3]=rng.normal(size=(3,3,5))+1j*rng.normal(size=(3,3,5))
        state=state.reshape(36,5);state/=np.linalg.norm(state)
        for sign in (1,-1):
            out=(np.eye(36)+sign*SWAP)@state/2
            stay=np.kron(law.SECTORS[b],law.SECTORS[1-b])@out
            move=np.kron(law.SECTORS[1-b],law.SECTORS[b])@out
            np.testing.assert_allclose(stay,state/2,atol=1e-14)
            np.testing.assert_allclose(move,sign*SWAP@state/2,atol=1e-14)
            np.testing.assert_allclose([np.linalg.norm(stay)**2,np.linalg.norm(move)**2],[.25,.25])


def test_geometry_exact_matched_clocks_and_every_failure_prefix():
    for level in range(3):
        board=federation(level)
        for src in (0,1):
            g=compile_wire(level,src);labels=list(range(board.n));data={src,g['target']}
            for j,(a,b) in enumerate(g['primitive_swaps']):
                assert b in board.neighbours[a]
                assert (labels[a] in data)!=(labels[b] in data)
                assert g['timeout_prefix_locations'][j]['payload_position']==labels.index(src)
                labels[a],labels[b]=labels[b],labels[a]
            assert labels[g['target']]==src and labels[src]==g['target']
            assert all((labels[p] in data)==(p in data) for p in range(board.n))
            assert tuple(p%12 for p in g['matched_clock_edge'])==(0,1)
            assert abs(sum(g['terminal_probabilities'])-1)<1e-14
    assert max(v for v in operator_audit().values() if isinstance(v,float))<1e-12


def test_original_denominators_cold_neutral_and_no_wire_controls():
    source=source_fates()
    assert abs(sum(r['probability'] for r in source)-1)<1e-12
    for ref in np.ndindex(2,3,2,3):
        assert abs(sum(r['probability'] for r in source if r['reference']==list(ref))-1/36)<1e-12
    cold=[r for r in source if r['charged_pair_input'] and r['charge_restored'] and r['source_clock_excess']==0]
    assert abs(sum(r['probability'] for r in cold)-1/1296)<1e-12
    neutral=[r for r in source if r['dispatch'] and not r['charged_pair_input']]
    assert abs(sum(r['probability'] for r in neutral)-1/324)<1e-12
    for level in range(3):
        rows,p,q=full_fates(level)
        assert abs(p[q].sum()-compile_wire(level,0)['complete_probability']/324)<1e-12
        for row,ok in zip(rows,q):
            if ok:
                s=source[row['source_fate']]
                assert row['source_excess']==0 and row['spare_or_corridor_excess']==0
                assert row['receiver_excess']==s['source_clock_excess']>0
        assert all(row['receiver_excess']==0 for row in full_fates(level,False)[0])


def test_actual_first_source_phase_survives_and_dephased_control_loses_it():
    for b in (0,1):
        gap=references()[1][b][1]
        for turn in (True,False):
            z=[]
            for axis in ('X','Y'):
                rows=coherent_rows(b,axis,turn)
                p=[sum(r['probability'] for r in rows if r['fate']=='complete' and r['source_sign']==1 and r['receiver_outcome']==j) for j in range(3)]
                z.append((p[0]-p[1])/sum(p))
            np.testing.assert_allclose(z,[math.cos(gap),-math.sin(gap)] if turn else [1,0],atol=1e-12)
        for axis in ('X','Y'):
            rows=coherent_rows(b,axis,dephase=True)
            p=[sum(r['probability'] for r in rows if r['fate']=='complete' and r['receiver_outcome']==j) for j in range(2)]
            assert abs(p[0]-p[1])<1e-12
