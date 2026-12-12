"""Compare path amplitudes, then check the two dark exits by finite differences."""
from fractions import Fraction as F
from functools import cache
import pytest

from .measure import EDGES, RULES, Rig, get_source, run, weight


@cache
def native():
    return get_source()[0]


# Remove Y-Q. Every other edge, including the source, is now a bridge.
TREE = {0,1,2,3,5,6}


def component(edge):
    reached = {EDGES[edge][0]}
    for _ in range(7):
        for k in TREE-{edge}:
            if reached.intersection(EDGES[k]):
                reached.update(EDGES[k])
    assert EDGES[edge][1] not in reached
    return reached


def dress(bank, base, other):
    cuts={k:component(k) for k in TREE}
    difference={p:other.q[p]-base.q[p] for p in base.q}
    def shift(x,k):
        if k not in cuts:
            return 0
        return sum(difference[x[i]]-(difference[6] if i==0 else 0) for i in cuts[k])
    return {(x,tuple(f[k]+shift(x,k) for k in range(7)),coin,flag):a
            for (x,f,coin,flag),a in bank.items()}


@pytest.mark.collider
def test_tree_full_amplitude_record():
    base=Rig(native(),'registered')
    for name in RULES:
        other=Rig(native(),name)
        bank=base.source((0,2))
        variant=other.source((0,2))
        assert dress(bank,base,other)==variant
        # Overlap two loads, including moves that change the order of the products.
        for gate in (0,6,5,1,2,3,6,0,1,5):
            bank=base.gate(bank,gate,-1)
            variant=other.gate(variant,gate,-1)
            assert dress(bank,base,other)==variant
    # Add the missing chord and take two paths to a common output.
    assert base.circuit()['P_D']!=Rig(native(),'shifted').circuit()['P_D']


@pytest.mark.collider
def test_two_dark_exits_by_differences():
    for name,(u,l) in RULES.items():
        rig=Rig(native(),name)
        for support in [(0,),(-3,0,3),(0,F(3,2)),(0,1,2,4)]:
            row=rig.both(opening=support)
            points={z+b for z in support for b in (0,u,l,u+l)}
            def delta(x):
                return (x in support)-(x-u in support)-(x-l in support)+(x-u-l in support)
            expected=F(sum(weight(delta(x)) for x in points),16*len(support))
            assert F(row['both_dark'])==expected
            assert (expected==0 and F(row['first_dark'])>0)==((u==0) != (l==0))


@pytest.mark.collider
def test_controls():
    r=run()
    assert r['controls']['two_term_halves']['P_D']=='3/4'
    assert r['controls']['both_halves']['both_dark']=='1/8'
    assert r['controls']['both_copied']['both_dark']=='1/4'
    assert r['controls']['reversed']['P_D']=='1/4'
    assert r['controls']['path_copy']['P_D']=='1/2'
    for name,(u,l) in RULES.items():
        x=r['rules'][name]
        assert x['weak_flip_at_A']==('1' if u==l else '1/2')
        assert x['load_flip_at_P']==('1' if u==0 else '1/2')
        assert x['dressed_at_P']=='1'
