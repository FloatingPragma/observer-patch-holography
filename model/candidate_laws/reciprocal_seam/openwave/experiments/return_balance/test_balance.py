"""Independent overlap law, alternative charge families and negative controls."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("return_measure", HERE/"measure.py")
m = module_from_spec(spec)
spec.loader.exec_module(m)
data = json.loads((HERE/"readings.json").read_bytes())


def expectation(a,b,width):
    """Real overlap of a length-width uniform packet and its translate."""
    def k(d):
        d = F(d)
        if d.denominator != 1:
            return F(0)
        return max(F(0),1-abs(d)/width)
    x,y,xy = k(a),k(b),(k(a+b)+k(a-b))/2
    return [(1+s*x+t*y+s*t*xy)/4 for t,s in product((1,-1),repeat=2)]


@pytest.mark.parametrize("width", [1,13])
def test_exact_probabilities(width):
    r = data["widths"][str(width)]
    for name,table in m.RULES.items():
        q = [F(x,2) for x in (table if len(table)==7 else (*table,table[4]+table[5]))]
        computed = [expectation(k*(q[a]-q[b]),n*(q[c]-q[d]),width)
                    for (a,b,c,d),k,n in m.SETTINGS]
        frozen = json.loads(json.dumps(m.decode(computed), default=str))
        if name=="deployed":
            assert computed == [[F(x) for x in row] for row in r["order"]]
            assert frozen == r["decoded"]
        else:
            assert frozen == r["controls"][name]
    assert not r["controls"]["record_path"]["matches"]


def test_gap_without_neutral_label():
    for u,l in product(range(-8,9),repeat=2):
        for width in (1,3,13,29):
            d = F(u+l,3)
            gap = F(u-l,3)
            z = m.parent_gap(expectation(d,gap,width),expectation(2*d,2*gap,width))
            assert z["whole"] == (u*l==0 and u+l!=0)
            assert (z["witness"]==0) == (abs(d)==abs(gap))


def test_matching_preparation_matters():
    # Unequal displacements 3 and 1. A broad first and sharp second preparation
    # can give a false null, even with a nonzero signal at both arms.
    assert m.parent_gap(expectation(3,1,6),expectation(6,2,1))["whole"]
    assert not m.parent_gap(expectation(3,1,6),expectation(6,2,6))["whole"]


def test_order_checks():
    cases = list(m.setup(data["rings"][0]))[-16:]
    results = [m.variant(c,m.RULES["deployed"]) for c in cases]
    results[7]["end"][4] = 1
    with pytest.raises(ValueError, match="bystander"):
        m.read_cases(cases,results,1)
    with pytest.raises(ValueError, match="probability"):
        m.parent_gap([1,-1,1,0], [1,0,0,0])
    with pytest.raises(ValueError, match="incompatible gap"):
        m.parent_gap([1,0,0,0], [0,0,0,1])


def test_all_signed_cut_classes():
    for total,weak in product(range(-15,16),repeat=2):
        a = weak-F(total,3)
        assert (a.denominator==1)==(total%3==0)
        assert min(abs(a-F(1,2)),abs(a+F(1,2)))>=F(1,6)
        assert abs(a-(1-a))>=F(1,3)


def test_same_integer_link_alphabet():
    for a,b,target in (("twice_gain","integer_halves",F(3,2)),
                       ("fourfold","integer_quarters",F(1))):
        x,y = (m.RULES[name] for name in (a,b))
        assert all(v%2==0 for v in x+y)
        assert x[:4]==y[:4] and sum(x[4:])==sum(y[4:])
        controls=data["widths"]["1"]["controls"]
        assert F(controls[a]["weak"]["witness"])==0
        assert F(controls[b]["weak"]["witness"])==target


def test_all_strict_terms():
    terms = data["collider"]["births"]
    assert len(terms)==24
    for ring in data["rings"]:
        for start in ([0,6],[6,0]):
            section=[b for b in terms if [b["a"],b["b"]]==ring[2:4] and b["opening"]==start]
            assert len(section)==4 and all(abs(b["amp2"])==1 for b in section)
            assert sorted(b["order"] for b in section)==[[4,5],[4,5],[5,4],[5,4]]


def test_reversed_double_requires_an_absolute_test():
    for width in ("1","13"):
        r=data["widths"][width]
        assert r["decoded"]["direct"]["whole"]
        rev=r["controls"]["reversed_double"]
        assert rev["weak"]==r["decoded"]["weak"]
        assert not rev["direct"]["whole"]
        assert r["controls"]["relabelled"]["direct"]["whole"]


def test_unequal_shift_control_and_all_permutations():
    for d,u,l in product(range(-2,3),repeat=3):
        for width in (1,13):
            probes=[expectation(0,0,width)]*7
            probes.extend([expectation(d-u,l,width),expectation(d-l,u,width),
                           expectation(d,u-l,width),expectation(2*d,2*(u-l),width)])
            r=m.decode(probes)
            assert r["direct"]["whole"]==(d!=0 and sorted([u,l])==sorted([d,0]))


def test_terminal_mask_class():
    path = spec_from_file_location("service_selection", HERE/"selection.py")
    s = module_from_spec(path)
    path.loader.exec_module(s)
    base = s.masks([0,4,4,4,0,-12,-12])
    for u in range(-20,21):
        other=s.masks([0,4,4,4,u,-12-u,-12])
        assert (base==other)==(u!=-6)
    with pytest.raises(ValueError,match="inconsistent"):
        s.reduce_rows([[1,0,0,0,0,0,1],[1,0,0,0,0,0,0]])
