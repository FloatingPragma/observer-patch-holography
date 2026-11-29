import gzip
import json
import numpy as np

from .headline import HERE, decode
from .measure import mixed_contact


def test_joint_axes_survive_a_real_mixed_service_and_a_tracial_replacement():
    v=np.array([1.,1.,-1.])/np.sqrt(3)
    h=np.array([0.,1.,0.])
    z=np.array([1.,2.,0.])/np.sqrt(5)
    for erase,x in ((False,abs(v@z)**2),(True,1/3)):
        p,s=mixed_contact(v,h,z,(0,1),erase)
        assert np.allclose(p.sum((2,3,4)),[[0,.25,.25,0],[0,.25,.25,0]])
        assert abs(p[:,:,1].sum()-(1-x)/2)<1e-13
        assert abs(p[:,:,:,1,1].sum()-x)<1e-13
        assert np.allclose(s.sum((0,1)),[(1-x)/2,x,(1-x)/2])


def test_matched_appointments_agree_with_the_independent_sphere_return_reader():
    with gzip.open(HERE/"counts.json.gz","rt") as f:
        data=decode(json.load(f))
    with gzip.open(HERE.parents[1]/"row_04/sphere_coincidence/counts.json.gz","rt") as f:
        source=json.load(f)
    for key,r in data["sources"].items():
        for stop in r["arms"]["native"]:
            for station,new in enumerate(stop["stations"]):
                old=source["panels"][key][f"native/{stop['tick']}"][1-station]
                assert abs(sum(old[9:18])/sum(old)-new["joint_charge_changed_orientation"])<.006
    assert data["summary"]["charged_angle_survivors_360"]==0
