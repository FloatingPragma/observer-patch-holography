"""End-to-end tests using the released detector packets and public pulses."""
import json

import numpy as np
import pytest

from ..chime import ports
from ..unison_dwell.read import receive
from . import ruler
from .law import HERE


@pytest.mark.parametrize("key",["L1-6092","L2-7093"])
def test_directional_prediction_from_original_ports(key):
    d = ruler.sample(key)
    for i,(z,labels) in enumerate(zip(d["z"],d["labels"],strict=True)):
        W = np.eye(5)
        for p,t in zip(labels,z,strict=True):
            W = ports.pulse(p,t)@W
        y = np.exp(.5j*sum(z))*np.trace(W[3:,3:])
        assert y == pytest.approx(2*d["x"][i]@d["n"][i],abs=2e-14)
    for k in ("n","x"):
        np.testing.assert_allclose(np.linalg.norm(d[k],axis=-1),1.,atol=2e-14,rtol=0)


def test_blind_settings_and_held_detector(monkeypatch):
    key = "L1-7092"
    d = ruler.sample(key)
    info,tape,signs,receipts = receive(HERE/"records"/key)
    tape["rate"] = np.zeros_like(tape["rate"])
    monkeypatch.setattr(ruler,"receive",lambda _: (info,tape,signs,receipts))
    bad = ruler.sample(key)
    for k in ("n","x","ids","labels","phase"):
        np.testing.assert_array_equal(d[k],bad[k])
    assert np.all(bad["y"]==0)
    assert ruler.panel(bad)["gain"]["no_signal"][0] < 0


def test_panels():
    results = ruler.run()
    book = json.loads((HERE/"ruler.json").read_text())
    for group,count in (("L1",120),("L2",600),("shorter",450)):
        panel = results[group]
        assert panel["count"]==count
        assert len(panel["unconstrained"]["singular"])==16
        assert panel["rank3_expected_lower"] > 0
        for k,v in panel["gain"].items():
            assert v == pytest.approx(book[group]["gain"][k],abs=1e-9)
    assert results["L1"]["gain"]["omit_1"][0]<0
    assert 0<results["shorter"]["gain"]["omit_3"][0]<1
