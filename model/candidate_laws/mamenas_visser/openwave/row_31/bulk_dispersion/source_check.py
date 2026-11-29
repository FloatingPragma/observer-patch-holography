"""Independent four-qutrit gate and direct whole-board Green reconstruction."""
from pathlib import Path
import json,math
import numpy as np
from scipy.optimize import brentq
from model.executable_model import carrier
from model.candidate_laws.mamenas_visser import candidate as law

HERE=Path(__file__).resolve().parent


def gate():
    i3=np.eye(3)
    generator=law.generators(*law.port_vectors())
    native=law.seam_terms(generator[0],generator[1])
    theta=law.THETA/2
    def u(s):
        return law.seam_unitary(native,s)[:3,:3].real
    s=brentq(lambda x:(np.trace(u(x))-1)/2-math.cos(theta),0,math.sqrt(2),xtol=1e-14)
    w=u(s)
    axis=np.array([w[2,1]-w[1,2],w[0,2]-w[2,0],w[1,0]-w[0,1]])
    axis/=np.linalg.norm(axis)
    v=i3[np.argmin(abs(axis))]
    first=v-axis*(v@axis)
    first/=np.linalg.norm(first)
    a,b,m=first,np.cross(axis,first),axis
    output=[]
    # Four actual input registers, live data pair followed by fresh decoder B and A.
    for l,r in ((a,b),(m,b),(a,m)):
        x=np.einsum('i,j,k,l->ijkl',l,r,b,a)
        x=(x-x.swapaxes(0,1))/2
        x=np.einsum('xi,yj,ijkl->xykl',w,w,x)
        x=(x-x.swapaxes(0,2))/2
        x=(x-x.swapaxes(1,3))/2
        x=np.einsum('ijkl,k,l->ij',x,b,a)
        read=np.array([a@x@b,m@x@b,a@x@m])
        assert abs(np.vdot(x,x)-np.vdot(read,read))<2e-14
        output.append(read)
    table=8*np.array(output).T
    np.testing.assert_allclose(table,[[1,0,0],[0,math.cos(theta),-math.sin(theta)],
            [0,math.sin(theta),math.cos(theta)]],atol=3e-14)
    phase=np.diag([1,1,1j])
    outphase=np.diag([1,np.exp(1j*theta),-1j*np.exp(1j*theta)])
    transfer=outphase@table@phase
    odd=np.array([0,1,-1])/math.sqrt(2)
    np.testing.assert_allclose(transfer,np.eye(3)+(np.exp(1j*law.THETA)-1)*np.outer(odd,odd),atol=3e-14)
    return float(np.linalg.norm(table.T@table-np.eye(3)))


def verify():
    d=json.loads((HERE/'results.json').read_text())
    local=gate();errors=[]
    for b in (carrier.cell(),*(carrier.federation(i) for i in range(3))):
        rec=d['boards'][str(b.cells)]
        lap=b.laplacian().tocsr()
        wt=np.zeros(b.n);wt[0]=1
        integrated=np.zeros_like(wt)
        for _ in range(rec['age']):
            integrated+=wt
            wt-=lap@wt/(2*rec['menu'])
        error=max(abs(integrated/rec['age']-rec['source_profile']))
        assert error<8e-13
        ports,_=law.port_vectors()
        def geom(x,y):
            return [np.linalg.norm(x+y),np.linalg.norm(np.cross(x,y))]
        ref_geom=geom(ports[0],ports[1])
        for i,j in rec['full_internal_receivers']:
            assert np.allclose(geom(ports[i%12],ports[j%12]),ref_geom,rtol=0,atol=2e-14)
            assert j==min(x for x in b.neighbours[i] if i//12==x//12)
        # Independent input/output matrix on the complete first cell with the
        # actually chosen random edge and its ordinary native phase gate.
        if b.n==12:
            freq=-law.THETA*np.sqrt(2*(integrated/rec['age'])**2*
                np.linalg.norm(law.port_vectors()[0][0]+law.port_vectors()[0][1])**2/16
                +4*(integrated/rec['age'])**4*np.linalg.norm(np.cross(
                    law.port_vectors()[0][0],law.port_vectors()[0][1]))**2/64)
            f=np.zeros((b.n,b.n),complex)
            for a,c in b.seams:
                odd=(np.eye(b.n)[a]-np.eye(b.n)[c])/math.sqrt(2)
                f+=np.eye(b.n)+(np.exp(1j*law.THETA)-1)*np.outer(odd,odd)
            def g(h):
                u,v=law.port_vectors()[0][[0,1]]
                return law.THETA*np.linalg.norm(np.sqrt(2)*h*(u+v)/4+2*h*h*np.cross(u,v)/8)
            z=np.linalg.eigvals(f@np.diag(np.exp(1j*(freq+g(1/b.n))))/len(b.seams))
            assert sum(np.angle(z)<0)==rec['all_roots']['below_uniform']
        errors.append(error)
    print(json.dumps({'gate_norm_residual':local,'full_age_source_discrepancies':errors}))


if __name__=='__main__':
    verify()
