"""Measure finite-width contrasts for several independent initial prescriptions."""
from predict import experiment, launch, expansion, gate, norm, np, rr


def test_gate():
    z = np.r_[-.4,np.linspace(0.,1.1,2001)]
    for eps in [.01,.025,.05]:
        S,Sp,I,J = gate(z,eps)
        assert S[0]==0. and abs(I[-1]-.6)<1.e-14
        assert np.all(np.diff(S)>-1.e-14)
        v = np.array([rr.material(eps)(0.,rr.START+y*rr.WIDTH,0)[:3] for y in z])
        assert norm(S-v[:,0]/50)<4.e-14
        assert norm(Sp-v[:,2]*rr.WIDTH/50)<5.e-14
        dz = 1.e-5
        plus,minus = gate(z+dz,eps),gate(z-dz,eps)
        for i,der in ((0,Sp),(2,S),(3,I)):
            assert norm((plus[i]-minus[i])/(2*dz)-der)<4.e-8


def measure(n,ell,shrink=1,eps=.025,variants=('strict','retained','second')):
    law = lambda z: gate(z,eps)
    with experiment(ell,n,shrink,eps) as (r,tr):
        quiet = expansion(tr)
        peak = norm(quiet)
        waves = [expansion(tr,launch(r,v,law=law))/peak for v in variants]
        errors = np.array(list(map(norm,waves)))
        print(n,ell,shrink,eps,'quiet',peak,'peaks',*errors,'end',*(y[-1] for y in waves),flush=True)
        return errors,np.column_stack([r.t/r.h,quiet/peak,*waves])


if __name__=='__main__':
    test_gate()
    results = [measure(n,20) for n in (200,400,800)]
    e = np.array([t[0] for t in results])
    d = np.array([norm(a[1]-b[1][::2]) for a,b in zip(results,results[1:])])
    assert 3.8<d[0]/d[1]<4.2
    assert d[1]<3.e-6
    assert .01899<e[-1,0]<.01902 and .001718<e[-1,1]<.001720
    assert e[-1,2]<.003
    for ell in (2,48,96,200):
        y,_ = measure(400,ell)
        assert .016<y[0]<.021 and y[1]<.004 and y[2]<.004
    for eps in (.01,.05):
        y,_ = measure(400,20,eps=eps)
        assert .018<y[0]<.021 and y[1]<.003 and y[2]<.003
