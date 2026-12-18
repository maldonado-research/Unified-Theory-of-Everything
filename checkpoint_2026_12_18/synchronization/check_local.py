"""Independent quadrature comparison for the local material history."""
from predict import experiment, launch, expansion, norm, np


def measure(n,ell,shrink=1,delays=(),compare=False):
    with experiment(ell,n,shrink) as (r,tr):
        quiet = expansion(tr)
        peak = norm(quiet)
        assert np.isfinite(peak) and peak>0.
        if ell==20 and shrink==1:
            assert abs(peak/3.610462892086566e-5-1)<2.e-8
        data = launch(r,'local')
        y = expansion(tr,data,exact=True)/peak
        print(n,ell,shrink,'peak',norm(y),'end',y[-1],'z_max',r.t[np.argmax(abs(y))]/r.h,flush=True)
        rows = [r.t/r.h,quiet/peak,y]
        if compare:
            raw = expansion(tr,data)/peak
            print('velocity quadrature',norm(raw),norm(raw-y),flush=True)
            rows.append(raw)
        for delay in delays:
            test = expansion(tr,launch(r,'local',delay),exact=True)/peak
            print('delay',delay,norm(test),test[-1],flush=True)
            rows.append(test)
        return np.column_stack(rows)


if __name__=='__main__':
    results = [measure(n,20,compare=True) for n in (200,400,800)]
    cols = [norm(a[:,2]) for a in results]
    assert all(3.85e-7<p<3.88e-7 for p in cols)
    analytic,raw = [[norm(a[:,i]-b[::2,i]) for a,b in zip(results,results[1:])] for i in (2,3)]
    print('changes on common nodes',analytic,raw)
    assert analytic[1]<1.e-9 and analytic[0]<1.e-8
    assert 3.98<raw[0]/raw[1]<4.02
    extrapolated = (4*results[-1][::2,3]-results[-2][:,3])/3
    assert norm(extrapolated-results[-1][::2,2])<1.e-9
    for ell,ref in ((2,2.06e-8),(48,2.235e-6),(96,8.85e-6),(200,3.813e-5)):
        assert abs(norm(measure(400,ell)[:,2])/ref-1)<.02
    for shrink in (2,4):
        assert abs(norm(measure(400,20,shrink)[:,2])*shrink**2/cols[1]-1)<.02
    shifted = measure(400,20,delays=(.0001,.001,.01,.05))
    for row,ref in zip(shifted.T[3:],[.000369865,.00369214,.0366146,.176319]):
        assert abs(norm(row)/ref-1)<1.e-4
