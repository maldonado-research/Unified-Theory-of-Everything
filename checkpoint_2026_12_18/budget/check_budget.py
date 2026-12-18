"""Two complete source budgets, a gain comparison and matched spherical rays."""
from budget import (B0,CAP,CoreRays,Cloud,costs,np,reference,timing)
from scipy.optimize import linprog


def test(t,b,affine):
    rows = []
    for n in (120,240,480):
        a,r,shapes = costs(t,n,b)
        print(a,flush=True)
        assert 1<=a['support_hi']/a['support_lo']<1.00001
        assert 1<=a['clock_hi']/a['clock_lo']<1.02
        assert a['fixed_gain_at_lo']>a['fixed_gain_at_hi']>CAP/a['clock_lo']
        assert a['fixed_gain_at_lo']<=1.000001*np.sqrt(CAP/a['clock_lo'])
        assert a['fixed_gain_at_lo']<CAP/a['padded_lo']<CAP/a['support_lo']
        rows.append([a[k] for k in ('support_lo','clock_lo','clock_hi','padded_lo')])
        for rho,target in zip(shapes,affine):
            info = timing(r,rho)
            print('matched clocks',info)
            assert abs(info['front']*1.e6-148.845)<.002
            assert 39<info['constant_error']*1.e6<44
            assert abs(info['affine_error']*1.e6/target-1)<.003
            assert abs(info['delay']/1.144625e-7-1)<1.e-6
            if n==480:
                # Check the slope bisection by an independent linear program in ppm.
                rays = CoreRays(reference())
                old = rays.map()
                new = rays.map(Cloud(r,rho,total_mass=CAP))
                s = (old.x[0]-old.x)/old.width[0]
                y = 1.e6*(new.x-old.x)/old.width[0]
                ones = np.ones_like(s)
                U = np.stack([s,ones,-ones],axis=1)
                sol = linprog([0.,0.,1.],np.vstack([U,U*[-1,-1,1]]),
                              np.r_[y,-y],bounds=(None,None),method='highs')
                assert sol.success and abs(sol.fun-info['affine_error']*1.e6)<2.e-7
                print('LP error (ppm)',sol.fun)
    rel = abs(np.array(rows[:2])/rows[-1]-1)
    print('grid relative deviations',rel)
    assert np.max(rel)<.003 and np.max(rel[1])<.0006
    for samples in (800,3200):
        a = costs(t,240,b,samples=samples,dec=False)[0]
        assert abs(a['clock_lo']/rows[1][1]-1)<1.e-6
    return np.array(rows[-1])


if __name__=='__main__':
    early = test(.16,B0,(2.4453,1.21767))
    long = test(.40,6.e-5,(.95205,.23536))
    print('ratios',early/long)
    assert 3.68<early[0]/long[0]<3.69
    assert 115<early[1]/long[2]<116 and 116<early[1]/long[1]<117
