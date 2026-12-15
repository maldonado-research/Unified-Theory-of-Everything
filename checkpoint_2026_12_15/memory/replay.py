"""Recompute all three resolutions, both response laws and both geometries."""
import sys
from memory import HERE, json, np, run

def replay(ell):
    assert ell in (2,12,20,48)
    for ref in json.loads((HERE/'REFERENCE.json').read_text()):
        got = run(ref['n'],ref['refine'],[ell])
        for k in ('steps','rows','n','refine'):
            assert got[k] == ref[k]
        for k in ('endpoint','eta','release','joins'):
            np.testing.assert_allclose(got[k],ref[k],rtol=2.e-8,atol=2.e-13)
        assert np.all(np.array(got['errors'])<[1.e-11,3.e-10,1.e-12])
        pair = [y for y in ref['waves'] if y['ell']==ell]
        for a,b in zip(got['waves'],pair,strict=True):
            assert (a['control'],a['ell']) == (b['control'],b['ell'])
            assert np.all(np.array(a['errors'])<[4.e-9,1.e-9,1.e-10,1.e-10])
            for k in ('energy','pressure','acceleration','field','peak','proper_shift','material','release'):
                np.testing.assert_allclose(a[k], b[k],rtol=2.e-7,atol=2.e-18)
        def ppm(v,d):
            return 1.e6*(d['acceleration']/v['acceleration']-1)
        value = ppm(*got['waves'])
        print('Dust effect in ppm',value,'difference from reference',value-ppm(*pair))
        assert value < 0 and abs(value-ppm(*pair)) < 0.0001

if __name__=='__main__':
    replay(int(sys.argv[1]))
