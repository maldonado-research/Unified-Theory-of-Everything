"""TT transmission benchmark. No fitted outgoing waveform."""
import numpy as np
from waves import Transmission, Window, CAP, norm, source, primitive

LAUNCHES = ['fixed','front','scale','rays']
SHAPES = ['AS','AC','BS','BC']


def signal(w,chi,align='rays',ell=20):
    v = Transmission(w,ell,chi)
    h = v.solve(w.data(align))
    assert max(v.residuals)<2.e-12
    return h


def line(w,base,chi=.25):
    v = Transmission(w,20,chi)
    results = {}
    for align in LAUNCHES:
        h = v.solve(w.data(align))
        results[align] = h
        assert max(v.residuals)<2.e-12
    if chi==.25:
        results['soft'] = signal(w,0)
        results['stiff'] = signal(w,.5)
    return results


def metrics(w,base,results):
    def ppm(v):
        return norm(v)/norm(base)*1.e6
    row = [ppm(results[k]-base) for k in LAUNCHES]
    change = results['stiff']-results['soft']
    born = (2*w.factor)*primitive((w.diagonal(440,.5)-w.diagonal(440,0))*w.data('rays'),w.t)
    return np.array(row+[1.e3*ppm(change),ppm(born-change)/ppm(change),
                        ppm(results['stiff']+results['soft']-2*results['rays'])/ppm(change)])


def run(n=320,steps=240,sub=2,shapes=SHAPES,mass=CAP):
    ref = Window(source(mass=0,steps=steps),n,sub)
    base = signal(ref,.25)
    columns = {'wall_time':ref.t,'empty':base}
    table = []
    for name in shapes:
        w = Window(source(name,mass,steps),n,sub)
        values = line(w,base)
        columns.update({name+'_'+k:z for k,z in values.items()})
        table.append(metrics(w,base,values))
    return columns,np.array(table)


def export():
    import sys
    columns,_ = run()
    np.savetxt(sys.stdout,np.array(list(columns.values())).T,delimiter=',',
               header=','.join(columns),comments='',fmt='%.16g')


if __name__=='__main__':
    export()
