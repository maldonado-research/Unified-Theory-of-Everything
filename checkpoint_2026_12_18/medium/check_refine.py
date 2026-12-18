"""Separate time/ray and density refinements. Reuse empty runs within batches."""
from experiment import run, signal
from waves import Window, source, np, norm

if __name__=='__main__':
    grid = []
    for n in (80,160,320,480):
        _,v = run(n)
        grid.append(v[:,:5])
        print('ray steps',n,v[:,:5],flush=True)
    rel = np.max(np.abs(np.array(grid[:-1])/grid[-1]-1),axis=1)
    print('max discrepancies vs 480',rel)
    assert max(rel[0])<.004 and max(rel[1])<.0008 and max(rel[2])<.0002
    a = run(200,steps=120)[1][:,:5]
    b = run(200,steps=480)[1][:,:5]
    print('profile step comparison',np.max(abs(a/b-1),axis=0))
    assert np.max(abs(a/b-1))<.00025
    c = source('AS')
    one,two = [Window(c,200,sub) for sub in (2,4)]
    for w in (one,two):
        assert norm(c.travel(w.start,4.695130200337535)-w.ui)<1.e-13
        assert norm(c.travel(w.dust.R,4.695130200337535)+w.dust.Ti-w.ui)<1.e-13
    for chi in (0.,.25,.5):
        assert norm(signal(one,chi)-signal(two,chi))<3.e-13
    w = Window(source(mass=0.),80)
    assert norm(signal(w,0)-signal(w,.5))<1.e-14
    assert norm(w.data('fixed')-w.data('rays'))<2.e-10
