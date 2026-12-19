"""Held-out signed expansion on two other grids, using one blended mass source."""
from check_design import FILE, NODES, SHAPES
from coupling import Launch, density, norm, np, trace, transfer, CubicSpline
from predict import experiment

if __name__=='__main__':
    data = np.genfromtxt(FILE,names=True,delimiter=',')
    a = Launch(.16)
    alpha = np.array([.2,.8,.4])
    def blend(z):
        return sum(ai*density(z,shape) for ai,shape in zip(alpha,SHAPES))/3
    for n,nt in [(600,160),(1600,640)]:
        with experiment(n=nt) as (r,tr):
            ref = norm(r.solve(np.zeros_like(r.t))[0][2])
            for tag,sel in NODES.items():
                Y = np.array([data[tag+'_'+p+'_expansion'] for p in SHAPES]).T
                incident = trace(a,tr,n,tag,blend)
                history = transfer(tr,incident)/ref
                observed = CubicSpline(r.t,history)(data['proper_time'])
                inferred = np.linalg.solve(Y[sel]/3,observed[sel])
                err = norm(observed-Y@alpha/3)/norm(Y)
                print(tag,n,nt,'recovered',inferred,'max discrepancy / peak',err)
                assert norm(inferred-alpha)<1.5e-4 and err<2.5e-5
