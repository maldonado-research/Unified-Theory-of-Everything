"""Tabulate the difference in receiver expansion per unit cloud mass."""
import numpy as np
from coupling import trace, norm, Launch, transfer
from predict import experiment


def calculate(n=800,nt=320,profiles=('middle','outer','inner'),initials=('prepared','fixed')):
    a = Launch(.16)
    with experiment(n=nt) as (r,tr):
        ref = norm(r.solve(np.zeros_like(r.t))[0][2])
        rows = {'proper_time':r.t}
        for init in initials:
            for profile in profiles:
                incident = trace(a,tr,n,initial=init,profile=profile)
                wall = transfer(tr,incident)/ref
                name = init+'_'+profile
                rows[name+'_trace'] = incident
                rows[name+'_expansion'] = wall
        return rows,ref


def export(rows,file):
    np.savetxt(file,np.array(list(rows.values())).T,delimiter=',',
               header=','.join(rows),comments='',fmt='%.16g')


if __name__=='__main__':
    import sys
    rows,_ = calculate()
    export(rows,sys.stdout)
