"""Matched launches, grid refinement and prior static prediction."""
import numpy as np
import campaign
from summary import rows, centers, zeros, delays, values, predict, intercept, here


def check():
    data=rows('results.csv')
    old=np.genfromtxt(here.parent/'front'/'geometry.csv',delimiter=',',names=True)
    assert len(data)==2*len(list(campaign.grid()))
    for i,job in enumerate(campaign.grid()):
        for row in data[2*i:2*i+2]:
            assert tuple(row[k] for k in 'x D res ne nm nl order steps dz'.split())==job
            assert np.isfinite(list(row.values())).all()
            assert row['residual']<3e-13 and row['iterations']<60
            assert row['full']-row['first']==row['feedback']
        assert data[2*i]['radius']<data[2*i+1]['radius']
    for x in centers+zeros:
        lead,_,_,slope=predict(x)
        if x in centers:
            prior=old['change_I'][old['x']==x].item()
            assert abs(prior/lead-1)<2e-11
        else:
            assert abs(lead)<1e-23
        for res in (8,16,24):
            wave=values(data,x,res,'full')
            feedback=values(data,x,res,'feedback')/np.array(delays)[:,None]
            err=max(abs(intercept(wave)-lead))
            err_f=max(abs(intercept(feedback)/slope-1))
            print(f'{x:.9f}',res,'absolute intercept and relative slope discrepancies',
                  f'{err:.4g}',f'{err_f:.4g}')
            if res==24:
                assert err<3.2e-6*abs(lead) if x in centers else err<4e-17
                assert err_f<1.2e-5
                assert np.max(abs(values(data,x,res,'constraint')))<.00013
                assert np.max(abs(values(data,x,res,'common_constraint')))<2.1e-6
                assert np.all(np.diff(abs(wave-lead),axis=0)<0)
                assert np.all(np.diff(abs(feedback-slope),axis=0)<0)
    settings=dict(ne=12,nm=12,nl=6,steps=4,dz=1/4096,order=6)
    for field,value in settings.items():
        errors=[]
        for i,row in enumerate(data):
            if row['res']==16 and row[field]!=value:
                errors.append([abs(row[k]/values(data,row['x'],16,k)[delays.index(row['D']),i%2]-1)
                               for k in ('full','feedback')])
        peak=np.max(errors,axis=0)
        assert len(errors)==8
        assert np.all(peak<([.01,.0007] if field=='order' else [.00035,.00003]))
        print('Isolated change',field,'peak relative effects',*[format(a,'.4g') for a in peak])


if __name__=='__main__':
    check()
