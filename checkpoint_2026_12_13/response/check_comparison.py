"""Compare LSODA to both independent Radau implementations at common inputs."""
import json
from pathlib import Path
from response import LAUNCH, run
from positive import run as independent

if not __debug__:
    raise RuntimeError('Keep assertions enabled')
base = Path(__file__).resolve().parent
starts = {r['name']: r for r in LAUNCH}
errors = dict(first=[],turn=[],radius=[],heat=[])


def check(r, paid):
    row=starts[r['name']]
    trial=run(row,r['tau'],r.get('kappa',0.),r.get('normalized',False),r.get('area',.161))
    hit = r['event']=='crest' if paid else r['status']=='turn'
    assert hit==(trial['climb']=='crest')
    errors['first'].append(abs(trial['event']-r['time' if paid else 'event']))
    assert abs(trial['phi']-r['phi'])<1e-10
    if paid:
        errors['heat'].append(abs(trial['heat']-r['tracker_heat']))
    else:
        assert abs(trial['x']-r['x'])<1e-8
    if hit:
        assert trial['outcome']=='turn'
        errors['turn'].append(abs(trial['end']-r['turn']))
        errors['radius'].append(abs(trial['radius']-r['radius']))


for filename in ('RADAU.json','POSITIVE.json'):
    for item in json.loads((base/filename).read_text()):
        check(item,filename=='POSITIVE.json')
for name in ('center','orthogonal'):
    result=independent(starts[name],.001,True,.06,True)
    assert result['event']=='crest'
    check(result,True)
assert len(errors['first'])==39
for key, limit in zip(errors,(1e-8,1e-6,1e-7,1e-12),strict=True):
    print(key,len(errors[key]),max(errors[key]))
    assert max(errors[key])<limit

rows=json.loads((base/'RESPONSE.json').read_text())
assert len(rows)==142
for t,a in [(1e-6,.161),(1e-4,.12),(1e-3,.06)]:
    for area in (.161,.12,.06):
        block=[r for r in rows if r['tau']==t and r['area']==area]
        assert len(block)==13 and {r['name'] for r in block}==set(starts)
        assert all((r.get('outcome')=='turn' and r['climb']=='crest') if a==area
                   else r['climb']=='stall' for r in block)
ends=[r for r in rows if r.get('outcome')=='contracts']
assert len(ends)==2
for r in ends:
    assert r['H']<-.09 and abs(r['radius']**2-2*starts[r['name']]['mu'])<1e-10
print('Matched response matrix and two continued contractions passed')
