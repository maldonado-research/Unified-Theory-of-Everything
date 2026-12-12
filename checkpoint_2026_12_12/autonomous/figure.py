"""Regenerate the displacement comparison with Matplotlib 3.10.8."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from test_pretrigger import stress

here=Path(__file__).resolve().parent
cases=json.loads((here/'AUTONOMOUS.json').read_text())['volume']
navy,grey,teal,rust='#102d46','#40576b','#00665d','#9c3e1c'
fig=plt.figure(figsize=(10,6),facecolor='white')
ax=fig.add_axes([0,0,1,1],xlim=(0,1),ylim=(0,1))
ax.set_axis_off()

def label(x,y,s,size=12,color=navy,bold=False,ha='left'):
    ax.text(x,y,s,fontsize=size,color=color,fontweight='bold' if bold else 'normal',
            ha=ha,va='center')

label(.04,.925,'Can a small displacement start the transfer early?',19,navy,True)
label(.04,.843,'The same 15 tests, with and without a protected starting interval',13,grey)
label(.04,.731,'Volume rule',11.5,grey,True)
label(.257,.731,'Pulse',11.5,grey,True)
for i,delta in enumerate([1e-8,1e-7,5e-7,1e-6,1.5e-6]):
    x=.47+i*.11
    label(x,.731,f'{delta*1e6:g}',12,navy,True,'center')
    for j,gap in enumerate([0.,.04]):
        for k,name in enumerate(['center','offset','orthogonal']):
            y=.652-j*.276-k*.081
            if i==0:
                if k==0:
                    label(.04,y,'No protection' if not j else 'First 4% protected',11.8,navy,True)
                label(.257,y,name.title(),11.3,grey)
            row=next(r for r in cases if r['name']==name)
            early,_=stress(row,delta,gap,True)
            color,bg,txt=(rust,'#fbe2d4','Early') if early else (teal,'#d3f1e9','Trigger')
            ax.add_patch(FancyBboxPatch((x-.05,y-.035),.1,.07,
                  boxstyle="round,pad=0,rounding_size=0.008",fc=bg,ec='none'))
            label(x,y,txt,11,color,True,'center')
label(.04,.125,'Columns give the starting field displacement in millionths of a model unit.',11,grey)
label(.04,.055,'Early',11.5,rust,True)
label(.11,.055,'Transfer interval crossed first',11,grey)
label(.51,.055,'Trigger',11.5,teal,True)
label(.607,.055,'Density threshold reached first',11,grey)
fig.savefig(here/'trigger.png',dpi=192,facecolor='white')
