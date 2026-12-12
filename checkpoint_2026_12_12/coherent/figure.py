"""Regenerate the release comparison with Matplotlib 3.10.8."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

here = Path(__file__).resolve().parent
data = json.loads((here/'RECEIVER.json').read_text())
navy, grey = '#112e43', '#40576b'
colors = {'stalled': ('#e9eef2', grey, 'Stall'),
          'expanding': ('#d3f1e9', '#006653', 'Out'),
          'temporary': ('#ffedb5', '#754500', 'Return'),
          'failed': ('#fbe4df', '#9e3425', 'Inward')}
fig = plt.figure(figsize=(10, 5.55), facecolor='white')
ax = fig.add_axes([0,0,1,1], xlim=(0,1), ylim=(0,1))
ax.set_axis_off()
def label(x,y,s,sz=12,color=navy,bold=False,ha='left'):
    ax.text(x,y,s,fontsize=sz,color=color,fontweight='bold' if bold else 'normal',
            ha=ha,va='center')

label(.04,.918,'Can stronger capture prevent a bounce?',20,bold=True)
label(.04,.83,'Each column uses the most efficient capture allowed by that coupling cap.',12,grey)
label(.04,.716,'Drag',12,grey,True)
label(.166,.716,'Pulse',12,grey,True)
for j,cap in enumerate(data['caps']):
    x = .302 + .077*j
    label(x,.716,str(cap),12,navy,True,'center')
    for i,(law,factor) in enumerate([('constant',0),('constant',1),('thermal',0),('thermal',1)]):
        y = .618-.096*i-.025*(i//2)
        if j==0:
            label(.04,y,law.title(),12,navy,True)
            label(.166,y,'Center' if factor==0 else 'Offset',11,grey)
        row, = [r for r in data['release']
                if r['factor']==factor and r['law']==law and r['cap']==cap]
        bg,fg,word=colors[row['status']]
        ax.add_patch(FancyBboxPatch((x-.035,y-.042),.07,.084,
                     boxstyle="round,pad=0,rounding_size=0.008",fc=bg,ec='none'))
        label(x,y,word,10.8,fg,True,'center')

for x,y,k,txt in [(.04,.176,'stalled','First climb stops below the crest'),
                  (.04,.105,'expanding','Still expanding at time 120'),
                  (.513,.176,'failed','Contracts past the limiting radius'),
                  (.513,.105,'temporary','Bounces and contracts again')]:
    _,fg,word=colors[k]
    label(x,y,word,11.5,fg,True)
    label(x+.079,y,txt,11,grey)
label(.04,.031,'Numerical cases in model units. The staged damping proof uses a different law.',10,grey)
fig.savefig(here/'capture.png',dpi=192,facecolor='white')
