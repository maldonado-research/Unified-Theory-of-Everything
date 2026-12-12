"""Rebuild the signed timing response graphic with optional Matplotlib 3.10.8."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parent
data = json.loads((root/'RESPONSE.json').read_text())
ink, muted, earlier, later = '#102d46','#41586e','#ad441d','#007668'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':ink})
fig, ax = plt.subplots(figsize=(10.6,5.7))
fig.subplots_adjust(left=.19,right=.955,top=.727,bottom=.252)
fig.text(.038,.915,'Same power, opposite timing shifts',size=21,weight='bold')
fig.text(.04,.844,'The source sends back the same waveform with either sign after a delay of 0.02.',size=12)
for i, (name, row) in enumerate(data.items()):
    y=1-i
    for j in (3,4):
        x = row['cases'][j]['clock_coefficient']*1e6
        color = earlier if x<0 else later
        ax.plot([0,x],[y,y],lw=11,solid_capstyle='butt',color=color)
        ax.text(x,y+.13,f'{x:+.2f}'.replace('-','−'),ha='center',va='bottom',weight='bold',color=color,size=12)
ax.set_xlim(-15.5,15.5)
ax.set_ylim(-.48,1.65)
ax.set_yticks([1,0],['Center pulse','Offset pulse'])
ax.set_xticks(np.arange(-15,16,5))
ax.grid(axis='x',color='#e1e9ef',zorder=-1)
ax.set_axisbelow(True)
ax.axvline(0,color=ink,lw=1.3)
ax.tick_params(axis='both',length=0,pad=9,colors=muted)
for s in ax.spines.values(): s.set_visible(False)
ax.set_xlabel('Scaled change in conformal time  I   (millionths)',color=ink,weight='bold',labelpad=9)
ax.text(-7.5,1.51,'Positive reply  ·  earlier',ha='center',weight='bold',color=earlier,size=12)
ax.text(7.5,1.51,'Negative reply  ·  later',ha='center',weight='bold',color=later,size=12)
fig.text(.04,.084,'Both cases still contract. Divide each value in millionths by the squared length at first return',size=10.7,color=muted)
fig.text(.04,.044,'(about 2 × 10¹²⁹) to estimate the change relative to no echo. These are model calculations.',size=10.7,color=muted)
fig.savefig(root/'phase.png',dpi=170,facecolor='white')
