"""Optional figure from RESULTS.json. Use Matplotlib 3.10.8."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

root = Path(__file__).resolve().parent
data = json.loads((root/'RESULTS.json').read_text())
late = data['t12000']
ink, muted, teal, blue, red = '#102d46', '#455e70', '#007669', '#315895', '#aa3817'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'text.color':ink})
fig, ax = plt.subplots(figsize=(10.4,5.45))
fig.subplots_adjust(left=.155,right=.955,bottom=.22,top=.745)
fig.text(.044,.914,'Can the wave return before expansion ends?',weight='bold',size=19)
fig.text(.045,.843,'A reflecting end 2.5 units away sends the first echo back at conformal time 5.',size=12)
ax.set_xlim(-.02,6.66)
ax.set_ylim(-.64,3.75)
ax.xaxis.set_major_locator(MultipleLocator(1))
ax.set_yticks([3,2,1,0],['Base','Adjusted','Base','Adjusted'])
ax.tick_params(axis='both',length=0,pad=8,colors=muted)
ax.grid(axis='x',color='#e3eaf0',lw=.9)
ax.set_axisbelow(True)
for spine in ax.spines.values():
    spine.set_visible(False)
ax.axvline(5,color=red,lw=1.9,ls=(0,(4,3)))
ax.text(5,3.5,'First echo',va='center',ha='center',color=red,weight='bold',
        bbox=dict(facecolor='white',edgecolor='none',pad=2))
for index, name in enumerate(['center','offset']):
    turn = next(r['turn_conformal'] for r in data['mixtures'] if r['factor']==index)
    y = 3-2*index
    ax.text(-1.12,y+.42,name.upper(),size=11,weight='bold')
    for i,kind in enumerate(['base','adjusted']):
        row=late[name+'_'+kind]
        end=row['eta'] if not i else (row['conformal_lower']+row['conformal_upper'])/2
        color=teal if not i else blue
        ax.plot([0,turn],[y-i]*2,lw=7,solid_capstyle='butt',color='#acc2d3')
        ax.plot([turn,end],[y-i]*2,lw=7,solid_capstyle='butt',color=color)
        ax.plot(turn,y-i,'o',ms=7,mfc='white',mec=ink,mew=1.6)
        if i:
            ax.plot(5,y-i,'D',color=red,ms=8,mec='white')
        ax.text(end+.055,y-i,f'{end:.2f}',ha='left',va='center',color=color,weight='bold',size=11)
ax.set_xlabel('Conformal time from first light  η',labelpad=10,color=ink,weight='bold')
fig.text(.045,.045,'Open circles mark the first turn. Each line shows the available time if no wave returns.',size=11,color=muted)
fig.savefig(root/'echo.png',dpi=180,facecolor='white')
