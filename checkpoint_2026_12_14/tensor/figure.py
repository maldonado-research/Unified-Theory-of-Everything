"""Illustrate the center exponential background and limiting transfer ratios."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from packets import Rays, paths, HERE

navy,blue,red,teal,slate='#163047','#3659ad','#ba470d','#00756c','#526779'
plt.rcParams.update({'font.size':11,'font.family':'DejaVu Sans','text.color':navy,
                     'axes.labelcolor':navy,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#b3c5cd','xtick.color':slate,'ytick.color':slate,
                     'axes.titleweight':'bold','axes.titlesize':13})
r=Rays('center',True)
h=r.h
T=np.linspace(0,h.end,901)
X=paths.tortoise(h.donor(T)[0],h.mu)
A=paths.tortoise(h.wall(T)[0],h.mu)
fig,(ax,ay)=plt.subplots(1,2,figsize=(12.4,5.3))
fig.subplots_adjust(left=.071,right=.978,bottom=.17,top=.86,wspace=.23)
for panel in (ax,ay):
    panel.set_axisbelow(True)
    panel.grid(axis='y',color='#dfe8ec',lw=.9)
    panel.spines['left'].set_visible(False)
    panel.tick_params(length=0,pad=7)
    panel.set_xlim(0,.69)
    panel.xaxis.set_major_locator(MultipleLocator(.1))
ax.set_title('A   Two shells move apart',loc='left',pad=16)
ax.fill_between(T,A,X,color='#e8f2f5')
ax.plot(T,A,color=navy,lw=2.6)
ax.plot(T,X,color=blue,lw=2.6)
ax.set(xlabel='Exterior time  T',ylabel='Radial coordinate  x',ylim=(-.83,-.12))
ax.text(.02,-.18,'Receiving shell',weight='bold')
ax.text(.30,-.65,'Donor',color=blue,weight='bold')
ax.annotate('First minimum',xy=(h.end,A[-1]),xytext=(.656,-.18),ha='right',color=navy)
ax.scatter(h.end,A[-1],edgecolor=navy,color='white',linewidths=1.7,zorder=5)
for start,color in ((.077,teal),(.282,red)):
    t=np.array([start])
    hit=r.invert(r.wall_out,r.retarded(t))[0]
    finish=r.invert(r.advanced,r.wall_in(np.array([hit])))[0] if start<r.first_cut else r.end
    x=hit-r.retarded(t)[0]
    ax.plot([start,hit,finish],[x-hit+start,x,x+hit-finish],color=color,lw=2,marker='o',ms=4)
ax.text(.166,-.258,'Returns to donor',color=teal,fontsize=10,ha='left')
ax.text(.511,-.426,'Between shells',color=red,fontsize=10,ha='center')
ay.set_title('B   Energy at the first minimum',loc='left',pad=16)
ay.set(xlabel='Time of outward donor crossing',ylabel='Final / initial static energy',ylim=(.07,1.13))
ay.axhline(1,color=slate,ls=(0,(3,4)),lw=1)
for i,(t,_,_,g) in enumerate(r.sample(500)):
    color=[teal,red,blue][i]
    ay.plot(t,g,color=color,lw=2.8)
    ay.scatter([t[0],t[-1]],[g[0],g[-1]],facecolor='white',edgecolor=color,s=29,zorder=5)
ay.text(.008,1.062,'Back inside',color=teal,fontsize=10,weight='bold')
ay.text(.26,.928,'Reflected by the wall',color=red,fontsize=10)
ay.text(.47,.554,'Still outward',color=blue,fontsize=10)
ay.text(.02,.24,'Same initial energy.\nDifferent crossing times.',color=slate,linespacing=1.45)
fig.savefig(HERE/'packets.png',dpi=200,facecolor='white')
