"""Regenerate split.png with Matplotlib 3.10.8 and the comoving solver."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from check_split import replay, HERE

navy='#122F49'
grey='#476175'
teal='#00695D'
rust='#AB411E'
fig,axes=plt.subplots(1,2,figsize=(11,6))
fig.subplots_adjust(left=.085,right=.966,bottom=.211,top=.682,wspace=.29)
def label(x,y,s,color=navy,size=12,bold=False):
    fig.text(x,y,s,color=color,fontsize=size,fontweight='bold' if bold else 'normal')
label(.04,.905,'Both fields cross the barrier. Only one shell turns.',size=20,bold=True)
label(.04,.842,'Same density sensor, two mixtures of the incoming waves. Response time = 0.388.',grey,12)
for pulse,col,ls,loc in [('center',rust,'-',.04),('orthogonal',teal,'--',.43)]:
    t,a,h=replay(pulse).T
    for ax,z in zip(axes,(a,1000*h)):
        ax.plot(t,z,lw=2.3,ls=ls,color=col)
        ax.scatter([t[-1]],[z[-1]],s=45,color=col,zorder=4)
    fig.add_artist(plt.Line2D([loc,loc+.042],[.782,.782],color=col,ls=ls,linewidth=2.3,transform=fig.transFigure))
    label(loc+.052,.772,('Center   /   keeps shrinking' if pulse=='center' else 'Orthogonal   /   reaches a minimum'),col,11,True)
for ax in axes:
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=grey,labelsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#D7E2E7',linewidth=.8)
    ax.set_xlabel('Time since the pulse ended',labelpad=9,color=grey,fontsize=10)
axes[0].set_title('Shell radius',loc='left',pad=10,fontweight='bold',fontsize=12,color=navy)
axes[0].set(xlim=(-.25,24.2),ylim=(4.30,4.73),xticks=[0,4,8,12,16,20,24],yticks=[4.3,4.4,4.5,4.6,4.7])
axes[1].set_title('Expansion rate near zero   (1,000 × H)',loc='left',pad=10,fontweight='bold',fontsize=12,color=navy)
axes[1].set(xlim=(8,18),ylim=(-1.51,.16),xticks=[8,10,12,14,16,18],yticks=[-1.5,-1,-.5,0])
axes[1].axhline(0,color=navy,lw=1,zorder=1)
axes[1].text(12.05,.04,'Turn at 11.634',color=teal,fontsize=10,weight='bold')
axes[0].text(14,4.48,'Minimum 4.448',color=teal,fontsize=10,weight='bold')
label(.04,.055,'The curves end at a first minimum or at the radius where a later turn is excluded. All quantities use model units.',grey,10)
fig.savefig(HERE/'split.png',dpi=180,facecolor='white')
