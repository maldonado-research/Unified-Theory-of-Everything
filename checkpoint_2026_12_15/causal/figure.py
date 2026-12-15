"""Generate the report chart from the rate-100 example. Requires Matplotlib."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reappearance import reappear, trajectory
import numpy as np

def plot():
    geom = trajectory(0,4,early=True)
    t,rate,A,J,_ = reappear(geom,20)
    navy,teal,red='#102d46','#006b64','#ad4216'
    fig,ax=plt.subplots(figsize=(10,4))
    fig.subplots_adjust(left=.078,right=.958,top=.79,bottom=.2)
    ax.spines[:].set_visible(False)
    ax.tick_params(axis='both',colors=navy,length=0,pad=6,labelsize=12)
    ax.set(xlim=(-65,226),ylim=(-.13,3.25))
    ax.set_xticks([-50,0,50,100,150,200])
    ax.set_yticks([0,1,2,3])
    ax.axvspan(-65,0,color='#eef4f8')
    ax.grid(axis='y',color='#d4e1e6')
    ax.axhline(0,color='#748b9b',lw=1)
    ax.axvline(0,color='#748b9b',ls='--',lw=1)
    ax.plot(np.r_[-65,1.e6*t],np.r_[0,1.e6*rate],color=teal,lw=3,label='Calculated response')
    tt=np.linspace(.00004,.00022,7)
    ax.scatter(tt*1.e6,1.e6*A*tt**3,s=42,c='white',edgecolors=red,
               linewidths=1.7,zorder=5,label='Cubic approximation')
    ax.text(-32.5,1.48,'Signal held\nat zero',ha='center',color=navy,fontsize=12)
    ax.text(4,2.69,'Trigger reaches full strength',color=navy,fontsize=12)
    ax.set_xlabel('Time from saturation (× 10⁻⁶ model units)',color=navy,fontsize=12,labelpad=6)
    fig.text(.025,.91,'Rate contrast (× 10⁻⁶)',color=navy,fontsize=15,fontweight='bold')
    fig.legend(loc='upper right',ncol=2,bbox_to_anchor=(.994,1.),frameon=False,labelcolor=navy,fontsize=11.4)
    fig.savefig('signal.png',dpi=240)
    plt.close(fig)

if __name__ == '__main__':
    plot()
