"""Plot the degree-20 initial velocity and the measured forward residual.

From the incident directory run python -B figure.py with Matplotlib installed.
"""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from transport import Receiver, Transfer

def draw(radius, velocity, counts, residuals):
    ink, teal, ochre = '#18334a','#00756c','#b64912'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,
                         'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink})
    fig,(left,right) = plt.subplots(1,2,figsize=(10,3.95))
    fig.subplots_adjust(left=.062,right=.974,top=.788,bottom=.176,wspace=.27)
    for ax in (left,right):
        ax.grid(axis='y',color='#dce6ed',linewidth=.9)
        ax.set_axisbelow(True)
        for sp in ['right','top','left']:
            ax.spines[sp].set_visible(False)
        ax.spines['bottom'].set_color('#99b3c2')
        ax.tick_params(axis='both',length=0,pad=6)
    def title(ax,first,second):
        ax.text(0,1.18,first,transform=ax.transAxes,weight='bold',fontsize=12)
        ax.text(0,1.06,second,transform=ax.transAxes,color='#425e70')
    title(left,'Initial wave inside the donor','Master field time derivative, model units')
    left.plot(radius,velocity,lw=2.5,color=teal)
    left.fill_between(radius,0,velocity,color='#e4f4f1')
    left.set(xlim=(min(radius),max(radius)),ylim=(0,13.7),yticks=[0,3,6,9,12],
             xticks=[4.685,4.686,4.687,4.688],xlabel='Initial radius')
    left.xaxis.get_major_formatter().set_useOffset(False)
    title(right,'Remaining expansion difference','Parts per million of the quiet peak')
    right.set_yscale('log',base=2)
    pos = np.arange(len(counts))
    right.plot(pos,residuals,'o-',color=ochre,ms=6,lw=2.4)
    for x,y in zip(pos,residuals):
        right.text(x,y*1.26,f'{y:.3g}',ha='center',color=ochre,weight='bold')
    right.set_xticks(pos,counts)
    right.set_yticks([1,4,16,64],['1','4','16','64'])
    right.set(xlim=(-.25,3.26),ylim=(1,220),xlabel='Time intervals in the calculation')
    for ax in (left,right):
        ax.xaxis.labelpad=7
    fig.savefig(Path(__file__).with_name('preparation.png'),facecolor='white',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    tr = Transfer(Receiver(20,.025,800))
    data,_ = tr.inverse()
    rows = json.loads(Path(__file__).with_name('REPLAY.json').read_text())['20']
    draw(np.tan(-tr.r.Ui),data[1],list(rows),[d['rate_error']*1.e6 for d in rows.values()])
