"""Render the center launch for one internal oscillator. Requires matplotlib."""
import json

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from single import HERE, ROWS, evolve

INK, MUTED, GRID = "#182E43", "#485F72", "#DCE5EB"
TEAL, BLUE, RUST = "#00796D", "#3858A3", "#B2461D"


def plot():
    rows = {r['weight']: r for r in json.loads((HERE/'SINGLE.json').read_text())
            if r['name'] == 'center'}
    plt.rcParams.update({'font.size': 11, 'text.color': INK,
                         'axes.labelcolor': INK, 'axes.titleweight': 'bold',
                         'axes.titlesize': 14, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.edgecolor': '#A8B9C5',
                         'xtick.color': MUTED, 'ytick.color': MUTED,
                         'mathtext.default': 'regular'})
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.1, 5.5))
    fig.subplots_adjust(left=.073, right=.98, bottom=.16, top=.855, wspace=.23)
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(axis='y', color=GRID, linewidth=.8)
        ax.tick_params(length=0, pad=6)
        ax.set_xlabel('Model time $t$', labelpad=8)
    left.set_title('A   Scale factor at three couplings', loc='left', pad=16)
    left.set_ylabel('Scale factor $a$', labelpad=9)
    left.set(xlim=(0,13.3), ylim=(4.315,4.76),
             xticks=range(0,13,2), yticks=np.arange(4.35,4.76,.1))
    for w, color, style in [(.05,RUST,'--'), (.055,BLUE,'-.'), (.1,TEAL,'-')]:
        row = rows[w]
        t,y = evolve(ROWS[0],w,trace=True)
        a = y[0]
        i = np.argmin(abs(t-row['end']))
        np.testing.assert_allclose([t[i],a[i]],[row['end'],row['radius']],rtol=1e-7)
        show = a <= 4.74
        left.plot(t[show],a[show],ls=style,color=color,lw=2.6,label=fr'$\lambda^2 = {w:g}$')
        if w == .05:
            left.plot(t[i],a[i],'X',color=color,ms=9)
            left.text(t[i]-.4,a[i],'Exclusion',ha='right',va='center',color=color)
        else:
            left.plot(t[i],a[i],'o',mfc='white',mec=color,mew=2,ms=7)
        if w == .055:
            j = np.argmin(abs(t-row['late_time']))
            np.testing.assert_allclose([t[j],a[j]],[row['late_time'],row['late_radius']],rtol=1e-7)
            left.plot(t[j],a[j],'s',color=color,ms=7)
            left.text(t[j]+.3,a[j]+.006,'Maximum',va='bottom',color=color)
        if w == .1:
            left.text(t[i],a[i]+.016,'First minimum',color=color,ha='center')
            j = np.where(show)[0][-1]
            left.annotate('',(t[j],a[j]),(t[j-45],a[j-45]),
                          arrowprops=dict(arrowstyle='-|>',mutation_scale=16,
                                          color=color,lw=2.4,shrinkB=0))
            energy = (y[7,:i+1]**2+y[8,:i+1]**2)/2
            np.testing.assert_allclose(energy[-1],row['bath'],rtol=1e-7)
            plot_energy(right,t[:i+1],energy*1e4)
    left.legend(loc='lower left',framealpha=1,edgecolor='white',handlelength=3,borderaxespad=1.1)
    fig.savefig(HERE/'bath.png',dpi=200,facecolor='white')
    plt.close(fig)


def plot_energy(ax,t,e):
    ax.set_title(r'B   Oscillator energy at $\lambda^2=0.1$',loc='left',pad=16)
    ax.set_ylabel(r'Comoving energy $E_b$  ($10^{-4}$)',labelpad=8)
    ax.set(xlim=(0,5.5),ylim=(0,6.55),xticks=range(6),yticks=range(7))
    ax.plot(t,e,color=TEAL,lw=2.6)
    release = np.diff(e)<0
    ax.plot(t,np.where(np.r_[release,False]|np.r_[False,release],e,np.nan),
            color=RUST,lw=2.6)
    peak = np.argmax(e)
    low = peak + np.flatnonzero(np.diff(e[peak:]) > 0)[0]
    drop = 1-e[low]/e[peak]
    print('Peak to next trough',t[peak],t[low],e[peak]*1e-4,e[low]*1e-4,drop)
    mid = (peak+low)//2
    ax.annotate(f'{drop:.1%} returned', (t[mid],e[mid]), (3.45,5.4),
                ha='left',color=RUST,weight='bold',
                arrowprops=dict(arrowstyle='-',color=RUST,lw=1.3))
    ax.plot(t[-1],e[-1],'o',mfc='white',mec=TEAL,mew=2,ms=7)
    ax.annotate('First minimum of $a$',(t[-1],e[-1]), (5.15,.48),color=TEAL,
                ha='right',arrowprops=dict(arrowstyle='-',color=TEAL,lw=1.3,
                                          connectionstyle='arc3,rad=.35',shrinkB=5))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    plot()
