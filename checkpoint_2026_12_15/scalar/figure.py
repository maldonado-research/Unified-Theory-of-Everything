"""Degree 20 density profile and guaranteed bounds on D(theta/3)."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

navy, slate, teal, red = '#112f4c', '#456281', '#006b60', '#af3a17'
plt.rcParams.update({'font.size': 10, 'text.color': navy, 'axes.labelcolor': navy,
                     'xtick.color': slate, 'ytick.color': slate, 'axes.labelpad': 8,
                     'axes.titleweight': 'bold', 'axes.titlesize': 13})
fig, (a, b) = plt.subplots(1, 2, figsize=(12.4, 5.0))
fig.subplots_adjust(left=.081, bottom=.17, right=.984, top=.86, wspace=.25)
for ax in (a, b):
    for name, side in ax.spines.items():
        side.set_visible(name in ('left', 'bottom'))
        side.set_color('#adc1cd')
    ax.tick_params(width=0)
    ax.grid(axis='y', color='#dce7ee', linewidth=.8)
    ax.set_axisbelow(True)
    ax.set(xlim=(0,30), xlabel='Angular distance from the pole (degrees)')
    ax.axhline(0, color=navy, lw=1.15)

theta = np.linspace(0, 30, 1501)
Q = -np.sinc(21*theta/180)/np.sinc(theta/180)
eps = 1/220
a.set_title('A   A shallow dip in material density', loc='left', pad=17)
a.set(ylabel='Change from uniform density (%)', ylim=(-.53, .19))
a.plot(theta, 100*np.expm1(eps*Q), lw=2.6, color=navy)
a.annotate('−0.454% at the pole', xy=(.22,-.453), xytext=(6.7,-.46),
           color=red, weight='bold', arrowprops={'arrowstyle':'-', 'color':red})
a.text(11,-.21,'Degree 20 on a round shell', color=slate)
a.text(11,-.262,'At the instant of zero expansion', color=slate)
b.set_title('B   Opposite signs at the same instant', loc='left', pad=17)
b.set(ylabel='Local acceleration (thousandths)', ylim=(-7.5, 10.2))
terms = np.array([2*Q/(12*r*r) for r in (4.542,4.7)])
lo = 1000*(.00226+terms.min(axis=0)-1e-8)
hi = 1000*(.0068+terms.max(axis=0)+1e-8+(20*eps)**2/(48*4.542**2))
assert hi[0] < -.7 and lo[-1] > 0
for mask, fill, edge in [(hi<0, '#ffcfb6', red), ((hi>=0)&(lo<=0),'#e3e9f0',slate),
                        (lo>0,'#a2e3d5',teal)]:
    b.fill_between(theta, lo, hi, where=mask, color=fill, edgecolor=edge, lw=1.2)
b.annotate('Local maximum', xy=(1.5,-3.25), xytext=(7,-5.9),
           color=red, weight='bold', arrowprops={'arrowstyle':'-', 'color':red})
b.text(13,4.5,'Local minimum', weight='bold', color=teal)
b.text(12.7,-2,'Gray covers both signs',color=slate)
fig.savefig(Path(__file__).with_name('turn.png'), dpi=200, facecolor='white')
