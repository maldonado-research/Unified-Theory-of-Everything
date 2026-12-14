"""Plot the ideal return terms and the two analytic lower bounds in NET.md."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

navy, slate, teal, orange, blue = '#102d46', '#46617a', '#00746a', '#ba4c12', '#3454be'
plt.rcParams.update({'font.size': 10, 'text.color': navy, 'axes.labelcolor': navy,
                     'xtick.color': slate, 'ytick.color': slate, 'axes.labelpad': 8,
                     'axes.titleweight': 'bold', 'axes.titlesize': 13})
fig, (a, b) = plt.subplots(1, 2, figsize=(12.4, 5.1))
fig.subplots_adjust(left=.071, bottom=.17, right=.984, top=.86, wspace=.24)
for ax in (a, b):
    for name, side in ax.spines.items():
        side.set_visible(name in ('left', 'bottom'))
        side.set_color('#adc1cd')
    ax.tick_params(width=0)
    ax.grid(axis='y', color='#dce7ee', linewidth=.8)
    ax.set_axisbelow(True)

a.set_title('A   Slightly different return times', loc='left', pad=17)
a.set(xlabel='Conformal lag', ylabel='Ideal return term', xlim=(5.96, 6.05), ylim=(0, 113))
a.set_xticks([5.96, 5.98, 6, 6.02, 6.04])
centers = (6, 6+np.sqrt(2)/250)
s = np.sort(np.r_[np.linspace(5.96, 6.05, 800), centers])
x, y = (100*np.exp(-100*np.abs(s-t)) for t in centers)
a.plot(s, x, lw=1.8, color=blue, linestyle='--')
a.plot(s, y, lw=1.8, color=orange, linestyle=':')
a.plot(s, (x+y)/2, lw=2.8, color=teal)
a.text(5.963, 97, 'Group 1', weight='bold', color=blue)
a.text(6.032, 97, 'Group 2', weight='bold', color=orange)
a.annotate('Equal mix', xy=(6.003, 76), xytext=(6.019, 70), weight='bold', color=teal,
           arrowprops={'arrowstyle': '-', 'color': teal})
a.text(5.963, 61, 'Each group shown\nat full weight', color=slate, linespacing=1.45)

b.set_title('B   The lower bound stays positive', loc='left', pad=17)
b.set(xlabel='Final momentum p  (thousandths)', ylabel='Net return bound  (millionths)',
      xlim=(0, 8.6), ylim=(-.55, 12.7))
b.set_yticks(np.arange(0, 13, 2))
b.axhline(0, color=navy, lw=1.25)
A, B, k, D, T = .00566, .008*1.07**4, 9.7, .8868, .156
C = np.expm1(k*T)/k
p0 = B*C/D
p = np.sort(np.r_[np.linspace(0, .0086, 600), p0])
for M, color in ((3.18, blue), (2.94, teal)):
    credit = (A*(C-T)+2.828*.00123*M)/k
    rhs = (p*p/2-(1.015*.00189)**2/2 - B*(C*p-credit)/D) * 1e6 / 1.07**2
    b.plot(p*1e3, rhs, color=color, lw=2.5)
    b.scatter(p0*1e3, min(rhs), color=color, s=37, edgecolors='white', zorder=3)
b.text(4.4, 5.05, 'Original', color=blue, ha='center', weight='bold')
b.text(4.4, 1.29, 'Mixtures', color=teal, ha='center', weight='bold')
fig.savefig(Path(__file__).with_name('net.png'), dpi=200, facecolor='white')
