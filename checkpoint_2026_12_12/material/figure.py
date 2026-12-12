"""Regenerate the comparison using Matplotlib 3.10.8 and stored outputs."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

HERE = Path(__file__).resolve().parent
data = json.loads((HERE/'REFLECTION.json').read_text())
navy, muted, teal, orange = '#13324A', '#476278', '#00766D', '#B0481B'
fig, ax = plt.subplots(figsize=(9, 4.75))
fig.subplots_adjust(left=.25, right=.92, top=.77, bottom=.17)
fig.text(.025, .91, 'How much less energy remains in the wave reservoir?',
         color=navy, size=16, weight='bold')
fig.text(.025, .835, 'After the first reflected pulse, compared with a matched run with no return',
         color=muted, size=11)
for i, (key, label) in enumerate(zip(
        ('center_base', 'center_adjusted', 'offset_base', 'offset_adjusted'),
        ('Center · base', 'Center · adjusted', 'Offset · base', 'Offset · adjusted'))):
    v = data[key]
    stored = lambda r: r['wave']*r['a']**4
    loss = [1-stored(v[sign])/stored(v['0']) for sign in ('1', '-1')]
    mean = 50*sum(loss)
    y = [3.2, 2.35, 1.05, .2][i]
    col = (teal, orange)[i % 2]
    ax.text(-1.35, y, label, ha='right', va='center', size=11.8, color=navy)
    ax.barh(y, mean, height=.47, color=col)
    ax.text(mean+.7, y, f'{mean:.1f}%', va='center', fontsize=12, color=col, weight='bold')
ax.set(xticks=range(0, 51, 10), yticks=[], xlim=(0, 56), ylim=(-.35, 3.8))
ax.xaxis.set_major_formatter(PercentFormatter(100))
ax.set_axisbelow(True)
ax.grid(axis='x', color='#DBE5EA')
for spine in ax.spines.values():
    spine.set_visible(False)
ax.tick_params(length=0, colors=muted, labelsize=10)
fig.text(.025,.045,'Mean of both reflection signs. Values refer to comoving wave energy alone.',
         color=muted, size=10.5)
fig.savefig(HERE/'reservoir.png', dpi=200)
