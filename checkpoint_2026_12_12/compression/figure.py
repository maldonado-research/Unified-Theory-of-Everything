"""Regenerate the balanced comparison from FINITE.json with Matplotlib 3.10.8."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
data = json.loads((HERE/'FINITE.json').read_text())['sensitivity']
navy, muted, teal, orange = '#15344C', '#46627A', '#047972', '#AC4A22'
fig, ax = plt.subplots(figsize=(9.6, 4.9))
fig.subplots_adjust(left=.185, right=.957, top=.748, bottom=.265)
fig.text(.04, .90, 'When did the contracting shell turn outward?',
         color=navy, size=17, weight='bold')
fig.text(.04, .824, 'Each row uses the same 28 choices of launch, interaction and initial response.',
         color=muted, size=11)
for y, t in enumerate((2.5, 2, 1)):
    rows = [r for r in data if r['start'] == t]
    count = sum(bool(r['zeros']) for r in rows)
    assert len(rows)==28 and count == {1: 0, 2: 12, 2.5: 28}[t]
    ax.text(-.65, y, f'Time {t}', ha='right', va='center', color=navy, weight='bold', size=12)
    for j in range(28):
        ax.barh(y, .915, left=j, color=teal if j<count else orange, height=.54)
    for left, right, label in [(0,count,'briefly expanded'),(count,28,'kept contracting')]:
        n = right-left
        if n:
            ax.text((left+right)/2, y+.375, f'{n} {label}', ha='center', va='bottom',
                    weight='bold', color=teal if left==0 and count else orange, size=10.6)
ax.set(xlim=(0, 28), ylim=(-.4, 2.82))
ax.set_axis_off()
fig.text(.04, .175, 'Time is measured from the end of the incoming pulse to the change in equations.',
         color=navy, size=10.5)
fig.text(.04, .105, 'All 84 runs reached the contraction threshold. The counts give no probabilities.',
         color=muted, size=10.5)
fig.savefig(HERE/'timing.png', dpi=200)
