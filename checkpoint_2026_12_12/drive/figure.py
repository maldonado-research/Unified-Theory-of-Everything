"""Render the conservative envelope in RETURN.md with Matplotlib 3.10.8."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

navy, grey, teal, rust = '#102f47', '#415b70', '#006b63', '#ac4519'
fig, ax = plt.subplots(figsize=(10, 5.45))
fig.subplots_adjust(left=.113, right=.949, top=.743, bottom=.22)
fig.text(.045, .89, "How much energy must leave the bath?", color=navy,
         size=19, weight='bold')
fig.text(.046, .808, "Share of the original comoving bath energy still present after the pulse",
         color=grey, size=12.5)
rate = 2
limit = 1.7/rate
t = np.linspace(0, limit, 400)
y = np.exp(-rate*t)
ax.set(xlim=(0,limit), ylim=(0,1.04))
ax.fill_between(t, 0, .10, color='#f9e6d8')
ax.axhline(.10, ls='--', lw=1.6, color=rust)
ax.plot(t, y, lw=3.4, color=teal)
ax.scatter([limit],[y[-1]],color=teal,clip_on=False,s=52,zorder=3)
ax.text(.15, .90, "Minimum left if the fractional loss rate is at most 2",
        color=teal, size=11.6, weight='bold')
ax.text(.01, .023, "A bounce requires falling below 10%", color=rust, size=11.4, weight='bold')
ax.annotate("By this point, contraction\ncannot reverse in the model",
            xy=(limit-.003,y[-1]+.023), xytext=(limit-.022, .52),
            ha='right',color=navy, size=11.4,
            arrowprops=dict(arrowstyle="->",connectionstyle="arc3,rad=-.33",color=grey,lw=1.25))
ax.set_yticks([0,.10,.5,.75,1],['0%','10%','50%','75%','100%'])
ax.set_xticks([0,.2,.4,.6,limit],['0','0.2','0.4','0.6','0.85'])
ax.tick_params(axis='both',labelsize=11,colors=grey,length=0,pad=8)
for spine in ax.spines.values():
    spine.set_visible(False)
ax.set_axisbelow(True)
ax.grid(axis='y', color='#d8e2e9', linewidth=.7)
fig.text(.53,.09,"Time after the pulse in model units",ha='center',color=navy,size=12)
fig.text(.045,.021, "The curve is a bound for a hypothetical release. The original material only adds to the bath.",
         color=grey, size=10.5)
fig.savefig(Path(__file__).with_name('release.png'),dpi=192,facecolor='white')
