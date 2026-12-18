"""Optional figure, requires Matplotlib in addition to the pinned stack."""
from check_clocks import spectrum, initial
import numpy as np, matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
a,tones,power,*_ = spectrum(initial(800),512)
n=len(a)
yf=np.zeros((n+1,5),complex)
yf[1:128:2]=n*tones[:64]
part=np.fft.irfft(yf,axis=0)
j=np.arange(-154,666)
t=j/512
g=a[j%n,1]
y=part[j%(2*n),1]
peak=max(abs(g))
navy='#142f49'
teal='#00766e'
red='#b64219'
plt.rcParams.update({'font.size':11.7,'font.family':'DejaVu Sans','text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#9babb3'})
fig,(l,r)=plt.subplots(1,2,figsize=(12,4.74),gridspec_kw={'width_ratios':[1.25,1]})
fig.subplots_adjust(left=.084,right=.968,bottom=.186,top=.806,wspace=.34)
for ax in (l,r):
 ax.grid(axis='y',color='#dde4ec',lw=.85)
 ax.set_axisbelow(True)
l.axvspan(0,1,color="#e8f5f2",zorder=-5)
l.axhline(0,lw=.9,color='#889eb0')
l.plot(t,g/peak,label="Target",color=teal,lw=3)
l.plot(t,y/peak,label='64 tones',color=red,ls=(0,(4,2)),lw=2.2)
l.legend(loc="upper right",frameon=False,fontsize=11,handlelength=2)
l.set(xlim=(-.30,1.30),ylim=(-1.08,1.09),xlabel="Time in units of the switch duration",ylabel="Tangential pressure / peak magnitude",xticks=[-.25,0,.25,.50,.75,1,1.25])
l.xaxis.set_major_formatter(FuncFormatter(lambda v,i:f"{v:g}".replace('-','−')))
l.set_title("A finite signal spills past the switch",loc='left',fontweight='bold',pad=20,fontsize=14)
tail=np.sqrt(np.cumsum(power[::-1])[::-1]/sum(power))
x=np.arange(32,257)
r.semilogy(x,tail[x],lw=2.6,color=teal)
for i,label,offset in [(32,'87.7%',(-3,-27)),(64,'44.3%',(11,1)),(128,'0.508%',(10,4)),(256,'0.00386%',(-95,4))]:
 r.scatter(i,tail[i],s=55,zorder=2,c=navy,edgecolors='white')
 r.annotate(label,(i,tail[i]),xytext=offset,textcoords="offset points",weight="bold",fontsize=11)
r.set(xlim=(24,264),ylim=(1.5e-5,1.7),xticks=[32,64,128,192,256],xlabel="Tones per stress component",ylabel="Relative error over the time cell")
r.set_yticks([1,.1,.01,.001,.0001],labels=['100%','10%','1%','0.1%','0.01%'])
r.set_title("More tones reduce the error",loc='left',fontweight='bold',pad=20,fontsize=14)
plt.savefig('clocks.png',dpi=150)
