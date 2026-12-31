"""Run in appendixC/ after installing matplotlib and Liberation Sans. Draws Figures C.1 and R.1."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "appendixA"))  # tile.py
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from design_review import best_v, cost
exec(Path("sdtco_style.py").read_text())
mpl.rcParams.update({"font.family":FONT,"font.size":7.5,"xtick.labelsize":7,
                     "ytick.labelsize":7,"axes.spines.right":False,"axes.spines.top":False})
def axis(ylabel,xlabel):
    f=plt.figure(figsize=(4.6,2.35))
    a=f.add_axes([.145,.20,.815,.74])
    a.set(xlabel=xlabel,ylabel=ylabel)
    return f,a
f,a=axis("Throughput (GMAC/s)","Whole processing elements")
ns=list(range(293,300))
for step,c,mark in [(None,BLUE,'o-'),(.01,ORANGE,'s--')]:
    a.plot(ns,[1000*best_v(n,step=step)[0] for n in ns],mark,color=c,ms=3.8)
a.set(xticks=ns,xlim=(292.75,299.25),ylim=(850,873))
a.text(293,869,"Continuous voltage",color=BLUE)
a.text(295.1,853,"10 mV steps",color=ORANGE)
a.annotate("0.84 V",(297,865.465),xytext=(297.6,863.9),fontsize=7)
a.text(298,855,"0.83 V",fontsize=7)
save(f,"figC_grid.pdf")
f,a=axis("Energy per vector (nJ)","Vectors per refill, K")
x=np.arange(15,121)
a.plot(x,[cost("F",128,k)[3] for k in x],color=BLUE)
a.axhline(cost("V",128)[3],color=ORANGE,ls="--")
a.axhline(cost("D",64)[3],color=MUTED,ls=":")
a.set(xlim=(14,120),ylim=(20,64))
a.text(80,39,"Digital, 64",color=MUTED)
a.text(80,34,"Vertical, 128",color=ORANGE)
a.text(85,22.8,"Crossbar, 128",color=BLUE)
a.annotate("First win at K = 51",(51,cost("F",128,51)[3]),xytext=(60,51),arrowprops=dict(arrowstyle='-',color=INK,lw=.7))
a.plot(51,cost("F",128,51)[3],'o',ms=4,color=INK)
save(f,"fig_review.pdf")
