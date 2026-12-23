"""Plot means and local covariance diagnostics from archived CSV files."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from fusion import ROOT
from experiments.plot import read, col

SERIES = [("v0",r"$v_0$","#086980","o"),("star",r"$v^*$","#bb491e","s"),
          ("table","Table","#7252a0","^"),("analytic","Propagated","#15804d","D")]
plt.rcParams.update({"font.size":8,"text.color":"#122c40","axes.labelcolor":"#213e51",
                     "axes.spines.top":False,"axes.spines.right":False,
                     "legend.frameon":False, "pdf.fonttype":42})


def draw(path,figures):
    data=read(path,"ratio")
    angles=read(path,"angle")
    check=read(path,"validation")
    fig,axes=plt.subplots(2,2,figsize=(7.1,4.55))
    fig.subplots_adjust(left=.085,right=.98,top=.845,bottom=.10,hspace=.6,wspace=.31)
    ax,bx,cx,dx=axes.flat
    for name,label,color,marker in SERIES:
        style=dict(color=color,marker=marker,ms=2.8,markevery=3,lw=1.2)
        ax.plot(col(data,"ratio"),col(data,"bias_"+name),**style)
        bx.plot(col(data,"ratio"),col(data,"mean_error_"+name),**style)
        if name!="star":
            cx.plot(col(angles,"angle"),col(angles,"mean_error_"+name),**style)
    for a in ax,bx:
        a.set(xscale="log",yscale="log",xlabel="Center image-speed ratio")
        ticks=[.25,.5,1,2.5,5,10]
        a.set_xticks(ticks,labels=[f"{t:g}" for t in ticks])
        for r in (1,5):
            a.axvline(r,c="#98a9af",ls="--",lw=.6,zorder=0)
    cx.set(xticks=[0,45,90,135,180],xlabel="Separation (deg)",ylim=(.6,1.56))
    for ratio,corr,c,label,m in [('1','0','#4b4d63','1, iid','o'),('5','0','#2869a3','5, iid','s'),
                                  ('5','1','#b96714','5, correlated','^')]:
        group=[r for r in check if r["ratio"]==ratio and r["correlated"]==corr]
        dx.plot(col(group,"sigma_px"),100*col(group,"rel_joint"),marker=m,color=c,
                ms=3,lw=1.2,label=label)
    dx.set(xscale="log",yscale="log",xlabel="Flow noise scale (px/frame)")
    dx.legend(loc="upper left",fontsize=7,borderaxespad=.2)
    for a,title,unit in zip(axes.flat,
        ["(a) Bias of the mean direction","(b) Mean angular error",
         r"(c) Ratio 5, omitting $v^*$","(d) Joint covariance error"],
        ["Bias (deg)","Error (deg)","Mean error (deg)","Relative error (%)"]):
        a.set_title(title,loc="left",weight="bold",fontsize=9)
        a.set_ylabel(unit)
        a.grid(axis="y",color="#d6e0e5",lw=.5)
    fig.legend(handles=[Line2D([],[],color=c,marker=m,label=l,ms=4) for _,l,c,m in SERIES],
               loc="upper center",ncol=4,fontsize=9,bbox_to_anchor=(.5,1.01))
    figures.mkdir(exist_ok=True,parents=True)
    fig.savefig(figures/"propagation.pdf",metadata={"CreationDate":None})
    fig.savefig(path/"propagation.png",dpi=250)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--path",type=Path,default=ROOT/"results"/"propagation")
    p.add_argument("--figures",type=Path,default=ROOT/"paper"/"figures")
    draw(**vars(p.parse_args()))
