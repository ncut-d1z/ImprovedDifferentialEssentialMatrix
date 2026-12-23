"""Build PDF figures from frozen CSV data and save compact PNG previews."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fusion import ROOT

DATA = ROOT/"results"
REF = ROOT/"DifferentialEssentialMatrix"/"results"
FIG = ROOT/"paper"/"figures"
FIG.mkdir(exist_ok=True,parents=True)
TEAL,ORANGE,PURPLE,INK = "#066776","#bb4819","#56409b","#102634"
plt.rcParams.update({"font.size":8,"axes.titlesize":8.6,"axes.titleweight":"bold",
                     "axes.spines.top":False,"axes.spines.right":False,
                     "axes.edgecolor":"#9faab3","text.color":INK,"xtick.color":INK,
                     "ytick.color":INK,"legend.frameon":False,"pdf.fonttype":42,
                     "axes.axisbelow":True,"lines.linewidth":1.55,"lines.markersize":3})


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def col(items,k):
    return np.array([float(i[k]) for i in items])


def finish(fig,name):
    fig.savefig(FIG/(name+".pdf"),bbox_inches="tight",pad_inches=.035)
    fig.savefig(DATA/(name+".png"),dpi=220,bbox_inches="tight",pad_inches=.035)
    plt.close(fig)


def strip(axs):
    for ax in axs:
        ax.grid(axis="y",color="#e2e8eb",lw=.6)
        ax.set(xticks=[5,45,90,135,180],xlim=(3,182),xlabel="Separation (deg)")


def sweep():
    data = [r for r in rows(REF/"angles/summary.csv") if r["profile"]=="matched"]
    fig,axs = plt.subplots(1,3,figsize=(7.15,2.1),layout="constrained")
    strip(axs)
    for s,c,m in zip((.1,1,2),(TEAL,ORANGE,PURPLE),("o","s","^")):
        selected = [r for r in data if float(r["sigma_px"])==s]
        x = col(selected,"angle_deg")
        for i,k in enumerate(("mean_error_v0","mean_error_star")):
            axs[i].plot(x,col(selected,k),color=c,marker=m,markevery=5,label=f"{s:g} px")
    axs[0].set_title(r"(a)  $v_0$ error (deg)")
    axs[1].set_title(r"(b)  $v^*$ error (deg)")
    axs[0].set_ylim(0,3.55)
    axs[1].set_ylim(0,33)
    axs[0].legend(loc="center",bbox_to_anchor=(.5,.65),ncol=3,fontsize=6.5,columnspacing=.8,handlelength=1.1)
    axs[2].set_title("(c)  Correlation at 1 px")
    selected = [r for r in data if float(r["sigma_px"])==1]
    for k,c,lab in zip(("corr_y","corr_z","corr_error"),(TEAL,ORANGE,PURPLE),("Y","Z","angle")):
        axs[2].plot(x,col(selected,k),color=c,label=lab)
    axs[2].set_ylim(-.2,1.02)
    axs[2].legend(loc="lower center",ncol=3,fontsize=6.9,columnspacing=.8,handlelength=1.1)
    finish(fig,"geometry")


def fusion():
    d=rows(DATA/"angle.csv")
    x=col(d,"deg")
    fig,axs=plt.subplots(1,2,figsize=(7.1,2.45),layout="constrained")
    ax=axs[0]
    for k,c,m,title in (("v0",TEAL,"o",r"$v_0$"),("independent",ORANGE,"^","no cross term"),
                        ("scalar","#727a83","s","scalar"),("fused",PURPLE,"D","matrix")):
        ax.plot(x,col(d,k),color=c,marker=m,markevery=4,label=title)
    ax.set_title("(a)  Held-out mean error (deg)")
    ax.set(xticks=[0,45,90,135,180],xlabel="Separation (deg)",xlim=(-2,182))
    ax.grid(axis="y",color="#e2e8eb")
    ax.legend(loc="upper center",ncol=2,fontsize=7.1,columnspacing=1.1)
    a,b=ax.get_ylim()
    ax.set_ylim(a,b+.38*(b-a))
    ax=axs[1]
    data = [r for r in rows(DATA/"grid.csv") if r["case"]=="sweep"]
    grid=col(data,"reduction").reshape(36,20).T
    bound=np.max(abs(grid))
    im=ax.imshow(grid,cmap="BrBG",origin="lower",vmin=-bound,vmax=bound,
                 extent=[2.5,182.5,.05,2.05],aspect="auto",interpolation="nearest")
    ax.set_title("(b)  Error reduction vs. $v_0$ (deg)")
    ax.set(xticks=[5,45,90,135,180],yticks=[.1,.5,1,1.5,2],xlabel="Separation (deg)",ylabel="Noise (px/frame)")
    fig.colorbar(im,ax=ax,shrink=.95,pad=.03)
    finish(fig,"gain")


if __name__=="__main__":
    sweep()
    fusion()
