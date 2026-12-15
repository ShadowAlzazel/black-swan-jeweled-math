"""Plot finite zeros and their exact curves in three transfer models."""

from itertools import product
from pathlib import Path
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from transfer_spectra import BRANCH_POINT, trace_zeros

HERE = Path(__file__).resolve().parent
INK, MUTED, SEA, RED = "#1b3641", "#506973", "#08766f", "#b44334"


def styled(ax, limit):
    ax.set(xlim=limit,ylim=(-1.85,1.85),aspect="equal",xlabel="Real part")
    ax.set_yticks((-1,0,1))
    ax.axhline(0,color="#afc2c1",lw=.8)
    ax.axvline(0,color="#afc2c1",lw=.8)
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="both",labelsize=9,length=0,colors=MUTED)
    ax.xaxis.label.set_color(MUTED)


def draw():
    fig,axes=plt.subplots(1,3,figsize=(12,4.55))
    fig.subplots_adjust(left=.07,right=.97,bottom=.17,top=.76,wspace=.25)
    fig.suptitle("Three spectral geometries", x=.07,y=.975,ha="left",
                 fontsize=23,fontweight="bold",color=INK)
    styled(axes[0],(-2.4,1.32))
    styled(axes[1],(-1.86,1.86))
    styled(axes[2],(-2.58,2.58))
    fig.canvas.draw()
    for ax,title in zip(axes,("Fibonacci","Length 2 or 3","Square torus")):
        fig.text(ax.get_position().x0,.815,title,ha="left",fontsize=14,
                 fontweight="bold",color=INK)
    axes[0].set_ylabel("Imaginary part",color=MUTED)
    axes[0].set_xlabel("Activity z",color=MUTED)
    axes[1].set_xlabel("Activity z",color=MUTED)
    axes[2].set_xlabel("Kac–Ward activity x",color=MUTED)
    axes[0].plot([-2.4,-.25],[0,0],color=SEA,alpha=.55,lw=1.6)
    axes[1].plot([0,0],[-1.85,1.85],color=SEA,alpha=.55,lw=1.6)
    for ax,model in zip(axes,("fibonacci","plastic")):
        zeros=trace_zeros(48,model)
        ax.scatter([z.real for z in zeros],[z.imag for z in zeros],s=19,color=SEA,zorder=3)
    axes[0].scatter([-.25],[0],s=46,color=RED,zorder=4)
    axes[1].scatter([-BRANCH_POINT,BRANCH_POINT],[0,0],s=46,color=RED,zorder=4)
    axes[0].text(.04,.93,"Trace zeros and branch point",transform=axes[0].transAxes,
                 fontsize=9,color=MUTED)
    axes[1].text(.04,.93,"Zeros and subdominant collisions",transform=axes[1].transAxes,
                 fontsize=9,color=MUTED)
    angle=np.linspace(0,2*math.pi,720)
    for center in (-1,1):
        axes[2].plot(center+math.sqrt(2)*np.cos(angle),math.sqrt(2)*np.sin(angle),
                     lw=1.4,color="#6e58a0",alpha=.72)
    for twist, tone in zip(product((0,1),repeat=2),("#654591","#7787a5","#518b86","#a68aa5")):
        roots=[]
        for a,b in product(range(8),range(6)):
            momentum=2*math.cos((2*a+twist[0])*math.pi/8)+2*math.cos((2*b+twist[1])*math.pi/6)
            roots.extend(np.roots([1,momentum,2,-momentum,1]))
        axes[2].scatter([z.real for z in roots],[z.imag for z in roots],s=6,color=tone,alpha=.50)
    silver=math.sqrt(2)-1
    axes[2].scatter([silver],[0],s=46,color=RED,zorder=7)
    axes[2].annotate(r"$\sqrt{2}-1$",xy=(silver,0),xytext=(.53,-1.17),color=RED,fontsize=11,
                     arrowprops=dict(arrowstyle="-",color=RED,lw=.9))
    axes[2].text(.04,.93,"Zeros of individual Fourier blocks",transform=axes[2].transAxes,
                 fontsize=9,color=MUTED)
    fig.savefig(HERE/"spectral_geometries.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    draw()
