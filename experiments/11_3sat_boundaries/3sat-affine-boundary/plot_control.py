"""Draw the tetrahedral 3SAT charge control from the recorded exact results."""
from pathlib import Path
from itertools import combinations
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent


def draw():
    data=json.loads((root/'sat_results.json').read_text())
    fig,axes=plt.subplots(1,2,figsize=(9,4.7))
    fig.subplots_adjust(top=.77,bottom=.17,wspace=.18,left=.05,right=.95)
    fig.text(.07,.91,"Same Gram matrix, different SAT answers",fontsize=19,weight='bold',color='#19283c')
    fig.text(.07,.84,"Each vertex constrains the parity of its three incident edge bits.",fontsize=11,color='#52677a')
    coords=[(0,1.25),(-1,-.52),(1,-.52),(0,.07)]
    for ax,key in zip(axes,['even','odd']):
        row=data['tetrahedron'][key]
        for j,(a,b) in enumerate(combinations(range(4),2),1):
            (x,y),(u,v)=coords[a],coords[b]
            ax.plot([x,u],[y,v],lw=2.2,color='#8192a4',zorder=0)
            mx,my=(x+u)/2,(y+v)/2
            ax.text(mx,my,f'$e_{j}$',ha='center',va='center',fontsize=10,color='#253a4c',
                    bbox=dict(facecolor='white',edgecolor='none',pad=.5))
        for (x,y),q in zip(coords,row['charges']):
            ax.scatter(x,y,s=385,c='#be4722' if q else '#146e73',zorder=2,edgecolor='white',linewidth=1.2)
            ax.text(x,y,str(q),color='white',ha='center',va='center',weight='bold',zorder=3)
        ax.set_aspect('equal')
        ax.set(xlim=(-1.25,1.25),ylim=(-.81,1.5));ax.axis('off')
        ax.set_title(f"{sum(row['charges'])} total charge  ·  {row['count']} models",fontsize=13,pad=3)
    fig.text(.07,.055,"The four clauses at each vertex give the same pairwise sign products for either charge.\n"
             "XOR of the vertex equations counts every edge twice, so an odd total gives 0 = 1.",fontsize=9.5,color='#52677a')
    fig.savefig(root/'tetrahedron_control.png',dpi=155,facecolor='white')
    plt.close(fig)


if __name__=='__main__':draw()
