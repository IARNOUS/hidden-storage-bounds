"""Draw the paired experiments and the exact region of Theorem 3."""
from pathlib import Path
import os
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import numpy as np

matplotlib.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans',
                            'svg.fonttype':'none','svg.hashsalt':'storage', 'mathtext.fontset':'dejavusans'})
ink,teal,red,muted,rule='#172936','#006B62','#B6471A','#465D6E','#B9C7CE'
fig=plt.figure(figsize=(8.0,3.16))
a=fig.add_axes([0,0,1,1])
a.set(xlim=(0,800),ylim=(0,316))
a.set_axis_off()
def text(x,y,msg,c=ink,size=10.6,weight='normal',align='center'):
    a.text(x,y,msg,color=c,fontsize=size,ha=align,va='center',weight=weight)
text(16,291,'Exchange the two ports',weight='bold',size=12.3,align='left')
text(373,291,'All possible storage totals',weight='bold',size=12.3,align='left')
a.plot([342,342],[14,305],color=rule,lw=.8)
for i,y in enumerate([219,97]):
    left, right=('Reservoir','Pump') if i==0 else ('Pump','Reservoir')
    for x,tag,name in [(51,'s',left),(281,'g',right)]:
        col=teal if name=='Pump' else ink
        text(x,y+37,name,col,9.6,'bold')
        a.add_patch(Circle((x,y),15,facecolor=col,zorder=4))
        a.text(x,y-0.5,tag,fontsize=11,ha='center',va='center',color='white',zorder=5,weight='bold')
    # Interior is a sealed black box. Only the port directions are observed.
    a.add_patch(plt.Rectangle((114,y-25),104,50,facecolor='#eef3f4',edgecolor=muted,linewidth=.8,linestyle='--'))
    text(166,y,'Unknown $C$',size=9.5)
    for x1,x2 in [(66,114),(218,266)]:
        a.add_patch(FancyArrowPatch((x1 if i==0 else x2,y),(x2 if i==0 else x1,y),
                                    arrowstyle='-|>',color=teal,lw=1.3,mutation_scale=11))
    text(90,y-16,r'$J_1$' if i==0 else r'$I$',teal)
    text(242,y-16,r'$I$' if i==0 else r'$J_2$',teal)
text(166,22,r'Keep $L=S/M$ and $\theta=Br/M$',ink,10)
ax=fig.add_axes([.536,.248,.42,.535])
t=np.linspace(0,1.5,451)
f=np.maximum(1-t,0)
ax.fill_between(t,f,1,fc='#CFE9E5',lw=0)
ax.plot(t,np.ones_like(t),color=teal,lw=1.6)
ax.plot(t,f,color=red,lw=1.4,ls=(0,(4,2)))
ax.axvline(1,c=muted,ls=':',lw=1)
ax.set(xlim=(0,1.5),ylim=(-.02,1.045),xticks=[0,.5,1,1.5],yticks=[0,.5,1])
ax.set_xticklabels(['0','0.5','1','1.5'])
ax.set_yticklabels(['0','0.5','1'])
ax.tick_params(labelsize=9,colors=muted,direction='out',length=3)
ax.spines[['right','top']].set_visible(False)
for side in ('left','bottom'):ax.spines[side].set_color(muted)
ax.set_xlabel(r'Imbalance ratio $\theta$',size=10,color=ink,labelpad=1.5)
ax.set_ylabel(r'Fraction $L/C$',size=10,color=ink,labelpad=3)
ax.text(.67,.73,'Possible',fontsize=10,color=teal,weight='bold',ha='center')
ax.text(.28,.15,'Excluded',fontsize=9.3,color=red,ha='center')
ax.text(1.25,.50,'No finite\nupper limit\non $C$',fontsize=9,ha='center',va='center',color=ink)
text(586,18,r'$\max(1-\theta,0)< L/C\leq 1$  for $\theta>0$',ink,10.6)
folder=Path('figures')
folder.mkdir(exist_ok=True)
for ext in ['pdf','svg']:
    fig.savefig(folder/('graphical-abstract.'+ext))

