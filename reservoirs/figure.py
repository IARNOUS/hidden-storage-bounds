"""Generate both figures for the nonlinear reservoir examples.

The same record is plotted against time and cumulative volume. The two
lines in panel (b) pass through the last measurement. Their starting
points come from the calibration and the shaded area.
"""
from pathlib import Path
from fractions import Fraction as F
import numpy as np, matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
out=Path(__file__).resolve().parent
ink='#15232B'
soft='#59666b'
light='#9aa4a6'
pair='#b05014'
full='#006977'
mpl.rcParams.update({
    'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':12.5,
    'axes.linewidth':.8, 'axes.edgecolor':soft,'axes.spines.right':False,'axes.spines.top':False,
    'text.color':ink,'axes.labelcolor': ink,'xtick.color':ink,'ytick.color':ink,
    'xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.75,'ytick.major.width':.75,
    'axes.labelsize':13,'xtick.labelsize':11.5,'ytick.labelsize':11.5,'axes.labelpad':5,
    'pdf.fonttype':42,'svg.fonttype':'path','svg.hashsalt':'reservoir-geometry','axes.unicode_minus':False,
})
# Exact geometry for T=1 and three reservoirs.
n=3
Q=F(3)
theta=F(1,2)
K=Q-(n-1)
A=(Q+theta)/2
crossing=(Q-K)/(Q-theta)
L=(Q-K)*crossing/2

def U(s):
    """Horizontal intercept of the line through (s,1) and (A,theta)."""
    return s+(A-s)/(1-theta)

assert (A,L,U(0),U(L))==(F(7,4),F(4,5),F(7,2),F(27,10))
assert Q**2-5*A==theta**2 and Q**2-5*L==5
for s in [0,L]:
    assert (U(s)-A)/(U(s)-s)==theta
fig=plt.figure(figsize=(9.8,3.65))
a=fig.add_axes([.071,.185,.299,.677])
b=fig.add_axes([.481,.185,.495,.677])
for ax,label in [(a,'(a)  Area above the rate limit'), (b,'(b)  Bounds on initial volume')]:
    ax.set_ylim(0,3.23)
    ax.set_yticks([0,.5,1,2,3])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}'))
    ax.set_ylabel(r'Flow rate  $q$')
    ax.set_title(label,fontsize=13.8,fontweight='semibold',loc='left',pad=10)
    ax.set_axisbelow(True)
    ax.spines['left'].set_bounds(0,3.06)
a.set_xlim(0,1.045); a.set_xticks([0,.2,.4,.6,.8,1])
a.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}'))
a.set_xlabel(r'Time  $t$')
a.spines['bottom'].set_bounds(0,1)
a.fill([0,0,float(crossing)],[float(K),float(Q),float(K)],fc='#cbe4e6',ec='none')
a.plot([0,1],[float(Q),float(theta)],color=ink,lw=2,solid_capstyle='round')
a.plot([0,1.01],[1,1],color=full,ls=(0,(4,2)),lw=1.2)
a.plot([float(crossing)]*2,[0,float(K)],color=light,lw=.85,ls=(0,(2,2)))
a.plot(1,.5,'o',ms=5,color=ink)
a.text(.266,1.56,r'$L_3 = 0.8$',ha='center',va='center',fontsize=14,color=full)
a.text(.04, .75,r'$K_3 = 1$',color=full,va='center',fontsize=12)
a.text(.57,2.49,r'$q(t)=3-\frac{5}{2}t$',ha='center',fontsize=12.7)
b.set_xlim(0,3.73)
b.set_xticks([0,.80,1.75,2.70,3.50],['0','0.8','1.75','2.7','3.5'])
b.set_xlabel(r'Volume released  $z$')
b.spines['bottom'].set_bounds(0,3.55)
# Eliminating time gives q(z)^2 = Q^2 - 2*(Q-theta)*z.
z=np.linspace(0,float(A),650)
b.plot(z,np.sqrt(float(Q**2)-2*float(Q-theta)*z),color=ink,lw=2,solid_capstyle='round')
b.text(.095,3.085,r'$Q=3$',va='center',ha='left',fontsize=12)
b.plot([float(L)]*2,[0,1],color=light,lw=.85,ls=(0,(2,2)))
b.plot([1.75,1.75],[0,.5],color=light,lw=.85,ls=(0,(2,2)))
b.annotate('', xy=(.779,1),xytext=(.024,1),arrowprops=dict(arrowstyle='-|>',lw=.95,color=soft,mutation_scale=10))
b.text(.4,1.135,r'$L_3$',ha='center',color=soft)
ls=(0,(4.5,2.4))
for i,(s,color,sty) in enumerate([(F(0),pair,ls),(L,full,'solid')]):
    x=np.array([float(s),float(U(s))])
    b.plot(x,[1,0],color=color,ls=sty,lw=1.75,zorder=3)
    b.plot(x[0],1,'s',color=color,mec='white',mew=.6,ms=5.6,clip_on=False,zorder=5)
    b.plot(x[1],0,'o',mec=color,mew=1.5,mfc='white',ms=6,clip_on=False,zorder=9)
    b.get_xticklabels()[3+i].set_color([full,pair][i])
b.plot(float(A),float(theta),'o',ms=6.8,color=ink,mec='white',mew=.85,zorder=7)
b.annotate(r'$(1.75,\;0.5)$',xy=(1.75,.5),xytext=(2.12,1.115),
        arrowprops=dict(arrowstyle='-',color=soft,lw=.8,shrinkA=2,shrinkB=4),fontsize=12)
legend=[Line2D([0],[0],lw=2,color=ink,label='Observed flow'),
        Line2D([0],[0],lw=1.75,ls=ls,color=pair,label='Final readings'),
        Line2D([0],[0],lw=1.75,color=full,label='Full record')]
b.legend(handles=legend,frameon=False,loc='upper left',bbox_to_anchor=(.521,.989),
         handlelength=2.1,handletextpad=.52,borderpad=.24,fontsize=11.8,labelspacing=.37)
fig.savefig(out/'reservoirs.pdf',metadata={'Title':'Reservoir bounds from rate and cumulative volume','CreationDate':None})
fig.savefig(out/'reservoirs.svg',metadata={'Date':None})
plt.close(fig)

# Figure 2. Plot the very same knots used by the rational checks.
from paired import CURVES, K as threshold
fig=plt.figure(figsize=(3.12,1.58))
ax=fig.add_axes([.149,.214,.806,.724])
ax.set_xlim(0,8.22)
ax.set_ylim(0,5.87)
ax.set_xticks([0,2,4,6,8])
ax.set_yticks([.5,3.5,5.5])
ax.tick_params(labelsize=9.7,length=2.5,pad=2.6,width=.65)
ax.spines['left'].set_bounds(0,5.5)
ax.spines['bottom'].set_bounds(0,8)
ax.spines['bottom'].set_linewidth(.65)
ax.spines['left'].set_linewidth(.65)
ax.text(-.155,.96,r'$q$',transform=ax.transAxes,fontsize=11,ha='center',va='center')
ax.text(1.025,-.116,r'$t$',transform=ax.transAxes,fontsize=11,ha='center',va='center')
ax.fill([0,0,4],[float(threshold),5.5,float(threshold)],fc='#dbecee',ec='none')
ax.fill([0,2,4],[5.5,5,3.5],fc='#79bdc0',ec='none')
ax.plot([0,8],[threshold]*2,color=soft,lw=.8,ls=(0,(2,2.2)))
ax.text(7.95,3.77,r'$K_3$',fontsize=9.8,color=soft,ha='right')
for curve,colour,style,marker in zip(CURVES,[full,ink],['solid',(0,(4,1.9))],['o','s']):
    xx,yy=np.array(curve,dtype=float).T
    ax.plot(xx,yy,color=colour,ls=style,lw=1.45,solid_capstyle='round',zorder=3)
    ax.plot(xx[1],yy[1],marker,ms=3.9,mec='white',mew=.5,color=colour,zorder=4)
ax.plot([0,4,8],[5.5,3.5,.5],'o',ms=3.2,color=ink,clip_on=False,zorder=5)
ax.text(2.18,5.14,'I',fontsize=10.5,color=full,fontweight='bold')
ax.text(6.2,2.47,'II',fontsize=10.5,color=ink,fontweight='bold')
fig.savefig(out/'two-records.pdf',metadata={'Title':'Equal endpoints and release, different storage bounds','CreationDate':None})
fig.savefig(out/'two-records.svg',metadata={'Date':None})
plt.close(fig)
