"""All graphics are drawn at 126 mm for the article. Run experiment.py first."""
import os
os.environ.setdefault('SOURCE_DATE_EPOCH','0')
from pathlib import Path
import numpy as np
from scipy.linalg import expm
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from matplotlib.patches import Circle, Polygon
from matplotlib.lines import Line2D
from experiment import edge_data,c


mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7.7,'pdf.fonttype':42,
                    'mathtext.fontset':'dejavusans','axes.linewidth':.65,
                    'svg.fonttype':'none','svg.hashsalt':'jcn','axes.grid':False,
                    'xtick.direction':'out','ytick.direction':'out',
                    'lines.solid_capstyle':'round','path.simplify':False})
W=126*72/25.4
ink='#172936'; teal='#006B62'; copper='#AC451B'; blue='#245B9F'
grey='#495D6A'; hair='#83959F'; white='white'
cols=[grey,blue,teal]; shapes=['s','^','o']; strokes=[(0,(1.3,1.3)),(0,(4,1.6)),'solid']
Path('figures').mkdir(exist_ok=True)
def start(height):
    global f,H,g
    H=height
    f=plt.figure(figsize=(W/72,H/72))
    g=f.add_axes([0,0,1,1],xlim=(0,W),ylim=(0,H))
    g.axis('off')
def save(n):
    f.savefig('figures/fig%d.pdf'%n,metadata={'Creator':'figures.py'})
    f.savefig('figures/fig%d.svg'%n)
    plt.close(f)
def text(x,y,s,sz=7.8,color=ink,w='normal',a='left',**kw):
    g.text(x,y,s,fontsize=sz,color=color,weight=w,ha=a,va='center',zorder=10,**kw)
def panel(x,y,L,desc=''):
    text(x,y,L,9.2,ink,'bold')
    if desc: text(x+12,y,desc,7.8,ink,'bold')
def line(p,q,c=ink,lw=1.2,sty='solid',z=2):
    g.plot(*zip(p,q),lw=lw,color=c,ls=sty,zorder=z)
def dot(p,r,c,fill=None,z=5):
    g.add_patch(Circle(p,r,edgecolor=c,facecolor=fill or c,lw=.95,zorder=z))
def node(p,label,c,rad=6):
    dot(p,rad,c)
    text(*p,label,8.2,white,'bold','center')
def arrow(p,q,c,sty='solid',lw=1.35,t=.52):
    p,q=np.array(p),np.array(q); e=(q-p)/np.linalg.norm(q-p)
    d=np.array([-e[1],e[0]])
    line(p,q,c,lw,sty)
    v=p+(q-p)*t
    g.add_patch(Polygon([v+e*3,v-e*2.7+2.95*d,v-e*2.7-2.95*d],
                 edgecolor='none',facecolor=c,zorder=4))
def graph(x,y,w,h):
    a=f.add_axes([x/W,y/H,w/W,h/H])
    for side in ['right','top']:a.spines[side].set_visible(False)
    for side in ['bottom','left']:a.spines[side].set_color(grey)
    a.tick_params(colors=ink,labelsize=7.25,pad=2.25,width=.65,length=2.6)
    a.xaxis.label.set_color(ink);a.yaxis.label.set_color(ink)
    return a

def experiments():
    start(116)
    panel(1,109,'A','Exchange the terminals')
    panel(182,109,'B','Rate drawn from storage')
    for i,(y,col) in enumerate([(75,teal),(28,blue)]):
        text(8,y+14,'Reservoir' if not i else 'Pump',7.3,col,a='left')
        text(152,y+14,'Pump' if not i else 'Reservoir',7.3,col,a='right')
        pts=[(23,y),(59,y),(101,y),(137,y)]
        for j in [0,2]:
            u,v=pts[j:j+2]
            arrow(v if i else u,u if i else v,col,t=.48 if i else .56)
        node(pts[0],'s',col,6.6);node(pts[3],'g',col,6.6)
        from matplotlib.patches import Ellipse
        g.add_patch(Ellipse((80,y),43,25,edgecolor=grey,facecolor='white',lw=.85,linestyle=(0,(3,2)),zorder=4))
        text(80,y,'?',10,grey,'bold','center')
        text(14,y-13,r'$J_1$' if not i else r'$I$',8,col,a='center')
        text(145,y-13,r'$I$' if not i else r'$J_2$',8,col,a='center')
    d=np.loadtxt('run1.csv',delimiter=',',skiprows=1)
    t=d[:,0]
    a=graph(208,29,141,64)
    for j,(cl,ls) in enumerate([(teal,'solid'),(blue,(0,(3,1.4)))]):
        a.plot(t,1-d[:,3+j],lw=1.6,color=cl,ls=ls)
    a.set(xlim=(0,85),ylim=(0,1.05),xticks=[0,20,40,60,80],yticks=[0,.5,1],xlabel='Time')
    a.set_yticks([0,.5,1],['0','0.5','1'])
    for i,y in enumerate([.89,.63]):
        a.plot([39,50],[y,y],c=[teal,blue][i],ls=['solid',(0,(3,1.4))][i],lw=1.6)
        a.text(53,y,'$I-J_%d$'%(i+1),va='center',color=[teal,blue][i])
    save(1)

def triangles():
    start(107)
    for i,col in enumerate([teal,blue]):
        x=14+119*i
        panel(x-13,99,'AB'[i],['Pull at g','Pull at s'][i])
        p=[(x,28),(x+40,73),(x+80,28)]
        for u,v in [(0,1),(1,2),(0,2)]:
            if i:u,v=v,u
            arrow(p[u],p[v],col,lw=1.35)
        for j,pp in enumerate(p):
            node(pp,'sag'[j],ink if j!=1 else col,6.5)
            v=[0,1,2][j] if not i else 2-j
            text(pp[0]+(19 if j==1 else 0),pp[1]-(0 if j==1 else 15),
                 ['0',r'$\Delta/2$',r'$\Delta$'][v],8.6,col,a='center')
    panel(234,99,'C','Add the deficits')
    for j,name in enumerate(['s','a','g']):
        x=252+36*j
        for u0,u1,c0 in [(0,j/2,teal),(j/2,1,blue)]:
            if u0==u1:continue
            g.add_patch(plt.Rectangle((x-11,24+u0*55),22,(u1-u0)*55,fc=c0,ec='white',lw=.5))
            text(x,24+(u0+u1)*27.5,r'$\Delta$' if j!=1 else r'$\Delta/2$',8,white,a='center')
        text(x,13,name,8.4,ink,'bold','center')
    save(2)

def network():
    start(163)
    panel(1,155,'A','Storage and passage weights')
    panel(182,155,'B','Narrowing the interval')
    ps=[(9,80),(48,126),(48,80),(48,34),(91,126),(91,80),(91,34),(136,126),(155,80)]
    for u,v,w in edge_data:
        p,q=np.array(ps[u]),np.array(ps[v])
        line(p,q,grey,1.05)
        x,y=(p+q)/2
        text(x,y,str(w),7.5,ink,a='center',bbox=dict(fc='white',ec='none',pad=.6))
    for i,v in enumerate(ps):
        node(v,str(int(c[i])),blue if i==0 or i==8 else teal,7)
    text(9,64,'s',8.5,ink,'bold','center')
    text(155,64,'g',8.5,ink,'bold','center')
    text(2,9,'Disc',7.3,teal,'bold');text(23,9,'Storage',7.3)
    text(75,9,'Edge',7.3,grey,'bold');text(98,9,'Resistance',7.3)
    a=graph(219,34,130,104)
    for j in range(3):
        d=np.loadtxt(f'run{j+1}.csv',delimiter=',',skiprows=1)
        t=d[:,0]; v=d[:,-1]/d[:,-2]-1
        keep=(t>=40)&(t<=120)&(v>0)
        a.plot(t[keep],100*v[keep],color=cols[j],lw=1.55,ls=strokes[j])
        k=np.where((v<=.05)&(v>0))[0][0]
        a.plot(t[k],100*v[k],marker=shapes[j],ms=4.8,mec=white,mew=.45,c=cols[j],zorder=4)
    a.set(yscale='log',ylim=(.004,660),xlim=(40,120),xlabel='Time',ylabel='Relative width (%)')
    a.set_xticks([40,60,80,100,120])
    a.set_yticks([.01,.1,1,5,100],['0.01','0.1','1','5','100'])
    a.yaxis.set_minor_locator(NullLocator())
    a.axhline(5,color=copper,lw=.75,ls=(0,(3,2)))
    for j,name in enumerate(['Linear','Quadratic','Cubic']):
        x=185+58*j
        line((x,5),(x+13,5),cols[j],1.5,strokes[j])
        g.plot(x+6.5,5,marker=shapes[j],c=cols[j],ms=3.7,zorder=5)
        text(x+16,5,name,6.9,cols[j])
    save(4)

def hidden():
    start(124)
    panel(1,117,'A','A weak connection')
    panel(161,117,'B','Storage still hidden at time 10')
    node((10,71),'s',ink,7.1);node((66,71),'g',ink,7.1)
    line((10,71),(66,71),teal,1.55)
    text(38,83,'1',8.3,teal,a='center')
    arrow((126,71),(66,71),copper,sty=(0,(2,1.6)),lw=1.3)
    node((126,71),'z',copper,7.1)
    text(95,83,r'$\varepsilon$',10,copper,a='center')
    text(10,54,'1',8,ink,a='center')
    text(66,54,'1',8,ink,a='center')
    text(126,54,'$K$',8.8,copper,a='center')
    text(69,32,'Conductance above each link',7.35,grey,a='center')
    text(69,20,'Storage below each junction',7.35,grey,a='center')
    # Unit step. Compute finite-time terminal volumes by augmenting the two-node ODE.
    a=graph(201,32,147,68)
    k=np.geomspace(.1,100,121);eps=.001
    data=[]
    for K in k:
        Z=np.array([[-1-eps,eps,0,1],[eps/K,-eps/K,0,0],[-1,0,0,1],[0,0,0,0]])
        p,z,V,_=expm(10*Z)[:,-1]
        ref=1.-np.exp(-10)
        assert abs(p-ref)<=eps and abs(V-ref)<=eps*10
        assert abs(V-p-K*z)<1.e-8
        data.append([K,2+K,(V+ref)/max(p,ref),abs(ref-p)])
    d=np.array(data)
    a.plot(k,d[:,1],c=copper,lw=1.7)
    a.plot(k,d[:,2],c=teal,lw=1.45,ls=(0,(3,1.5)))
    a.set(xscale='log',yscale='log',xlim=(.1,100),ylim=(1.65,150),xlabel='Leaf storage, $K$',ylabel='Total storage')
    a.set_xticks([.1,1,10,100],['0.1','1','10','100'])
    a.set_yticks([2,10,100],['2','10','100'])
    for axis in [a.xaxis,a.yaxis]:axis.set_minor_locator(NullLocator())
    a.text(.18,48,'True total',color=copper,fontsize=7.6)
    a.annotate('',xy=(23,25),xytext=(3.2,50),arrowprops={'arrowstyle':'-','color':copper,'linewidth':.65})
    a.text(4,3.3,'Lower bound',color=teal,fontsize=7.3)
    np.savetxt('leaf.csv',d,delimiter=',',header='leaf_storage,total,lower_at_10,pump_error',comments='')
    save(5)

def tight():
    from sharpness import instance
    start(128)
    panel(1,121,'A','Three junctions suffice')
    panel(155,121,'B','Fraction of storage seen')
    for y,pump in [(88,'g'),(35,'s')]:
        for i,name in enumerate(['s','g','v']):
            xx=12+54*i
            node((xx,y),name,teal if name==pump else ink if i!=2 else copper,6.1)
            text(xx,y-13,'1' if i<2 else '$K$',7.9,grey,a='center')
        if pump=='g':
            arrow((12,y),(66,y),teal)
            arrow((120,y),(66,y),copper)
        else:
            arrow((66,y),(12,y),teal)
            line((66,y),(120,y),hair,1.1,(0,(3,1.6)))
        text(65,y+13,('Pump at g' if pump=='g' else 'Pump at s'),7.3,teal,a='center')
    text(69,6,'Stores before rescaling',7.2,grey,a='center')
    a=graph(184,31,162,77)
    h=np.linspace(.01,1.5,261)
    for k,cl,ls in [(1,teal,'solid'),(10,blue,(0,(4,1.4))),(100,copper,(0,(1.4,1.3)))]:
        a.plot(h,[1/instance(k,v)[6] for v in h],color=cl,lw=1.45,ls=ls)
    a.plot([0,1,1.5],[1,0,0],c=ink,lw=.8)
    a.axhline(1,c=grey,lw=.7)
    a.set(xlim=(0,1.5),ylim=(-.04,1.05),xlabel=r'Imbalance ratio, $\theta$',ylabel=r'$L/C$')
    a.set_yticks([0,.5,1],['0','0.5','1']);a.set_xticks([0,.5,1,1.5],['0','0.5','1','1.5'])
    a.text(1.01,.855,'$K=1$',color=teal,fontsize=7.4)
    a.text(1.04,.38,'$K=10$',color=blue,fontsize=7.4)
    a.annotate('$K=100$',xy=(.89,.14),xytext=(.22,.08),color=copper,fontsize=7.3,arrowprops={'arrowstyle':'-','lw':.55,'color':copper})
    save(3)

if __name__=='__main__':
    experiments();triangles();tight();network();hidden()
