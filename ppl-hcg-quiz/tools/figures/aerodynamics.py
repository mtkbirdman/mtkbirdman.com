"""Reconstructed low-speed aerodynamic teaching diagrams, not measured data."""
import numpy as np
from matplotlib.patches import Polygon,Ellipse,Rectangle
from common import plt,diagram,arrow,text,BLUE,ORANGE,GREEN,INK,FILL
from glider_outline import patch
from matplotlib.transforms import Affine2D

# Schematic smooth positive-camber section, chord 1 (not a named airfoil).
AIRFOIL=[('M',0,0),('C',.015,.08,.35,.16,.65,.09),('C',.8,.065,.94,.025,1,0),('C',.73,.015,.23,-.05,.07,-.024),('C',.025,-.02,0,-.01,0,0),('Z',)]

def center_of_pressure():
    fig,ax=diagram((-.05,1.05),(-.19,.55),(8,4.7));patch(ax,AIRFOIL,Affine2D(),fill=FILL,lw=1.2)
    ax.plot([0,1],[0,0],'--',color='#8899aa');ax.scatter([.25],[0],marker='D',color=INK,zorder=6)
    text(ax,.25,-.11,'空力中心 (25%翼弦)');ax.plot([.25,.25],[-.08,-.015],color=INK)
    # Example thin-airfoil lift slope, constant negative AC moment; xcp/c = .25 - Cm/Cn.
    cm=-.05
    for angle,color in [(2,ORANGE),(6,GREEN),(10,BLUE)]:
        cn=2*np.pi*np.deg2rad(angle+3);xcp=.25-cm/cn
        length=.24*cn; end=(xcp-length*np.sin(np.deg2rad(angle)),length*np.cos(np.deg2rad(angle)))
        ax.scatter([xcp],[0],color=color,zorder=7);arrow(ax,(xcp,0),end,color,2.8);text(ax,end[0]+.03,end[1]+.025,f'迎角 {angle}°',color,ha='left')
    text(ax,0,-.065,'前縁',ha='left');text(ax,1,-.065,'後縁',ha='right');return fig

def wing_planform():
    fig,ax=diagram((-4.7,4.7),(-3.2,1.8),(9,4.8));
    for cx,cy,label,shape in [(-3,0.6,'矩形翼',[(-1.15,-.29),(1.15,-.29),(1.15,.29),(-1.15,.29)]),(0,.6,'テーパ翼',[(-1.15,-.12),(0,-.36),(1.15,-.12),(1.15,.12),(0,.36),(-1.15,.12)]),(3,.6,'楕円翼',None),(-1.5,-1.8,'後退翼',[(-1.15,-.35),(0,.4),(1.15,-.35),(1.15,-.7),(0,-.2),(-1.15,-.7)]),(1.5,-1.8,'前進翼',[(-1.15,.65),(0,-.15),(1.15,.65),(1.15,.30),(0,-.75),(-1.15,.30)])]:
        obj=Ellipse((cx,cy),2.3,.72) if shape is None else Polygon(np.array(shape)+[cx,cy]);obj.set(facecolor=FILL,edgecolor=BLUE,lw=1.5);ax.add_patch(obj);ax.plot([cx,cx],[cy-.8,cy+.85],':',color='#8899aa');text(ax,cx,cy-1,label)
    arrow(ax,(-4.5,.4),(-4.5,1.2),INK);text(ax,-4.5,1.5,'前方');return fig

def aspect_ratio():
    fig,ax=diagram((-7,7),(-2.4,3),(8,3.4)); area=12
    for b,y,label in [(6,1.3,'小さい縦横比'),(12,-1.3,'大きい縦横比（翼面積は同じ）')]:
        c=area/b;ax.add_patch(Rectangle((-b/2,y-c/2),b,c,fc=FILL,ec=BLUE,lw=1.5));text(ax,0,y if b==6 else y+c/2+.35,label)
    ax.annotate('',xy=(6,-2.1),xytext=(-6,-2.1),arrowprops={'arrowstyle':'<->','color':INK});text(ax,0,-2.3,'翼幅 b');return fig

def drag_components():
    v=np.linspace(.6,2.3,400);induced=1/v**2;parasite=.38*v**2
    fig,ax=plt.subplots(figsize=(8,4.2),layout='constrained');ax.plot(v,induced,label='誘導抗力',color=BLUE);ax.plot(v,parasite,label='有害抗力',color=ORANGE);ax.plot(v,induced+parasite,label='全抗力',color=INK,lw=2.5);ax.set(xlabel='対気速度（相対値）',ylabel='抗力（相対値）',ylim=(0,None));ax.legend(ncol=3);ax.grid(alpha=.25);return fig

def flap_types():
    fig,ax=diagram((-2.05,1.72),(-3.9,.6),(9,5.0))
    for i,label in enumerate(('中立','単純フラップ','スプリット・フラップ','隙間フラップ')):
        y=-i*1.12;patch(ax,AIRFOIL,Affine2D().scale(.94).translate(0,y),fill=FILL);text(ax,-1.98,y,label,ha='left')
        hinge=np.array([.94,y]); length=.55; angle=0 if i==0 else -25
        end=hinge+length*np.array([np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))]);start=hinge.copy()
        if i==3:start+=np.array([.09,-.07]);end+=np.array([.09,-.07]);text(ax,1.48,y+.02,'隙間',ORANGE);arrow(ax,(1.02,y-.34),(1.02,y-.02),ORANGE,1.4)
        if i==2: ax.add_patch(Polygon([hinge,hinge+[length,0],hinge+[0,.025]],fc=FILL,ec=INK));start-=np.array([0,.03]);end-=np.array([0,.03])
        ax.add_patch(Polygon([start+[0,.02],end,start+[0,-.02]],fc='#b7d3e8',ec=BLUE,lw=1.2))
    return fig
