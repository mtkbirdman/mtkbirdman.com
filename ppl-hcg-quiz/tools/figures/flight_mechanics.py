"""Reconstructed diagrams with a shared glider outline and explicit physics."""
import numpy as np
from matplotlib.patches import Ellipse, Rectangle, FancyArrowPatch
from common import plt,diagram,arrow,text,BLUE,ORANGE,GREEN,RED,INK,FILL
from glider_outline import draw_glider

def glider_polar():
    # Illustrative s(v)=s0+a(v-v0)^2; origin tangent v*=sqrt(v0²+s0/a).
    v0=75.;s0=.65;a=.00025;v=np.linspace(55,160,300);vt=np.sqrt(v0*v0+s0/a);st=s0+a*(vt-v0)**2
    fig,ax=plt.subplots(figsize=(8,4.2),layout='constrained');ax.plot(v,s0+a*(v-v0)**2,color=BLUE,lw=2.5);ax.plot([0,145],[0,145*st/vt],'--',color=ORANGE)
    for x,y,label,color,xy in [(v0,s0,'最小沈下速度',GREEN,(38,1.45)),(vt,st,'最良滑空速度',ORANGE,(108,.15))]:
        ax.axvline(x,ls=':',color=color);ax.scatter(x,y,color=color,zorder=5);ax.annotate(label,xy=(x,y),xytext=xy,color=color,arrowprops={'arrowstyle':'->','color':color})
    ax.set(xlabel='対気速度 [km/h]',ylabel='沈下率 [m/s]',xlim=(0,160),ylim=(2.7,0));ax.grid(alpha=.25);return fig

def dihedral_effect():
    fig,ax=diagram((-8.4,8.4),(-3.1,4.5),(9,4.1));draw_glider(ax,'front')
    ax.plot([-8,8],[0,0],'--',color='#8899aa',lw=.9)
    for x,y,length,label in [(-5,.6,3.2,'大きい揚力'),(5,.6,2.,'小さい揚力')]:arrow(ax,(x,y),(x,y+length),BLUE,2.4);text(ax,x,y+length+.35,label,BLUE)
    ax.add_patch(FancyArrowPatch((-1.6,1.05),(1.6,.55),connectionstyle='arc3,rad=-.75',arrowstyle='-|>',mutation_scale=16,color=GREEN,lw=2));text(ax,0,2.85,'右翼を上げる復元モーメント',GREEN)
    text(ax,-5,-.65,'機体の右側');text(ax,5,-.65,'機体の左側');arrow(ax,(-8,-1.75),(-3,-1.75),ORANGE);text(ax,-5.5,-2.35,'右からの横滑り気流',ORANGE);return fig

def wing_height_effect():
    fig,ax=diagram((-5.3,5.3),(-1.75,1.7),(10,3));
    for x,h,label,msg,col in [(-3.5,.55,'高翼','正の寄与',GREEN),(0,0,'中翼','寄与が比較的小さい',INK),(3.5,-.55,'低翼','負の寄与',ORANGE)]:
        ax.add_patch(Ellipse((x,0),.7,1.6,fc=FILL,ec=INK));ax.add_patch(Rectangle((x-1.5,h-.045),3,.09,fc='#b7d3e8',ec=INK));text(ax,x,1.2,label);text(ax,x,-1.2,msg,col,fontsize=11)
    return fig

def adverse_yaw():
    fig,ax=diagram((-8.2,8.2),(-4.9,4.3),(9,5.4));draw_glider(ax,'top',aileron_colors=('#b7d3e8','#f0c8a2'))
    for x,length,label in [(-5.5,2.6,'抗力大'),(5.5,1.3,'抗力小')]:arrow(ax,(x,-.6),(x,-.6-length),BLUE,2.5);text(ax,x,-.95-length,label,BLUE)
    text(ax,-5.4,1.6,'左翼：補助翼下げ');text(ax,5.4,1.6,'右翼：補助翼上げ');arrow(ax,(0,3.4),(-2.0,3.4),RED);text(ax,-3.8,3.4,'機首が左へ',RED);text(ax,3.8,-4.3,'右ロールを開始');return fig

def banked_turn_forces():
    fig,ax=diagram((-8.4,8.4),(-4.6,5.5),(9,4.9)); phi=35;W=3.0; L=W/np.cos(np.deg2rad(phi))
    for x,a,label in [(-4.3,0,'水平直線飛行'),(4.1,phi,'水平協調旋回')]:
        draw_glider(ax,'front',origin=(x,0),scale=.42,rotation=-a);arrow(ax,(x,0),(x,-W),RED,2.5);text(ax,x,-W-.55,'重量 W',RED);text(ax,x,-4.3,label)
        if a==0:arrow(ax,(x,0),(x,W),BLUE,2.5);text(ax,x+.3,W+.35,'揚力 L',BLUE,ha='left')
        else:
            h=L*np.sin(np.deg2rad(phi));arrow(ax,(x,0),(x+h,W),BLUE,2.5);arrow(ax,(x,0),(x,W),GREEN);arrow(ax,(x,0),(x+h,0),ORANGE);ax.plot([x,x+h,x+h],[W,W,0],':',color='#8899aa');text(ax,x+h+.1,W+.35,'揚力 L',BLUE,ha='left');text(ax,x-.15,W*.65,'L cos φ',GREEN,ha='right');text(ax,x+h*.7,-.35,'L sin φ',ORANGE);text(ax,x+.35,1.1,'φ')
    return fig

# Source diagrams from approved 2023-07 P26 draft 3.
def water_ballast_polar(weight_ratio=1.44, A=.000026, B=16.0):
    # Small-glide-angle parabolic drag polar: w = A V^3 + B/V.
    # Weight ratio k^2; the heavy polar is k*w(V/k), so both
    # optimum speeds and sink rates scale by k, and best L/D is unchanged.
    if not np.isfinite([weight_ratio,A,B]).all() or weight_ratio < 1 or A <= 0 or B <= 0:
        raise ValueError("Weight ratio must be >= 1, and A and B must be positive.")
    k=np.sqrt(weight_ratio); v=np.linspace(18,52,500)
    default=(weight_ratio,A,B)==(1.44,.000026,16.0)
    if not default:
        v=np.linspace(.65*(B/(3*A))**.25,1.65*(B/A)**.25,500)
    def w(v): return A*v**3+B/v
    vm=(B/(3*A))**.25; vb=(B/A)**.25
    fig,ax=plt.subplots(figsize=(7.6,4.4),layout='constrained')
    for scale,color,label in [(1,BLUE,'バラストなし'),(k,ORANGE,f'バラストあり（重量{weight_ratio:g}倍）')]:
        vv=scale*v;ax.plot(vv*3.6,scale*w(v),color=color,lw=2,label=label)
        for vp,marker in [(vm,'o'),(vb,'s')]:ax.plot(scale*vp*3.6,scale*w(vp),marker=marker,color=color,ms=6)
    xx=np.linspace(0,145 if default else k*vb*3.6*1.15,100);ax.plot(xx,w(vb)/(vb*3.6)*xx,ls='--',color='gray',label='原点からの共通接線')
    ax.set(xlim=(0,200),ylim=(3.8,0),xlabel='対気速度 [km/h]',ylabel='沈下率 [m/s]');ax.grid(alpha=.2);ax.legend(loc='lower left',fontsize=10);ax.text(60,.25,'● 最小沈下速度　■ 最良滑空速度',fontsize=10,color=INK)
    if not default:
        ax.set(xlim=(0,k*v[-1]*3.6*1.03),ylim=(k*w(v[-1])*1.1,0))
        ax.texts[0].set_position((k*vb*3.6*.5,k*w(vm)*.35))
    assert np.isclose(3*A*vb**2-B/vb**2,w(vb)/vb)
    return fig

