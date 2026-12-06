"""Reconstructed low-speed aerodynamic teaching diagrams, not measured data."""
import numpy as np
from matplotlib.patches import Polygon,Ellipse,Rectangle,Arc
from common import plt,diagram,arrow,text,BLUE,ORANGE,GREEN,RED,INK,FILL
from glider_outline import patch,draw_glider,TOP_WING
from scipy.integrate import solve_ivp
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


def boundary_layer():
    # Boundary-layer example: two limiting histories, zero pressure gradient, Re_x=1e6.
    # Blasius solution and illustrative turbulent profile with finite near-wall slope.
    Re=1e6; dl=5/Re**.5; dt=.37/Re**.2
    eta=np.linspace(0,6,500)
    bl=solve_ivp(lambda t,y:[y[1],y[2],-.5*y[0]*y[2]],(0,6),[0,0,.3320573362],t_eval=eta,rtol=1e-9,atol=1e-11)
    z=np.linspace(0,1,400); y=dt*z
    # Smooth wall approximation: Reichardt-type log/wake profile normalized at delta.
    u_tau=np.sqrt(.0592/Re**.2/2); yp=y*Re*u_tau
    up=np.log1p(.4*yp)/.4+7.8*(1-np.exp(-yp/11)-yp/11*np.exp(-yp/3))
    ut=.99*up/up[-1]
    fig,ax=plt.subplots(figsize=(6.8,4.3),layout='constrained')
    ax.plot(bl.y[1],eta/Re**.5*1000,color=BLUE,lw=2.4,label='層流（Blasius 解）'); ax.plot(ut,y*1000,color=ORANGE,lw=2.4,label='乱流（模式的な平均速度分布）')
    ax.hlines([dl*1000,dt*1000],0,.99,colors=[BLUE,ORANGE],linestyles='dashed',lw=1)
    ax.text(.04,dl*1000+.55,'層流 δ ≈ 5.0 mm',color=BLUE,fontsize=11); ax.text(.04,dt*1000+.55,'乱流 δ ≈ 23.3 mm',color=ORANGE,fontsize=11)
    ax.set(xlim=(0,1.045),ylim=(0,26),xlabel='流速比  u/U',ylabel='壁面からの距離 y [mm]'); ax.set_xticks([0,.25,.5,.75,1]); ax.grid(alpha=.16); ax.legend(loc='center left',fontsize=10); ax.text(.04, .73, '乱流境界層は層流境界層よりも厚く、\n壁面での速度勾配が大きい。', transform=ax.transAxes, ha='left', va='center', fontsize=11, color=INK); ax.set_title('平板上の境界層の比較（同じ流れ方向位置）',fontsize=13); ax.text(.5,-.23,r'$x=1$ m、$Re_x=10^6$、圧力勾配なし',transform=ax.transAxes,ha='center',fontsize=10,color=INK)
    return fig


def wing_geometry():
    # Geometry: wing area over the fuselage indicated by the same fill, outline from existing model.
    fig=plt.figure(figsize=(7.0,7.4),layout='constrained'); gs=fig.add_gridspec(3,1,height_ratios=[3,1.45,1.8]);
    ax=fig.add_subplot(gs[0]); ax.set(xlim=(-8.7,8.7),ylim=(-4.1,4.1),aspect='equal'); ax.axis('off'); draw_glider(ax,'top'); patch(ax,TOP_WING,Affine2D(),fill='#a9cde7',edge=BLUE,lw=1.1,zorder=6); ax.plot([0,0],[-.42,.88],ls='--',color=INK,lw=.9,zorder=7); ax.annotate('',xy=(7.49,3.5),xytext=(-7.49,3.5),arrowprops=dict(arrowstyle='<->',color=INK,lw=1.4)); ax.vlines([-7.49,7.49],.25,3.6,color=INK,linestyles='dotted',lw=.8); text(ax,0,3.79,'翼幅 b'); text(ax,4.3,-1.0,'翼面積 S',BLUE); arrow(ax,(4.3,-.85),(4.3,.15),BLUE,lw=1.2); text(ax,-8.4,-3.5,'上面図',ha='left',fontsize=11)
    ax=fig.add_subplot(gs[1]); ax.set(xlim=(-8.7,8.7),ylim=(-.7,2.4),aspect='equal'); ax.axis('off'); draw_glider(ax,'front'); ax.plot([0,7.4],[0,0],ls='--',color=INK,lw=1); ax.plot([0,7.4],[0,.85],color=BLUE,lw=1.4); angle=np.degrees(np.arctan2(.85,7.4)); ax.add_patch(Arc((0,0),8,8,theta1=0,theta2=angle,color=ORANGE,lw=1.7)); text(ax,4.65,1.35,'上反角 Γ',ORANGE); arrow(ax,(4.4,1.12),(4,.32),ORANGE,lw=1.2); text(ax,-8.4,-.45,'正面図',ha='left',fontsize=11)
    ax=fig.add_subplot(gs[2]); ax.set(xlim=(-.45,7.2),ylim=(-.85,1.75),aspect='equal'); ax.axis('off'); draw_glider(ax,'side'); ax.plot([.0,6.85],[.04,.04],ls='--',color=INK,lw=1.1,zorder=7); ax.plot([2.11,3.36],[.04,-.015],color=BLUE,lw=2,zorder=8); text(ax,3.8,.86,'機体の縦方向の基準線',ha='center',fontsize=11); arrow(ax,(4,.64),(4,.04),INK,lw=1.1); text(ax,2.9,-.63,'翼弦線',BLUE,fontsize=11); arrow(ax,(2.9,-.48),(2.65,.016),BLUE,lw=1.1); text(ax,6.8,-.62,'側面図',ha='right',fontsize=11); ax.plot([3.36,4.5],[-.015,.04-(4.5-2.11)*.055/1.25],color=BLUE,lw=1,ls=':',zorder=8); ax.add_patch(Arc((2.11,.04),4.0,4.0,theta1=-np.degrees(np.arctan(.055/1.25)),theta2=0,color=ORANGE,lw=2,zorder=9)); text(ax,3.7,1.48,'取付角：翼弦線と縦方向の基準線との角度',ORANGE,fontsize=11)
    return fig


# Symmetric NACA 0012 section, closed trailing edge; chord normalized to 1.
def naca0012_surface(x):
    return 0.6*(0.2969*np.sqrt(x)-0.1260*x-0.3516*x**2+0.2843*x**3-0.1036*x**4)

def naca0012_slope(x):
    return 0.6*(0.2969/(2*np.sqrt(x))-0.1260-2*0.3516*x+3*0.2843*x**2-4*0.1036*x**3)

# u/U_e: cubic Hermite separation_profile, u(0)=0, u(1)=1, u'(1)=0;
# u'(0)=a controls attached flow, separation and reverse flow.
def separation_profile(z,a):
    return a*z+(3-2*a)*z**2+(a-2)*z**3

def boundary_layer_separation():
    fig,ax=diagram((-.055,1.145),(-.155,.365),size=(8.6,4.4))
    x=np.linspace(0,1,700); ys=naca0012_surface(x)
    ax.fill_between(x,-ys,ys,color=FILL,zorder=1)
    ax.plot(x,ys,color=INK,lw=1.8,zorder=4); ax.plot(x,-ys,color=INK,lw=1.8,zorder=4)
    # Streamwise tangent and wall-normal axes, tangent arrows scaled by local external velocity.
    stations=[(.18,.070,.105,.80),(.39,.095,.092,.30),(.60,.125,.082,0.),(.83,.198,.076,-1.55)]
    for x0,h,scale,a in stations:
        origin=np.array([x0,naca0012_surface(x0)])
        t=np.array([1.,naca0012_slope(x0)]); t/=np.linalg.norm(t)
        n=np.array([-t[1],t[0]])
        z=np.linspace(0,1,501); u=separation_profile(z,a)
        assert abs(u[0])<1e-12 and abs(u[-1]-1)<1e-12
        assert (u[1]>0 if a>0 else u[1]<0 if a<0 else abs(a)<1e-12)
        pts=origin+z[:,None]*h*n+u[:,None]*scale*t
        ax.plot(*zip(origin,origin+h*n),color=INK,lw=.8,alpha=.65,zorder=3)
        ax.plot(pts[:,0],pts[:,1],color=BLUE,lw=1.8,zorder=5)
        if a<0:
            mask=u<0; ax.plot(pts[mask,0],pts[mask,1],color=RED,lw=2.1,zorder=6)
        for zz in ([.09,.20,.34,.5,.72,.91,1.] if a<0 else [.20,.4,.6,.8,1.]):
            start=origin+zz*h*n; vel=separation_profile(zz,a); end=start+vel*scale*t
            if abs(vel*scale)>.0025:
                ax.annotate('',xy=end,xytext=start,arrowprops=dict(arrowstyle='-|>',color=RED if vel<0 else BLUE,lw=1.05,mutation_scale=8,shrinkA=0,shrinkB=0),zorder=7)
        ax.scatter(*origin,s=10,color=INK,zorder=8)
    # Separating streamline leaves tangentially from x_s; schematic smooth path.
    xs=.60; xsep=np.linspace(xs,1.12,300)
    ysep=naca0012_surface(np.minimum(xsep,1)) + 1.00*(xsep-xs)**2
    # Offset vanishes with zero first derivative at separation; extrapolate trailing edge tangent.
    ysep=np.where(xsep<=1,ysep,naca0012_surface(1)+naca0012_slope(1)*(xsep-1)+1.00*(xsep-xs)**2)
    ax.plot(xsep,ysep,color=ORANGE,lw=1.7,ls='--',zorder=3)
    ax.scatter(xs,naca0012_surface(xs),s=34,color=RED,zorder=9)
    ax.annotate('零（剥離点）',xy=(xs,naca0012_surface(xs)),xytext=(.60,-.095),ha='center',va='center',fontsize=12,color=RED,arrowprops=dict(arrowstyle='-',color=RED,lw=1.1))
    ax.annotate('負（逆流）',xy=(.82,.069),xytext=(.86,-.095),ha='center',va='center',fontsize=12,color=RED,arrowprops=dict(arrowstyle='-',color=RED,lw=1.1))
    ax.annotate('剥離した流れ',xy=(1.03,np.interp(1.03,xsep,ysep)),xytext=(.98,.31),ha='center',va='center',fontsize=12,color=ORANGE,arrowprops=dict(arrowstyle='-',color=ORANGE,lw=1.1))
    text(ax,.30,.232,'境界層の速度分布',BLUE,fontsize=12)
    ax.annotate('',xy=(.478,.149),xytext=(.38,.218),arrowprops=dict(arrowstyle='-',color=BLUE,lw=1))
    arrow(ax,(.04,.31),(.24,.31),INK,lw=1.4); text(ax,.14,.34,'主流',fontsize=11)
    arrow(ax,(.33,.29),(.77,.29),INK,lw=1.3); text(ax,.55,.327,'流れ方向に静圧が増加',fontsize=12)
    for px in [.18,.39]:
        text(ax,px,-.095,'正',BLUE,fontsize=12)
    text(ax,.52,-.137,'壁面での速度勾配',fontsize=11)
    return fig
