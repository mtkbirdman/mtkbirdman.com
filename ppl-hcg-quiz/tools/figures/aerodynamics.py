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

# Source diagrams from approved 2023-07 P26 draft 3.
from matplotlib.patches import FancyArrowPatch
from glider_outline import FRONT_WING, FRONT_BODY, FRONT_FIN, FRONT_TAIL
def pressure_center():
    # Schematic pressure field on a smooth cambered section. Not CFD or wind-tunnel data.
    # Integrate the pressure vectors and moments on closed polygon panels.
    from matplotlib.patches import Polygon
    th=np.linspace(0,np.pi,241);x=(1-np.cos(th))/2
    yt=5*.12*(.2969*np.sqrt(x)-.126*x-.3516*x*x+.2843*x**3-.1036*x**4)
    z=.10*x*(1-x)
    pts=np.vstack([np.c_[x,z+yt],np.c_[x[::-1],(z-yt)[::-1]][1:]])
    d=np.diff(pts,axis=0);mid=(pts[:-1]+pts[1:])/2
    ds=np.linalg.norm(d,axis=1);n=np.c_[-d[:,1],d[:,0]]/ds[:,None]
    xx=mid[:,0]; upper=d[:,0]>0
    # Positive stagnation region and suction peak, equal pressure at trailing edge.
    cp=np.where(upper, -1.45*np.sin(np.pi*xx)**.65*(1-.55*xx), .30*np.sin(np.pi*xx)**.75)+.9*np.exp(-xx/.013)
    f=-cp[:,None]*n*ds[:,None];F=f.sum(axis=0)
    moment=np.sum(mid[:,0]*f[:,1]-mid[:,1]*f[:,0]);xcp=moment/F[1]
    assert 0<xcp<1 and F[1]>0
    fig,ax=plt.subplots(figsize=(7.6,4.4),layout='constrained');ax.set(xlim=(-.23,1.17),ylim=(-.36,.53),aspect='equal');ax.axis('off')
    ax.add_patch(Polygon(pts,closed=True,facecolor='#e0eaf4',edgecolor=INK,lw=1.6,zorder=3))
    for mask in [upper,~upper]:
        ids=np.flatnonzero(mask)[::7]
        for j in ids:
            v=-cp[j]*n[j]*.20; a=mid[j];b=a+v
            if cp[j]>0:a,b=a-v,a
            ax.annotate('',xy=b,xytext=a,arrowprops=dict(arrowstyle='-|>',lw=.8,color=RED if cp[j]>0 else BLUE,mutation_scale=7),zorder=2)
    ax.plot([0,1],[0,0],ls='--',color=INK,lw=.9,zorder=4)
    ax.plot([.25,xcp],[0,0],'o',color=GREEN,ms=4,zorder=5)
    v=F/np.linalg.norm(F)*.43
    ax.annotate('',xy=np.array([xcp,0])+v,xytext=(xcp,0),arrowprops=dict(arrowstyle='-|>',color=GREEN,lw=2.5,mutation_scale=18),zorder=6)
    ax.text(xcp+v[0]+.04,v[1],'空気合力',color=GREEN,ha='left',va='center',fontsize=12)
    ax.annotate('空力中心 AC',xy=(.25,0),xytext=(.12,-.10),ha='right',color=INK,fontsize=10,arrowprops=dict(arrowstyle='-',color=INK,lw=.8))
    ax.annotate('風圧中心 CP',xy=(xcp,0),xytext=(xcp+.13,-.11),ha='left',color=GREEN,fontsize=10,arrowprops=dict(arrowstyle='-',color=GREEN,lw=.8))
    for xend,y,label in [(.25,-.17,r'$x_{AC}$'),(xcp,-.235,r'$x_{CP}$'),(1,-.30,r'$c$')]:
        ax.plot([0,0],[0,y],color='gray',lw=.65,ls=':');ax.plot([xend,xend],[0,y],color='gray',lw=.65,ls=':')
        ax.annotate('',xy=(xend,y),xytext=(0,y),arrowprops=dict(arrowstyle='<->',lw=1,color=INK,shrinkA=0,shrinkB=0))
        ax.text(xend/2,y+.012,label,ha='center',va='bottom',fontsize=12)
    ax.text(.92,.40,'負圧',color=BLUE,ha='center');ax.text(.92,.34,'正圧',color=RED,ha='center')
    return fig


def reflex_camber():
    # Thin airfoil theory: Cm,c/4 = pi/4 (A2-A1). Choose an aft-reflexed
    # polynomial mean line with zero theoretical quarter-chord moment.
    m=.025
    th=np.linspace(0,np.pi,2001); x=(1-np.cos(th))/2
    def slope(k):return 4*m*(1-2*x)+k*(1-6*x+6*x*x)
    def cm(k):
        s=slope(k);return .5*np.trapezoid(s*(np.cos(2*th)-np.cos(th)),th)
    k=-cm(0)/(cm(1)-cm(0)); assert abs(cm(k))<1e-10
    xx=np.linspace(0,1,501)
    yt=5*.12*(.2969*np.sqrt(xx)-.126*xx-.3516*xx**2+.2843*xx**3-.1036*xx**4)
    fig,axs=plt.subplots(2,1,figsize=(7.4,4.2),layout='constrained')
    for ax,kk,title,color in zip(axs,[0,k],['通常の正キャンバ翼型','後縁を反らせた翼型（リフレックス）'],[BLUE,ORANGE]):
        z=4*m*xx*(1-xx)+kk*xx*(1-xx)*(1-2*xx)
        ax.fill_between(xx,z-yt,z+yt,color='#e0eaf4');ax.plot(xx,z+yt,color=INK);ax.plot(xx,z-yt,color=INK)
        ax.plot(xx,z,color=color,lw=2,label='平均キャンバ線');ax.plot([0,1],[0,0],color='gray',ls='--',lw=.9,label='翼弦線')
        ax.set(xlim=(-.02,1.02),ylim=(-.09,.12),aspect='equal');ax.axis('off');ax.set_title(title,fontsize=12,loc='left');ax.legend(loc='upper right',fontsize=9,frameon=False,ncol=2)
    return fig


def reflex_camber_moment():
    # NACA Report 563, p.379, Table II, geometric alpha and integrated Cm,c/4.
    a=np.array([-20,-16,-12,-8,-6,-4,-2,0,2,4,8,12,16,18,20,24,30])
    cm=np.array([.030,.035,-.092,-.096,-.096,-.095,-.092,-.091,-.087,-.087,-.084,-.074,-.068,-.063,-.080,-.141,-.146])
    # Report 537 p.527 Fig.10 left panel: manual approximate readings of
    # geometric angle, CL, CD and CP (fraction of chord). Cm,c/4 reconstructed
    # from the resultant normal force; CP is the chord intersection.
    # The left panel is tunnel-wall corrected; not an infinite-span correction.
    b=np.array([0,4,8,12,16,20,24,28,30])
    cl=np.array([.10,.38,.68,.97,1.26,1.52,1.30,1.12,1.04])
    cd=np.array([.012,.019,.035,.065,.11,.17,.29,.40,.45])
    cp=np.array([.25,.24,.24,.24,.25,.27,.30,.33,.36])
    cn=cl*np.cos(np.deg2rad(b))+cd*np.sin(np.deg2rad(b))
    cm_b=(.25-cp)*cn
    fig,axs=plt.subplots(1,2,figsize=(7.6,3.7),layout='constrained',sharex=True,sharey=True)
    for ax,aa,cc,title,col,label in zip(axs,[a,b],[cm,cm_b],['NACA4412','NACA25112'],[BLUE,ORANGE],['表 II の値','図10からの概算']):
        ax.axhline(0,color='gray',ls='--',lw=.8)
        ax.plot(aa,cc,'o-',color=col,lw=1.5,ms=3,label=label)
        ax.set(xlim=(-20,32),ylim=(-.16,.06),xticks=[-20,-10,0,10,20,30],xlabel='迎え角 α [deg]',title=title)
        ax.grid(alpha=.18);ax.tick_params(labelleft=True);ax.legend(fontsize=9,loc='lower left')
    axs[0].set_ylabel(r'$C_{m,c/4}$');fig.suptitle('NACA風洞試験に基づく比較（Re ≈ 310万）',fontsize=12)
    return fig


def incidence_and_aoa(incidence_deg=12., alpha_deg=30.):
    """Angles in degrees; all three lines cross at quarter chord. Schematic."""
    i, alpha = float(incidence_deg), float(alpha_deg)
    if not np.isfinite([i, alpha]).all() or not (0 <= i <= 20 and i <= alpha <= 40):
        raise ValueError("Diagram supports 0 <= incidence <= 20 and incidence <= alpha <= 40 degrees.")
    beta = alpha-i
    fig,ax=plt.subplots(figsize=(7.6,4.0),layout='constrained')
    ax.set(xlim=(-1.02,1.22),ylim=(-.54,.59),aspect='equal');ax.axis('off')
    x=np.linspace(0,1,400)
    yt=5*.12*(.2969*np.sqrt(x)-.126*x-.3516*x*x+.2843*x**3-.1036*x**4)
    camber=.08*x*(1-x)
    t=Affine2D().translate(-.25,0).rotate_deg(-i)
    assert np.allclose(t.transform([.25,0]),[0,0])
    ax.fill_between(x,camber-yt,camber+yt,facecolor='#e0eaf4',edgecolor=INK,transform=t+ax.transData,zorder=2)
    def ray(angle,r):
        a=np.deg2rad(angle);return np.array([r*np.cos(a),r*np.sin(a)])
    for angle,color,ls in [(0,GREEN,'--'),(-i,ORANGE,'-'),(beta,BLUE,':')]:
        p,q=ray(angle,-.95),ray(angle,1.04)
        ax.plot([p[0],q[0]],[p[1],q[1]],color=color,ls=ls,lw=1.5,zorder=3)
    ax.annotate('',xy=ray(beta,-.28),xytext=ray(beta,-.94),arrowprops=dict(arrowstyle='-|>',lw=2,color=BLUE))
    if (i, alpha) != (12., 30.):
        ax.set_ylim(-.78,.78)
    ax.text(-.90,-.37 if (i,alpha)==(12.,30.) else min(-.12,ray(beta,-.90)[1]-.08),'相対気流',ha='left',color=BLUE)
    ax.text(1.14,.045,'機体の縦方向の基準線',ha='right',va='bottom',color=GREEN,fontsize=11)
    ax.text(1.05,-.28 if (i,alpha)==(12.,30.) else ray(-i,1.04)[1]-.08,'翼弦線',ha='right',color=ORANGE)
    for a,b,r,col in [(180-i,180,.46,ORANGE),(180-i,180+beta,.70,BLUE)]:
        theta=np.deg2rad(np.linspace(a,b,100));ax.plot(r*np.cos(theta),r*np.sin(theta),color=col,lw=2,zorder=5)
    ax.annotate('取付角 i',xy=ray(180-i/2,.46),xytext=(-.48,.29),ha='center',color=ORANGE,arrowprops=dict(arrowstyle='-',color=ORANGE,lw=1))
    ax.annotate('迎え角 α',xy=ray(180+beta/2,.70),xytext=(-.79,.42),ha='center',color=BLUE,arrowprops=dict(arrowstyle='-',color=BLUE,lw=1,connectionstyle='angle,angleA=0,angleB=80,rad=0'))
    ax.plot(0,0,'o',color=INK,ms=3,zorder=6)
    ax.annotate('1/4翼弦点',xy=(0,0),xytext=(.16,-.34),ha='center',color=INK,fontsize=10,arrowprops=dict(arrowstyle='-',color=INK,lw=.8))
    ax.text(.99,.48,'角度を誇張した模式図',ha='right',fontsize=10,color=INK)
    assert np.isclose(beta+i,alpha)
    return fig


def boundary_layer_transition():
    # Same Blasius and Reichardt-type velocity laws as boundary_layer().
    # x in m, Re_x=1e6*x. Vertical thickness exaggerated by factor 17.
    # Smoothstep interpolates limiting laminar/turbulent histories; not a transition prediction.
    from scipy.integrate import solve_ivp
    eta=np.linspace(0,6,1501)
    bl=solve_ivp(lambda t,y:[y[1],y[2],-.5*y[0]*y[2]],(0,6),[0,0,.3320573362],t_eval=eta,rtol=1e-9,atol=1e-11)
    eta99=np.interp(.99,bl.y[1],eta)
    def blend(x):
        t=np.clip((x-.38)/.24,0,1);return t*t*(3-2*t)
    def thickness(x):
        return (1-blend(x))*eta99*np.sqrt(x/1e6)+blend(x)*.37*x**.8/1e6**.2
    def profile(x,z):
        Re=1e6*x; dt=.37*x/Re**.2
        u_tau=np.sqrt(.0592/Re**.2/2); yp=z*dt/x*Re*u_tau
        up=np.log1p(.4*yp)/.4+7.8*(1-np.exp(-yp/11)-yp/11*np.exp(-yp/3))
        # Normalize using the same formula evaluated at z=1, not the input grid endpoint.
        yp1=dt/x*Re*u_tau
        up1=np.log1p(.4*yp1)/.4+7.8*(1-np.exp(-yp1/11)-yp1/11*np.exp(-yp1/3))
        return (1-blend(x))*np.interp(z*eta99,eta,bl.y[1])+blend(x)*.99*up/up1
    xx=np.linspace(0,1.04,801); h=17*thickness(xx)
    assert h[0]==0 and np.all(np.diff(h)>=0)
    fig,ax=plt.subplots(figsize=(8.1,4.5),layout='constrained');ax.set(xlim=(-.09,1.20),ylim=(-.12,.60));ax.axis('off')
    ax.fill_between(xx,0,h,color='#e0eaf4',alpha=.8)
    ax.axvspan(.38,.62,color='#f5e7d5',alpha=.35)
    for a,b,col in [(0,.38,BLUE),(.38,.62,GREEN),(.62,1.04,ORANGE)]:
        x=np.linspace(a,b,250);ax.plot(x,17*thickness(x),color=col,lw=2.2)
    ax.plot([0,1.14],[0,0],color=INK,lw=2.5)
    ax.fill_between([0,1.14],-.025,0,color='#aab8c3')
    for x,col in [(.19,BLUE),(.50,GREEN),(.79,ORANGE),(.98,ORANGE)]:
        z=np.linspace(0,1,301);u=profile(x,z);d=17*thickness(x)
        assert np.all(np.diff(u)>=0) and np.isclose(u[0],0) and np.isclose(u[-1],.99)
        ax.plot([x,x],[0,d],color=INK,lw=.8)
        ax.plot(x+.12*u,d*z,color=col,lw=1.8)
        for zz in [.2,.4,.6,.8,1.]:
            ax.annotate('',xy=(x+.12*profile(x,np.array(zz)),d*zz),xytext=(x,d*zz),arrowprops=dict(arrowstyle='-|>',color=col,lw=.9,mutation_scale=9,shrinkA=0,shrinkB=0))
    for x,label,col in [(.19,'層流域',BLUE),(.50,'遷移域',GREEN),(.83,'乱流域',ORANGE)]:
        ax.text(x,.54,label,color=col,ha='center',weight='bold')
    ax.annotate('境界層外縁（u/U = 0.99）',xy=(.88,17*thickness(.88)),xytext=(.66,.46),ha='center',color=INK,arrowprops=dict(arrowstyle='-',color=INK))
    ax.annotate('',xy=(.31,.43),xytext=(.02,.43),arrowprops=dict(arrowstyle='-|>',lw=2,color=BLUE));ax.text(.16,.46,'主流 U',ha='center',color=BLUE)
    ax.text(.02,-.065,'前縁',ha='left');ax.text(.59,-.065,'平板（壁面で u = 0）',ha='center')
    ax.text(.57,-.10,'厚さを誇張した模式図（遷移域は補間）',ha='center',fontsize=10,color=INK)
    return fig


def wingtip_vortices():
    fig,ax=plt.subplots(figsize=(7.6,4.2),layout='constrained');ax.set_aspect('equal');ax.set(xlim=(-3.5,3.5),ylim=(-1.7,1.8));ax.axis('off')
    # Reuse the symmetric frontal outline, omitting the canopy detail for the rear view.
    transform=Affine2D().scale(2/7.45).translate(0,-.225)
    for shape in (FRONT_FIN,FRONT_TAIL,FRONT_WING,FRONT_BODY):patch(ax,shape,transform)
    for x,sign in [(-2,-1),(2,1)]:
        a=np.linspace(.22,.22+sign*2*np.pi,160);r=.88
        ax.plot(x+r*np.cos(a),r*np.sin(a),color=BLUE,lw=1.5,alpha=.8)
        for phi in [0,np.pi/2,np.pi,3*np.pi/2]:
            p=phi-sign*.18;q=phi+sign*.18
            ax.add_patch(FancyArrowPatch((x+r*np.cos(p),r*np.sin(p)),(x+r*np.cos(q),r*np.sin(q)),arrowstyle='-|>',mutation_scale=15,color=BLUE,lw=1.6))
    for x in [-.95,0,.95]:ax.annotate('',xy=(x,-1.04),xytext=(x,-.36),arrowprops=dict(arrowstyle='-|>',color=ORANGE,lw=2))
    ax.text(0,-1.28,'吹き下ろし',ha='center',color=ORANGE);ax.text(-2,1.16,'左翼端：時計回り',ha='center');ax.text(2,1.16,'右翼端：反時計回り',ha='center');ax.text(0,1.65,'後方から見た滑空機（正の揚力）',ha='center',weight='bold')
    return fig


def winglet_effect():
    # Rear view of the right tip only. Vortex locations are illustrative, not a strength comparison.
    fig,axs=plt.subplots(1,2,figsize=(8.1,3.9),layout='constrained')
    for ax,has_winglet,title in zip(axs,[False,True],['ウイングレットなし','ウイングレットあり']):
        ax.set(xlim=(-.2,3.6),ylim=(-1.55,2.15),aspect='equal');ax.axis('off');ax.set_title(title,fontsize=13)
        # Reuse right-hand part of the frontal wing outline; left part is outside the panel.
        from matplotlib.patches import Polygon
        ax.add_patch(Polygon([(-.2,-.12),(1.15,-.025),(2.11,.055),(2.15,-.085),(1.15,-.22),(-.2,-.42)],closed=True,facecolor='#e7edf4',edgecolor=INK,lw=1.4,zorder=2))
        tip=(2.11,-.02)
        if has_winglet:
            from matplotlib.patches import Polygon
            ax.add_patch(Polygon([(2.04,.02),(2.18,-.07),(2.52,1.13),(2.38,1.16)],closed=True,facecolor='#e7edf4',edgecolor=INK,lw=1.4,zorder=3))
        ax.text(.73,.31,'負圧',color=BLUE,ha='center');ax.text(.73,-.65,'正圧',color=ORANGE,ha='center')
        cx,cy=(2.15,.02) if not has_winglet else (2.51,1.13)
        r=.76
        a=np.linspace(-np.pi/2,3*np.pi/2,180)
        ax.plot(cx+r*np.cos(a),cy+r*np.sin(a),color=BLUE,lw=1.8,ls='--' if has_winglet else '-',zorder=4)
        for phi in [-np.pi/2,0,np.pi/2,np.pi]:
            p=phi-.19;q=phi+.19
            ax.add_patch(FancyArrowPatch((cx+r*np.cos(p),cy+r*np.sin(p)),(cx+r*np.cos(q),cy+r*np.sin(q)),arrowstyle='-|>',mutation_scale=13,color=BLUE,lw=1.6,zorder=5))
        if has_winglet:
            ax.annotate('',xy=(1.68,.62),xytext=(2.31,.62),arrowprops=dict(arrowstyle='-|>',color=ORANGE,lw=2));ax.text(.08,.68,'ウイングレット\nの空気力（投影）',color=ORANGE,fontsize=10,ha='left')
            ax.text(1.68,-.92,'後流の渦度分布が変化',ha='center',fontsize=11,color=BLUE)
            ax.text(1.68,-1.23,'誘導抗力を低減できる',ha='center',fontsize=11,color=INK)
        else:
            ax.text(1.68,-.92,'下面から上面への回り込み',ha='center',fontsize=11,color=BLUE)
            ax.text(1.68,-1.23,'反時計回りの翼端渦',ha='center',fontsize=11,color=INK)
    fig.suptitle('後方から見た右翼端（模式図）',fontsize=13)
    return fig

