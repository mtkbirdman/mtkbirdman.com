"""Reconstructed instrument diagrams. Schematic, not instrument installation drawings."""
import numpy as np
from matplotlib.patches import Rectangle,Circle,Polygon
from common import plt,diagram,arrow,text,BLUE,ORANGE,GREEN,RED,INK,FILL
from glider_outline import draw_glider


def total_energy_comparison():
    fig,axs=plt.subplots(1,2,figsize=(12,4.1),layout='constrained')
    # Height profile has a smooth transition from level flight. All noses follow the same path.
    for i,ax in enumerate(axs):
        ax.set(xlim=(0,11),ylim=(-1,6),aspect='equal');ax.axis('off')
        ax.set_title(('① 操縦桿を引いて上昇','② 上昇気流に入って上昇')[i],fontsize=13)
        x=np.linspace(.6,9.7,300);t=np.clip((8.5-x)/7.6,0,1);y=1+2.3*(3*t*t-2*t*t*t)
        if i==1:
            ax.add_patch(Rectangle((.2,.1),6.2,4.6,fc='#e6f2ee',ec='none'))
            for u in np.linspace(.7,5.9,5):arrow(ax,(u,.4),(u,4.0),GREEN,1.2)
            text(ax,3.3,4.45,'上昇気流',GREEN)
        ax.plot(x,y,'--',color=BLUE,lw=1.5)
        for cx in (8.1,4.9,1.6):
            cy=np.interp(cx,x,y);dy=np.interp(cx,x,np.gradient(y,x));rot=np.rad2deg(np.arctan(dy));
            # Place the station ~2.6 m (wing root) on the dashed trajectory.
            scale=.32;angle=np.deg2rad(rot if i==0 else 0);origin=(cx-2.6*scale*np.cos(angle),cy-2.6*scale*np.sin(angle));draw_glider(ax,'side',origin,scale,rot if i==0 else 0,lw=.9)
        arrow(ax,(1.4,3.3),(.35,3.35),BLUE,1.5)
        text(ax,5.5,5.3,('速度 ↓　高度 ↑','速度一定　高度 ↑')[i]);text(ax,5.5,-.6,('通常：上昇　　TE：ほぼ変化しない','通常：上昇　　TE：上昇')[i],fontsize=11)
    return fig


def pitot_static_system():
    fig,ax=diagram((0,10),(0,5),(8.6,4.2))
    ax.plot([.8,2.4,2.4,.8],[3.7,3.7,3.35,3.35],color=INK,lw=2);arrow(ax,(.1,3.52),(.76,3.52),BLUE)
    ax.plot([2.4,7.5,7.5],[3.52,3.52,2.98],color=ORANGE,lw=2.2)
    ax.plot([.75,3.1],[1.3,1.3],color=INK,lw=2);ax.scatter([1.95],[1.3],color=BLUE,zorder=4)
    ax.plot([1.95,1.95,7.5,7.5],[1.3,.85,.85,1.5],color=BLUE,lw=2.2)
    ax.add_patch(Rectangle((6.2,1.5),2.6,1.48,fc=FILL,ec=INK,lw=1.2));text(ax,7.5,2.24,'対気速度計\n全圧 − 静圧')
    text(ax,1.55,4.1,'ピトー管（全圧）');text(ax,1.95,1.65,'静圧孔（静圧）');text(ax,4.6,3.83,'全圧 $p_t$',ORANGE);text(ax,4.6,.53,'静圧 $p_s$',BLUE);return fig


def compass_acceleration_error():
    fig,axs=plt.subplots(1,2,figsize=(8,3.8),layout='constrained')
    for ax,angle,title,col in zip(axs,(35,-35),('加速：北寄り','減速：南寄り'),(BLUE,ORANGE)):
        ax.set(xlim=(-1.4,1.4),ylim=(-1.35,1.5),aspect='equal');ax.axis('off');ax.set_title(title,color=col)
        ax.add_patch(Circle((0,0),1,fc='none',ec='#8899aa',lw=1.3));
        for x,y,s in [(0,1.16,'N'),(1.16,0,'E'),(0,-1.16,'S'),(-1.16,0,'W')]:text(ax,x,y,s)
        arrow(ax,(0,0),(.94,0),'#8899aa',2);theta=np.deg2rad(angle);arrow(ax,(0,0),(.9*np.cos(theta),.9*np.sin(theta)),col,2.8)
    return fig


def maccready_ring():
    # MacCready ring: linear variometer scale, illustrative quadratic sink polar.
    # s(V)=0.65+0.0005(V-70)^2 m/s, V in km/h; c-r=V*s'(V).
    fig,ax=diagram((-1.65,1.65),(-1.34,1.4),size=(6.8,5.4)); ax.add_patch(Circle((0,0),1.03,facecolor='#e7edf4',edgecolor=INK,lw=2)); ax.add_patch(Circle((0,0),.79,facecolor='white',edgecolor=INK,lw=1.3))
    def pt(r,rad):
        a=np.deg2rad(180-24*r); return np.array([np.cos(a),np.sin(a)])*rad
    for r in range(-5,6):
        p=pt(r,.72); q=pt(r,.61); ax.plot(*zip(p,q),color=INK,lw=1.2); p=pt(r-.20 if r==-1 else r,.49); text(ax,*p,f'{r:+d}' if r else '0',fontsize=10)
    for v in [80,90,100,110,120]:
        r=2-v*.001*(v-70); p=pt(r,1.015); q=pt(r,.91); ax.plot(*zip(p,q),color=BLUE,lw=1.5); text(ax,*pt(r-.19 if v==100 else r,.86),str(v),BLUE,fontsize=10)
    p=pt(2,1.02); q=pt(2,.80); arrow(ax,p,q,ORANGE,lw=2); arrow(ax,(0,0),pt(-1,.91),RED,lw=2); ax.add_patch(Circle((0,0),.035,color=INK)); text(ax,.08,.22,'m/s',fontsize=11); text(ax,.12,-.2,'昇降計',fontsize=11); text(ax,.04,-1.19,'外周の青い目盛：推奨対気速度 [km/h]',BLUE,fontsize=11)
    text(ax,-1.52,1.22,'設定指標：+2 m/s',ORANGE,ha='left',fontsize=11); arrow(ax,(-1.05,1.10),pt(2,1.02),ORANGE,lw=1.2); text(ax,-1.55,-.83,'針：−1 m/s\n外周：100 km/h',RED,ha='left',fontsize=10); arrow(ax,(-1.05,-.68),pt(-1,.99),RED,lw=1.1)
    return fig


def airspeed_indicator_markings():
    # Airspeed markings: illustrative IAS scale, separate concentric white and green arcs.
    fig,ax=diagram((-1.65,1.65),(-1.35,1.25),size=(7,5.3)); ax.add_patch(Circle((0,0),1.02,facecolor='#202830',edgecolor='#687587',lw=2));
    def speed_angle(v): return np.deg2rad(225-(v-40)*270/220)
    def spt(v,r): a=speed_angle(v); return np.array([r*np.cos(a),r*np.sin(a)])
    def arc(v0,v1,r,c,lw):
        p=np.array([spt(v,r) for v in np.linspace(v0,v1,180)]); ax.plot(p[:,0],p[:,1],color=c,lw=lw,solid_capstyle='butt')
    arc(66,120,.85,'white',7); arc(77,170,.94,'#55bd76',7); arc(170,250,.94,'#f4cf45',7); ax.plot(*zip(spt(250,.88),spt(250,1.00)),color='#ff6868',lw=3.5)
    for v in range(40,261,10):
        ax.plot(*zip(spt(v,.76),spt(v,.68 if v%20==0 else .72)),color='white',lw=1)
        if v%20==0: text(ax,*spt(v,.59),str(v),'white',fontsize=10)
    a=speed_angle(95); p=spt(95,.62); vertices=[p,spt(95-3,.75),spt(95+3,.75)]; ax.add_patch(Polygon(vertices,closed=True,facecolor='#f4cf45',edgecolor='none'))
    arrow(ax,(0,0),spt(105,.66),'white',lw=2); ax.add_patch(Circle((0,0),.04,color='white')); text(ax,0,-.22,'km/h','white',fontsize=12)
    # Label endpoints by callouts with consistent radial locations.
    for v,r,label,pos,c in [(66,.85,'1.1 V$_{S0}$',(-1.55,-.76),INK),(77,.94,'1.1 V$_{S1}$',(-1.58,.04),GREEN),(120,.85,'V$_{FE}$',(-1.15,1.12),INK),(170,.94,'V$_{RA}$',(1.1,1.1),ORANGE),(250,.94,'V$_{NE}$',(1.52,-.77),RED)]:
        ax.annotate(label,xy=spt(v,r),xytext=pos,ha='center',va='center',fontsize=11,color=c,arrowprops=dict(arrowstyle='-',color=c,lw=1))
    text(ax,0,-1.18,'白：フラップ操作　緑：常用運用　黄：警戒',INK,fontsize=11)
    return fig
