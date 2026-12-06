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

# Source diagrams from approved 2023-07 P26 draft 3.
def _approved_altimeter_setting_error():
    from glider_outline import draw_glider
    fig,ax=plt.subplots(figsize=(6.8,5.5),layout='constrained')
    ax.set(xlim=(-1.8,13.8),ylim=(-1.2,12.2),aspect='equal');ax.axis('off')
    ax.plot([0,0],[0,11.65],color=INK,lw=1.2);ax.text(0,11.9,'高度 [ft]',ha='center',fontsize=11)
    for y in [0,1,9,10]:
        ax.plot([-.16,.16],[y,y],color=INK,lw=1);ax.text(-.29,y,f'{100*y:,}',ha='right',va='center',fontsize=10)
    ax.plot([0,13.3],[0,0],color=INK,lw=2)
    for x in np.arange(.2,13.3,.45):ax.plot([x,x-.28],[0,-.35],color=INK,lw=.65)
    ax.plot([0,8.4],[1,1],color=ORANGE,lw=1.5,ls='--')
    ax.plot([0,10.8],[10,10],color=INK,lw=1,ls=':')
    draw_glider(ax,'side',origin=(8.0,10),scale=.71,lw=1.15)
    ax.annotate('',xy=(5.1,10),xytext=(5.1,1),arrowprops=dict(arrowstyle='<->',color=BLUE,lw=1.8))
    ax.text(5.4,5.8,'計器高度\n900 ft',color=BLUE,ha='left',va='center',fontsize=12)
    ax.annotate('',xy=(11.9,10),xytext=(11.9,0),arrowprops=dict(arrowstyle='<->',color=GREEN,lw=1.6))
    ax.text(12.15,7.7,'対地高度\n約1,000 ft',color=GREEN,ha='left',va='center',fontsize=10)
    ax.text(.25,1.22,'誤設定 29.82 inHg',ha='left',color=ORANGE,fontsize=10)
    ax.text(.25,.18,'正しい QNH 29.92 inHg',ha='left',color=INK,fontsize=10)
    ax.annotate('',xy=(8.5,1),xytext=(8.5,0),arrowprops=dict(arrowstyle='<->',color=ORANGE,lw=1.4))
    ax.text(8.75,.5,'約100 ft',ha='left',va='center',color=ORANGE,fontsize=10)
    ax.text(9.5,2.45,r'$\frac{10\;\mathrm{ft}}{0.01\;\mathrm{inHg}}\times 0.10\;\mathrm{inHg}$'+'\n= 100 ft',ha='center',va='center',fontsize=10,color=INK)
    ax.text(6.6,-.75,'地表面（標高 0 ft）',ha='center',fontsize=11)
    return fig



def altimeter_correction(qnh, setting, indicated_altitude_ft, ground_elevation_ft=0., *,
                         pressure_unit='inHg', feet_per_pressure_unit=None):
    """Near-sea-level pressure-setting approximation, not a true-altitude model.

    Return (signed correction, corrected indication, height above ground), in ft.
    The setting and QNH must be in the same unit. Defaults follow exam approximations.
    """
    factors={'inHg':1000., 'hPa':30.}
    if pressure_unit not in factors:
        raise ValueError('pressure_unit must be inHg or hPa')
    k=factors[pressure_unit] if feet_per_pressure_unit is None else float(feet_per_pressure_unit)
    qnh,setting,indicated_altitude_ft,ground_elevation_ft=map(float,(qnh,setting,indicated_altitude_ft,ground_elevation_ft))
    if not np.isfinite([qnh,setting,indicated_altitude_ft,ground_elevation_ft,k]).all() or min(qnh,setting,k)<=0:
        raise ValueError('Pressures and conversion factor must be positive; all inputs finite.')
    correction=round(k*(qnh-setting),10)
    corrected=indicated_altitude_ft+correction
    return correction,corrected,corrected-ground_elevation_ft


def altimeter_setting_error(qnh=29.92, setting=29.82, indicated_altitude_ft=900.,
                            ground_elevation_ft=0., *, pressure_unit='inHg',
                            feet_per_pressure_unit=None, show_calculation=True):
    """Draw the pressure-setting reference planes and one fixed aircraft position.

    The default case retains the approved layout exactly. Other cases share the
    same calculation and glider outline, with a separate label column to avoid
    collisions between nearby altitude levels. The vertical scale is linear.
    AGL is approximate (temperature and other instrument errors are omitted).
    """
    delta,h,agl=altimeter_correction(qnh,setting,indicated_altitude_ft,ground_elevation_ft,
                                      pressure_unit=pressure_unit,feet_per_pressure_unit=feet_per_pressure_unit)
    if agl<0:
        raise ValueError('Corrected aircraft position is below the specified ground.')
    k=({'inHg':1000.,'hPa':30.}[pressure_unit] if feet_per_pressure_unit is None else float(feet_per_pressure_unit))
    if (qnh,setting,indicated_altitude_ft,ground_elevation_ft,pressure_unit,k,show_calculation)==(29.92,29.82,900.,0.,'inHg',1000.,True):
        return _approved_altimeter_setting_error()
    # Keep the datum and ground separate; zero correction and zero AGL are valid.
    ground=float(ground_elevation_ft); ind=float(indicated_altitude_ft)
    low=min(0.,delta,ground,h); high=max(0.,delta,ground,h)
    scale=10./max(high-low,100.)
    y=lambda v:(v-low)*scale
    fmt=lambda v:f'{v:,.2f}'.rstrip('0').rstrip('.')
    pformat=lambda p:f'{p:.2f}' if pressure_unit=='inHg' else f'{p:g}'
    fig,ax=plt.subplots(figsize=(8.6,5.5),layout='constrained')
    ax.set(xlim=(-1.1,19.2),ylim=(-1.5,12.7),aspect='equal');ax.axis('off')
    ax.plot([0,0],[-.4,11.3],color=INK,lw=1.2);ax.text(0,11.55,'高度 [ft]',ha='center',fontsize=11)
    # If levels are very close, leave all levels visible but avoid overlapping tick text.
    last=-100.
    for v in sorted(set([0.,delta,ground,h])):
        yy=y(v);ax.plot([-.14,.14],[yy,yy],color=INK,lw=1)
        if yy-last>=.44:
            ax.text(-.25,yy,fmt(v),ha='right',va='center',fontsize=10);last=yy
    ax.plot([0,9.9],[y(0),y(0)],color=INK,ls=':',lw=1.1)
    ax.plot([0,9.9],[y(delta),y(delta)],color=ORANGE,ls='--',lw=1.5)
    ax.plot([0,10.1],[y(ground),y(ground)],color=INK,lw=2)
    for x in np.arange(.2,10.1,.45):ax.plot([x,x-.28],[y(ground),y(ground)-.26],color=INK,lw=.65)
    ax.plot([0,9.9],[y(h),y(h)],color=INK,ls=':',lw=1)
    draw_glider(ax,'side',origin=(5.5,y(h)),scale=.55,lw=1.1)
    for x,a,b,col in [(2.4,delta,h,BLUE),(4.0,ground,h,GREEN),(1.0,0,delta,ORANGE)]:
        if abs(y(a)-y(b))>.13:
            ax.annotate('',xy=(x,y(b)),xytext=(x,y(a)),arrowprops=dict(arrowstyle='<->',color=col,lw=1.7,shrinkA=0,shrinkB=0))
    entries=[(INK,f'正しい QNH {pformat(qnh)} {pressure_unit}\n基準面：0 ft'),
             (ORANGE,f'設定値 {pformat(setting)} {pressure_unit}\n基準面：{fmt(delta)} ft'),
             (INK,f'地表面：標高 {fmt(ground)} ft'),
             (BLUE,f'計器高度：{fmt(ind)} ft'),
             (GREEN,f'補正後の指示高度：約 {fmt(h)} ft\n対地高度：約 {fmt(agl)} ft')]
    for yy,(col,label) in zip([11.1,8.8,6.5,4.85,3.15],entries):
        ax.text(10.6,yy,label,color=col,ha='left',va='top',fontsize=10)
    if show_calculation:
        diff=float(qnh)-float(setting)
        ax.text(10.6,.85,f'{fmt(k)} ft/{pressure_unit} × ({diff:.6g} {pressure_unit})\n補正量：{delta:+,.2f}'.rstrip('0').rstrip('.')+' ft',ha='left',va='top',fontsize=10,color=ORANGE)
    return fig
