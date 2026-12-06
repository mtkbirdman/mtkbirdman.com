"""Reconstructed instrument diagrams. Schematic, not instrument installation drawings."""
import numpy as np
from matplotlib.patches import Rectangle,Circle
from common import plt,diagram,arrow,text,BLUE,ORANGE,GREEN,INK,FILL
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
