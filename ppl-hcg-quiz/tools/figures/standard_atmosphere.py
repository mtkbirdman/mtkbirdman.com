"""US Standard Atmosphere 1976 lower model, geopotential height in metres.
Source: NASA/TM-2005-213659 Appendix A, Table A1; dry perfect gas and hydrostatic equilibrium.
"""
import numpy as np
from common import plt,BLUE

HEIGHTS=np.array([0,11000,20000,32000,47000,51000,71000,84852.])
LAPSE=np.array([-.0065,0,.001,.0028,0,-.0028,-.002])
G=9.80665; R=287.05287

def atmosphere(h):
    """Return T [K], p [Pa], rho [kg/m³], for geopotential height 0..84.852 km."""
    h=np.asarray(h,dtype=float)
    if np.any((h<0)|(h>HEIGHTS[-1])): raise ValueError('Outside lower atmosphere model')
    T=np.empty_like(h); p=np.empty_like(h); tb=288.15; pb=101325.
    for i,L in enumerate(LAPSE):
        lo,hi=HEIGHTS[i:i+2]; mask=(h>=lo)&(h<=hi); dh=h[mask]-lo
        T[mask]=tb+L*dh
        p[mask]=pb*np.exp(-G*dh/(R*tb)) if L==0 else pb*(T[mask]/tb)**(-G/(R*L))
        tn=tb+L*(hi-lo); pb=pb*np.exp(-G*(hi-lo)/(R*tb)) if L==0 else pb*(tn/tb)**(-G/(R*L));tb=tn
    return T,p,p/(R*T)

def temperature():
    fig,ax=plt.subplots(figsize=(5.6,6.1),layout='constrained'); T,_,_=atmosphere(HEIGHTS)
    for lo,hi,name,col in [(0,11,'対流圏','#e6f0fa'),(11,51,'成層圏','#eef2f7'),(51,84.852,'中間圏','#e5f0eb')]:
        ax.axhspan(lo,hi,color=col);ax.text(25,(lo+hi)/2,name,ha='right',va='center',fontsize=10)
    ax.plot(T-273.15,HEIGHTS/1000,'o-',color=BLUE);ax.set(xlabel='気温 [℃]',ylabel='ジオポテンシャル高度 [km]',ylim=(0,87),xlim=(-105,30),yticks=HEIGHTS/1000);ax.grid(alpha=.3)
    ax.annotate('15 ℃',(15,0),xytext=(0,8),textcoords='offset points',color=BLUE)
    for h in (11,20): ax.annotate('−56.5 ℃',(-56.5,h),xytext=(-7,5),textcoords='offset points',ha='right',color=BLUE)
    return fig

def distribution():
    h=np.linspace(0,HEIGHTS[-1],1000); T,p,rho=atmosphere(h);fig,axs=plt.subplots(1,3,figsize=(10,6),sharey=True,layout='constrained')
    for ax,v,label,log in zip(axs,(T-273.15,p,rho),('気温 [℃]','気圧 [Pa]','空気密度 [kg/m³]'),(False,True,True)):
        ax.plot(v,h/1000,color=BLUE);ax.set_xlabel(label);ax.grid(alpha=.3);ax.set_ylim(0,86)
        if log:ax.set_xscale('log')
    axs[0].set_ylabel('ジオポテンシャル高度 [km]');return fig
