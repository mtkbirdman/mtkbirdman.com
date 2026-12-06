"""Reconstructed weight and balance schematic using the original glider outline."""
from common import diagram,arrow,text,BLUE,ORANGE,INK
from glider_outline import draw_glider


def weight_and_balance():
    fig,ax=diagram((-.3,7.1),(-1.35,1.7),(8.7,3.7));draw_glider(ax,'side');datum=1.12;cg=2.62
    ax.plot([datum,datum],[-1.05,.92],'--',color=ORANGE,lw=1.8);ax.plot([cg,cg],[-1.05,0],'--',color=BLUE,lw=1.8);ax.scatter([cg],[0],color=BLUE,zorder=6)
    text(ax,datum,1.1,'基準線（デイタム）',ORANGE);text(ax,cg,.65,'重心 CG',BLUE)
    ax.annotate('',xy=(cg,-.94),xytext=(datum,-.94),arrowprops={'arrowstyle':'<->','color':INK,'lw':1.5});text(ax,(datum+cg)/2,-1.17,'重心位置（基準線からの距離）',fontsize=10);return fig
