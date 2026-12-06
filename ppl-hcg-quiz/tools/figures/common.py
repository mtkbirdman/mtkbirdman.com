"""Shared plot styling for reconstructed teaching diagrams (not approved image masters)."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import os

BLUE='#2166a5'; ORANGE='#b85a14'; GREEN='#197965'; RED='#ad3232'; INK='#223247'; FILL='#e0eaf4'

def configure():
    font = os.environ.get('PPL_QUIZ_FONT')
    if not font:
        available = {f.name for f in font_manager.fontManager.ttflist}
        font = next((f for f in ('Noto Sans CJK JP','Noto Sans JP','Yu Gothic','Meiryo','Hiragino Sans','IPAexGothic') if f in available), None)
    if not font:
        raise RuntimeError('Japanese font not found. Install Noto Sans CJK JP or set PPL_QUIZ_FONT.')
    plt.rcParams.update({'font.family':font,'font.size':12,'axes.spines.top':False,'axes.spines.right':False,'axes.unicode_minus':False,'svg.fonttype':'path'})

def diagram(xlim,ylim,size=(8,3.8)):
    fig,ax=plt.subplots(figsize=size,layout='constrained');ax.set(xlim=xlim,ylim=ylim,aspect='equal');ax.axis('off');return fig,ax

def arrow(ax,start,end,color=BLUE,lw=2,**kwargs):
    ax.annotate('',xy=end,xytext=start,arrowprops={'arrowstyle':'-|>','color':color,'lw':lw,'mutation_scale':14,**kwargs})

def text(ax,x,y,s,color=INK,**kwargs):
    ax.text(x,y,s,ha=kwargs.pop('ha','center'),va=kwargs.pop('va','center'),color=color,**kwargs)
