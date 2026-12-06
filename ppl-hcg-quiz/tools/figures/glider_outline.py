"""Generic 15 m-class sailplane schematic (not a specific aircraft or CAD model).
Coordinates in metres: s aft from nose, lateral and vertical axes. Cubic Bezier
outlines; common approximate dimensions for all three projections. Matplotlib.
Top: nose up, aircraft right to viewer right. Front: aircraft right to viewer left.
Side: nose left. Origin refers to station 0 in side, station 3 in top, wing root in front.
"""
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from matplotlib.transforms import Affine2D

FILL='#e7edf4'; EDGE='#223247'; GLASS='#b7d3e8'
# Each path contains M, C (cubic Bezier), L, Z commands.
TOP_WING=[('M',0, .88),('C',2.5,.86,5.9,.63,7.28,.41),('C',7.60,.35,7.57,.11,7.26,.03),('C',5.2,-.16,2.2,-.40,0,-.42),('C',-2.2,-.40,-5.2,-.16,-7.26,.03),('C',-7.57,.11,-7.60,.35,-7.28,.41),('C',-5.9,.63,-2.5,.86,0,.88),('Z',)]
TOP_TAIL=[('M',0,-2.74),('C',.40,-2.75,1.0,-2.91,1.28,-3.03),('C',1.48,-3.13,1.36,-3.27,1.12,-3.31),('C',.55,-3.37,.2,-3.38,0,-3.39),('C',-.2,-3.38,-.55,-3.37,-1.12,-3.31),('C',-1.36,-3.27,-1.48,-3.13,-1.28,-3.03),('C',-1.0,-2.91,-.40,-2.75,0,-2.74),('Z',)]
TOP_BODY=[('M',0,3),('C',.36,3,.42,2.47,.40,1.88),('C',.41,1.25,.31,.62,.22,.18),('C',.13,-.80,.08,-2.58,.06,-3.40),('C',.04,-3.74,-.04,-3.74,-.06,-3.40),('C',-.08,-2.58,-.13,-.80,-.22,.18),('C',-.31,.62,-.41,1.25,-.40,1.88),('C',-.42,2.47,-.36,3,0,3),('Z',)]
TOP_GLASS=[('M',0,2.63),('C',.27,2.51,.32,2.1,.31,1.73),('C',.30,1.42,.22,1.15,0,.98),('C',-.22,1.15,-.30,1.42,-.31,1.73),('C',-.32,2.1,-.27,2.51,0,2.63),('Z',)]
SIDE_BODY=[('M',0,0),('C',.08,.31,.37,.38,.74,.40),('C',1.08,.40,1.30,.40,1.62,.37),('C',2.02,.30,2.23,.15,2.7,.10),('C',3.9,.01,5.45,.01,6.38,.05),('C',6.62,.05,6.74,.01,6.69,-.08),('C',6.43,-.16,5.40,-.17,4.45,-.19),('C',3.40,-.23,2.8,-.30,2.17,-.36),('C',1.4,-.43,.55,-.40,.22,-.24),('C',.07,-.16,0,-.07,0,0),('Z',)]
SIDE_GLASS=[('M',.47,.37),('C',.70,.56,1.02,.64,1.31,.58),('C',1.67,.51,1.99,.34,2.16,.21),('C',1.70,.29,1.0,.29,.47,.37),('Z',)]
SIDE_FIN=[('M',5.39,.035),('C',5.76,.25,5.93,.67,6.04,1.08),('C',6.11,1.30,6.31,1.31,6.45,1.25),('C',6.55,.91,6.61,.35,6.64,.03),('Z',)]
SIDE_WING=[('M',2.11,.04),('C',2.28,.15,2.65,.13,3.36,-.015),('C',2.84,-.045,2.35,-.08,2.11,.04),('Z',)]
SIDE_TAIL=[('M',5.88,1.15),('C',6.04,1.20,6.4,1.18,6.79,1.12),('C',6.5,1.08,6.11,1.08,5.88,1.15),('Z',)]
FRONT_WING=[('M',0,.07),('C',2.1,.20,5.1,.64,7.36,.93),('C',7.58,.94,7.57,.80,7.34,.77),('C',5.1,.52,2.1,.05,0,-.045),('C',-2.1,.05,-5.1,.52,-7.34,.77),('C',-7.57,.80,-7.58,.94,-7.36,.93),('C',-5.1,.64,-2.1,.20,0,.07),('Z',)]
FRONT_BODY=[('M',0,.60),('C',.32,.60,.41,.29,.40,.02),('C',.40,-.28,.23,-.42,0,-.42),('C',-.23,-.42,-.40,-.28,-.40,.02),('C',-.41,.29,-.32,.60,0,.60),('Z',)]
FRONT_GLASS=[('M',0,.53),('C',.23,.53,.31,.32,.32,.17),('C',.15,.13,-.15,.13,-.32,.17),('C',-.31,.32,-.23,.53,0,.53),('Z',)]
FRONT_FIN=[('M',-.045,.36),('C',-.04,.7,-.06,1.1,-.04,1.22),('C',-.02,1.28,.02,1.28,.04,1.22),('C',.06,1.1,.04,.7,.045,.36),('Z',)]
FRONT_TAIL=[('M',-1.35,1.14),('C',-.6,1.18,.6,1.18,1.35,1.14),('C',1.39,1.10,1.36,1.06,1.29,1.06),('L',-1.29,1.06),('C',-1.36,1.06,-1.39,1.10,-1.35,1.14),('Z',)]
AILERON=[('M',3.65,.08),('C',4.8,.13,6.4,.19,7.23,.20),('L',7.26,.03),('C',5.9,-.10,4.8,-.17,3.65,-.24),('Z',)]

def patch(ax,commands,transform,fill=FILL,edge=EDGE,lw=.95,zorder=2):
    vertices=[]; codes=[]
    for op,*coords in commands:
        if op=='Z': vertices.append(vertices[0]); codes.append(Path.CLOSEPOLY)
        else:
            pts=list(zip(coords[::2],coords[1::2])); vertices.extend(pts)
            codes.extend([{'M':Path.MOVETO,'L':Path.LINETO,'C':Path.CURVE4}[op]]*len(pts))
    p=PathPatch(Path(vertices,codes),facecolor=fill,edgecolor=edge,linewidth=lw,transform=transform+ax.transData,zorder=zorder)
    ax.add_patch(p)
    return p

def draw_glider(ax,view,origin=(0,0),scale=1,rotation=0,aileron_colors=None,lw=.95):
    """Add a schematic, with uniform scale and rotation in plot coordinates."""
    t=Affine2D().scale(scale).rotate_deg(rotation).translate(*origin)
    if view=='top':
        for p in (TOP_WING,TOP_TAIL): patch(ax,p,t,lw=lw)
        if aileron_colors:
            patch(ax,AILERON,Affine2D().scale(-1,1)+t,aileron_colors[0],lw=lw,zorder=3)
            patch(ax,AILERON,t,aileron_colors[1],lw=lw,zorder=3)
        patch(ax,TOP_BODY,t,lw=lw,zorder=4);patch(ax,TOP_GLASS,t,GLASS,lw=lw,zorder=5)
    elif view=='side':
        for p in (SIDE_FIN,SIDE_BODY,SIDE_WING,SIDE_TAIL): patch(ax,p,t,lw=lw)
        patch(ax,SIDE_GLASS,t,GLASS,lw=lw,zorder=3)
    elif view=='front':
        for p in (FRONT_FIN,FRONT_TAIL,FRONT_WING,FRONT_BODY): patch(ax,p,t,lw=lw)
        patch(ax,FRONT_GLASS,t,GLASS,lw=lw,zorder=3)
    else: raise ValueError('view must be top, side, or front')
