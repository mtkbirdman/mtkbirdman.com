"""Generate reconstructed previews, never overwrite approved publication figures."""
import argparse
from pathlib import Path
from common import configure,plt,diagram
from glider_outline import draw_glider
import standard_atmosphere as sa
import aerodynamics as aero
import flight_mechanics as fm
import flight_instruments as fi
import weight_and_balance as wb

ROOT=Path(__file__).resolve().parents[2]
FIGURES={
    'standard-atmosphere-temperature':sa.temperature,'standard-atmosphere':sa.distribution,
    'center-of-pressure':aero.center_of_pressure,'wing-planform':aero.wing_planform,'aspect-ratio':aero.aspect_ratio,
    'drag-components':aero.drag_components,'flap-types':aero.flap_types,'glider-polar':fm.glider_polar,
    'dihedral-effect':fm.dihedral_effect,'wing-height-effect':fm.wing_height_effect,'adverse-yaw':fm.adverse_yaw,
    'banked-turn-forces':fm.banked_turn_forces,'total-energy-comparison':fi.total_energy_comparison,
    'pitot-static-system':fi.pitot_static_system,'compass-acceleration-error':fi.compass_acceleration_error,
    'weight-and-balance':wb.weight_and_balance,
    'boundary-layer':aero.boundary_layer,'boundary-layer-separation':aero.boundary_layer_separation,
    'wing-geometry':aero.wing_geometry,'maccready-ring':fi.maccready_ring,
    'airspeed-indicator-markings':fi.airspeed_indicator_markings,
}

def three_view():
    fig,axs=plt.subplots(1,3,figsize=(12,5),layout='constrained')
    for ax,view,xlim,ylim,label in zip(axs,('top','side','front'),((-8,8),(-.4,7.1),(-8,8)),((-4,3.5),(-.7,1.6),(-.7,1.6)),('上面図','側面図','正面図')):
        ax.set(xlim=xlim,ylim=ylim,aspect='equal');ax.axis('off');ax.set_title(label);draw_glider(ax,view)
    return fig
FIGURES['glider-three-view']=three_view

FIGURES.update({
    'reflex-camber':aero.reflex_camber,
    'wingtip-vortices':aero.wingtip_vortices,
    'water-ballast-polar':fm.water_ballast_polar,
    'incidence-and-aoa':aero.incidence_and_aoa,
    'reflex-camber-moment':aero.reflex_camber_moment,
    'pressure-center':aero.pressure_center,
    'boundary-layer-transition':aero.boundary_layer_transition,
    'winglet-effect':aero.winglet_effect,
    'altimeter-setting-error':fi.altimeter_setting_error,
})
P26_2023_SOURCE_FIGURES={'reflex-camber','wingtip-vortices','water-ballast-polar','incidence-and-aoa','reflex-camber-moment','pressure-center','boundary-layer-transition','winglet-effect','altimeter-setting-error'}

# The 2024-08 source figures used a tight bounding box and 180 dpi.
SOURCE_FIGURES={'boundary-layer','boundary-layer-separation','wing-geometry','maccready-ring','airspeed-indicator-markings'}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=ROOT/'authoring/generated-figures');p.add_argument('--figure',choices=sorted(FIGURES),action='append');a=p.parse_args()
    output=a.output.resolve()
    if output==ROOT/'explanation-fig' or (ROOT/'explanation-fig') in output.parents:
        p.error('Publication directory is protected; use a preview directory.')
    output.mkdir(parents=True,exist_ok=True);configure()
    for name in a.figure or FIGURES:
        fig=FIGURES[name]()
        save_options=dict(dpi=180,bbox_inches='tight',pad_inches=.14) if name in SOURCE_FIGURES else dict(dpi=150) if name in P26_2023_SOURCE_FIGURES else dict(dpi=160)
        for fmt in ('png','svg'):fig.savefig(output/f'{name}.{fmt}',facecolor='white',**save_options)
        plt.close(fig);print(name)
