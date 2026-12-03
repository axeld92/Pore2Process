"""Show the actual square-duct bubble and the oxygen entering through its surface."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.ticker import PercentFormatter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

from .surface import H, U, REGIONS, oxygen
from .transport import weights


LABELS = ('Nose', 'Front shoulder', 'Wall film', 'Four corners', 'Rear cap')
COLORS = ('#68568b', '#c17a37', '#207e86', '#598b49', '#b55670')


def draw(mesh, budget, path):
    index = np.argmin(abs(mesh.stars-1.5*oxygen.T1*U/H))
    vertices = mesh.vertices[index]
    fractions = weights(vertices, mesh.tri, mesh.nose_x[index], mesh.body_limits[index, 1], 22.5, 4)[:-1]
    triangles = vertices[mesh.tri]*H*1e6
    outward = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    outward /= np.linalg.norm(outward, axis=1)[:, None]
    light = np.array([-.22, -.65, .73])
    shade = .76+.24*np.maximum(0., outward@light)
    colors = (fractions.T@np.array([to_rgb(c) for c in COLORS]))*shade[:, None]

    fig = plt.figure(figsize=(10.2, 4.45), facecolor='white')
    ax = fig.add_axes([.01, .095, .53, .79], projection='3d', proj_type='ortho')
    ax.add_collection3d(Poly3DCollection(triangles, facecolors=colors, edgecolors=colors, linewidths=.18))
    mins = triangles.min(axis=(0, 1))
    maxs = triangles.max(axis=(0, 1))
    ax.set(xlim=(mins[0], maxs[0]), ylim=(-200, 200), zlim=(-200, 200))
    ax.set_box_aspect((maxs[0]-mins[0], 400, 400), zoom=1.19)
    ax.view_init(elev=17, azim=-72)
    ax.set_axis_off()
    ax.text2D(.51, .04, 'Rear cap    ←     bubble axis     →    nose', transform=ax.transAxes,
              ha='center', color='#424951', fontsize=10)
    fig.text(.05, .925, 'Oxygen transfer around one square-channel bubble', fontsize=16,
             weight='bold', color='#182c38')

    bars = fig.add_axes([.685, .215, .255, .57])
    shares = [budget['regions'][name]['fraction']*100 for name in REGIONS]
    bars.barh(range(len(shares)), shares, height=.60, color=COLORS)
    bars.set_yticks(range(len(shares)), LABELS)
    bars.invert_yaxis()
    bars.set_xlim(0, max(40., max(shares)+5.))
    bars.set_xticks([0, 10, 20, 30, 40])
    bars.xaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    bars.set_xlabel('Share of oxygen entering the liquid', labelpad=7)
    bars.set_axisbelow(True)
    bars.grid(axis='x', linewidth=.6, color='#dfe4e7')
    bars.spines[:].set_visible(False)
    bars.tick_params(length=0, pad=5, colors='#344650')
    for i, share in enumerate(shares):
        bars.text(share+.7, i, f'{share:.1f}%', va='center', fontsize=9, color='#20353f')
    fig.text(.05, .055, '400 µm channel   ·   0.10–0.20 ms exposure   ·   nose flux per initial oxygen deficit 1.9 mm/s',
             fontsize=10, color='#42545e')
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=175, facecolor='white')
    plt.close(fig)
