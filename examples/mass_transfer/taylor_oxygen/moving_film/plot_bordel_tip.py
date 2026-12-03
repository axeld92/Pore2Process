"""Plot the tip strain on the known cap flow across grid spacings and grid positions."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from pore2process_demo.io import read_json
from .bordel_tip import RECORD


def plot(record, output):
    grids = record['grids']
    h = [grid['spacing_um'] for grid in grids]
    phases = record['moving_initial_offsets_in_cells']
    truth = record['reference']['layer_s_inv'][0]
    fig, (coarse, alignment) = plt.subplots(1, 2, layout='constrained', figsize=(9.6, 3.95))
    for ax in (coarse, alignment):
        ax.axhline(truth, ls='--', lw=1.4, color='#363C41', label='Analytical stretching rate')
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y', lw=.65, color='#DCDFDF')
    for key, color, marker, title in (('continuity', '#146680', 'o', 'From continuity'),
                                      ('normal', '#B45125', 's', 'From normal velocity')):
        means = [grid['moving'][key]['mean'][0] for grid in grids]
        coarse.plot(h, means, color=color, lw=1.7, marker=marker, ms=4.5, label=title)
        rates = grids[-1]['moving']['tip_by_initial_offset_s_inv'][key]
        alignment.scatter(phases, rates, c=color, marker=marker, s=19, zorder=3)
    coarse.set_xscale('log')
    coarse.set_xlim(max(h)*1.06, min(h)/1.09)
    coarse.set_xticks([10, 6.25, 4.55, 3.33, h[-1]], ['10', '6.25', '4.55', '3.33', '2.27'])
    coarse.minorticks_off()
    coarse.set_ylim(45, 109)
    coarse.set_title('Mean over 32 starting positions')
    coarse.set_xlabel('Flow-cell width (µm)')
    coarse.set_ylabel('Normal stretching rate (s⁻¹)')
    alignment.set_title('Individual positions on the 2.27 µm grid')
    alignment.set_xlabel('Initial axial grid offset (fraction of one cell)')
    alignment.set_xlim(-.025, 1.025)
    alignment.set_xticks(np.arange(5)/4)
    alignment.axhline(0, color='#54595B', lw=.9)
    alignment.set_ylabel('Normal stretching rate (s⁻¹)')
    handles, labels = coarse.get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside lower center', ncols=3, frameon=False)
    fig.savefig(output, dpi=180, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    plot(read_json(RECORD), args.output)
