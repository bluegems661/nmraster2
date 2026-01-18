#!/usr/bin/env python3
"""
Plot 13C HSQC contour from KDE model data.

Usage:
    python scripts/plot_hsqc_contour.py /tmp/ala_ca_ha.json
    python scripts/plot_hsqc_contour.py /tmp/ala_ca_ha.json /tmp/ala_cb_hb.json
"""

import json
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

def plot_hsqc_contour(json_files, output_file=None):
    """Plot 13C HSQC style contour from KDE data."""

    fig, ax = plt.subplots(figsize=(10, 8))

    colors = ['blue', 'red', 'green', 'orange']

    for idx, json_file in enumerate(json_files):
        with open(json_file) as f:
            data = json.load(f)

        c_shifts = np.array(data['data1'])  # 13C
        h_shifts = np.array(data['data2'])  # 1H
        atom1 = data['atom1']
        atom2 = data['atom2']
        aa = data['amino_acid']
        bw1 = data['bandwidth1']
        bw2 = data['bandwidth2']

        print(f"Loaded {len(c_shifts)} points for {aa} {atom1}-{atom2}")
        print(f"  13C range: {c_shifts.min():.2f} - {c_shifts.max():.2f} ppm")
        print(f"  1H range: {h_shifts.min():.2f} - {h_shifts.max():.2f} ppm")

        # Create 2D KDE
        # Expand range slightly for visualization
        c_min, c_max = c_shifts.min() - 3*bw1, c_shifts.max() + 3*bw1
        h_min, h_max = h_shifts.min() - 3*bw2, h_shifts.max() + 3*bw2

        # Create grid
        c_grid = np.linspace(c_min, c_max, 200)
        h_grid = np.linspace(h_min, h_max, 200)
        C, H = np.meshgrid(c_grid, h_grid)
        positions = np.vstack([C.ravel(), H.ravel()])

        # Compute KDE
        values = np.vstack([c_shifts, h_shifts])
        kernel = stats.gaussian_kde(values, bw_method='silverman')
        Z = np.reshape(kernel(positions).T, C.shape)

        # Plot contour with viridis colormap
        # NMR convention: 1H on x-axis, 13C on y-axis, both inverted
        levels = np.linspace(Z.max() * 0.05, Z.max() * 0.95, 12)

        cs = ax.contourf(H, C, Z, levels=levels, cmap='viridis', alpha=0.8)
        ax.contour(H, C, Z, levels=levels, colors='black', linewidths=0.3, alpha=0.5)

        # Add label
        ax.plot([], [], color='green', linewidth=2,
               label=f'{aa} {atom1}-{atom2} (n={len(c_shifts)})')

    # NMR convention: inverted axes
    ax.invert_xaxis()
    ax.invert_yaxis()

    # Set reasonable axis limits for protein NMR
    ax.set_xlim(10, -1)  # 1H: -1 to 10 ppm
    ax.set_ylim(80, 0)   # 13C: 0 to 80 ppm (aliphatic region)

    ax.set_xlabel('¹H Chemical Shift (ppm)', fontsize=12)
    ax.set_ylabel('¹³C Chemical Shift (ppm)', fontsize=12)
    ax.set_title(f'¹³C-HSQC Statistical Distribution - {aa}', fontsize=14)
    ax.legend(loc='upper left')
    ax.grid(True, alpha=0.3, linestyle='--')

    # Add colorbar
    cbar = plt.colorbar(cs, ax=ax, shrink=0.8)
    cbar.set_label('Probability Density', fontsize=10)

    plt.tight_layout()

    if output_file:
        plt.savefig(output_file, dpi=150, bbox_inches='tight')
        print(f"Saved to {output_file}")
    else:
        plt.show()

if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: python plot_hsqc_contour.py <json_file1> [json_file2] [--output file.png]")
        sys.exit(1)

    # Parse args
    json_files = []
    output_file = None
    i = 1
    while i < len(sys.argv):
        if sys.argv[i] == '--output' and i + 1 < len(sys.argv):
            output_file = sys.argv[i + 1]
            i += 2
        else:
            json_files.append(sys.argv[i])
            i += 1

    plot_hsqc_contour(json_files, output_file)
