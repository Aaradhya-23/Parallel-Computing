#!/usr/bin/env python3
"""
plot.py - Generate boxplots of execution times for Assignment 2.

Input:  timing_data.csv with columns: P, N, time
        (one row per execution run)

Output: boxplot.png - Time (s) vs Processes (P), one subplot per data size N.

Usage:
    python3 plot.py timing_data.csv
"""

import sys
import csv
import matplotlib.pyplot as plt
import numpy as np

def main():
    if len(sys.argv) < 2:
        print("Usage: python3 plot.py timing_data.csv")
        print("CSV format: P,N,time")
        sys.exit(1)

    datafile = sys.argv[1]

    # Read data
    records = []
    with open(datafile, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            records.append({
                'P': int(row['P']),
                'N': int(row['N']),
                'time': float(row['time'])
            })

    # Separate by grid size N
    sizes = sorted(set(r['N'] for r in records))
    procs = sorted(set(r['P'] for r in records))

    fig, axes = plt.subplots(1, len(sizes), figsize=(6 * len(sizes), 5),
                             sharey=False, squeeze=False)

    for idx, N in enumerate(sizes):
        ax = axes[0][idx]
        data_per_P = []
        labels = []
        for P in procs:
            times = [r['time'] for r in records if r['P'] == P and r['N'] == N]
            if times:
                data_per_P.append(times)
                labels.append(str(P))

        bp = ax.boxplot(data_per_P, labels=labels, patch_artist=True)

        # Color the boxes
        colors = ['#4C72B0', '#55A868', '#C44E52', '#8172B2']
        for patch, color in zip(bp['boxes'], colors[:len(bp['boxes'])]):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)

        ax.set_xlabel('Number of Processes (P)', fontsize=12)
        ax.set_ylabel('Time (seconds)', fontsize=12)
        ax.set_title(f'Grid Size: nx=ny=nz={N}', fontsize=13)
        ax.grid(axis='y', alpha=0.3)

    fig.suptitle('3D Stencil Computation - Execution Time vs Process Count',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig('boxplot.png', dpi=150, bbox_inches='tight')
    print(f"Plot saved to boxplot.png")

if __name__ == '__main__':
    main()
