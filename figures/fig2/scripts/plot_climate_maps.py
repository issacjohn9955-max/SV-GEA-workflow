"""Publication and presentation maps for all frozen WorldClim gradients."""
import argparse
import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

from plot_fig2 import compare, load, pd
from figures.shared.contract import CLIMATE, ENV, FIGURES, FROZEN_GROUPS, UNIT
from figures.shared.v2 import heading, rings, save

BOUNDS = (-93, 153, -10, 69)


def render(out, raster_dir):
    audit = compare(FROZEN_GROUPS, raster_dir)
    if audit['groups_failing'] != 0:
        raise ValueError('WorldClim re-extraction differs from frozen proxy climate values.')
    groups = pd.read_csv(FROZEN_GROUPS, sep='\t')
    if not (groups.lon.between(*BOUNDS[:2]) & groups.lat.between(*BOUNDS[2:])).all():
        raise ValueError('Map extent would omit one or more climate proxy points.')
    overlays = rings() + rings('china_provinces.geojson')
    no_data = '#ecf1f3'
    metadata = {}
    for env in ENV:
        layers = [f'bio_{env[3:]}'] if env.startswith('bio') else [f'{env}_{i:02d}' for i in range(1, 13)]
        values = load(layers[0], raster_dir)
        for name in layers[1:]:
            values += load(name, raster_dir)
        conversion = 86.4 if env == 'srad' else 1
        values /= len(layers) * conversion
        lo, hi = np.nanpercentile(values, [2, 98])
        metadata[env] = {'raster_layers': layers, 'min_color': float(lo), 'max_color': float(hi),
                         'color_percentiles_global_valid_cells': [2, 98], 'units': UNIT[env],
                         'monthly_mean_divisor': len(layers), 'unit_conversion_divisor': conversion}
        west, east = (int((x+180)*12) for x in BOUNDS[:2])
        north, south = (int((90-y)*12) for y in BOUNDS[2:][::-1])
        view = values[north:south, west:east]
        size = (10, 5.0)
        fig, ax = plt.subplots(figsize=size)
        ax.set_facecolor(no_data)
        cmap = LinearSegmentedColormap.from_list(env, ['#f7f6eb', CLIMATE[env]])
        cmap.set_bad(no_data)
        image = ax.imshow(view, extent=BOUNDS, origin='upper', cmap=cmap, vmin=lo, vmax=hi,
                          interpolation='nearest', rasterized=True)
        ax.add_collection(LineCollection(overlays, colors='#475962', linewidths=.26, alpha=.7, zorder=2))
        ax.scatter(groups.lon, groups.lat, s=16, color='#263943', edgecolor='white', linewidth=.6, zorder=3)
        ax.set(xlim=BOUNDS[:2], ylim=BOUNDS[2:], xlabel='Longitude (°)', ylabel='Latitude (°)')
        ax.set_aspect('equal')
        color = fig.colorbar(image, ax=ax, orientation='horizontal', shrink=.56, pad=.21, extend='both')
        color.set_label(UNIT[env])
        heading(fig, f'{env.upper()} climate gradient',
                'WorldClim 2.1 · 1970–2000 · 5 arc-minutes · 84 representative climate points')
        fig.subplots_adjust(left=.10, right=.96, bottom=.13, top=.84)
        save(fig, out / 'output/v2' / 'paper', f'Fig2A_{env.upper()}')
    path = out / 'validation'
    path.mkdir(exist_ok=True, parents=True)
    (path / 'v2_worldclim_render.json').write_text(json.dumps({
        'status': 'PASS', 'point_audit': audit, 'bounds': BOUNDS, 'projection': 'plate carree',
        'missing': 'GDAL nodata, -9999 and values smaller than -1e25. Monthly averages require all 12 values.',
        'style': 'Color scales use global finite P2/P98 without changing values or frozen point exposure.',
        'panels': metadata,
    }, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=FIGURES / 'fig2')
    parser.add_argument('--rasters', type=Path, default=os.getenv('SV_WORLDCLIM_RASTERS'))
    args = parser.parse_args()
    if args.rasters is None:
        parser.error('Provide --rasters or set SV_WORLDCLIM_RASTERS.')
    render(args.out, args.rasters)
