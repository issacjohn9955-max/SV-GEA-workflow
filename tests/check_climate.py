"""Independently resample delivered WorldClim values from a local v2.1 5 arcmin raster directory."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

COLUMNS = ['bio3','bio15','bio18','wind','srad']


def compare(table, rasters):
    data = pd.read_csv(table, sep='\t')
    points = data[['lon','lat',*COLUMNS]].drop_duplicates()
    if points.duplicated(['lon','lat']).any() or not np.isfinite(points).all().all():
        raise ValueError('Ambiguous coordinate or incomplete climate value.')
    row = np.floor((90-points.lat)*12).to_numpy(int)
    col = np.floor((180+points.lon)*12).to_numpy(int)
    if (row<0).any() or (row>=2160).any() or (col<0).any() or (col>=4320).any():
        raise ValueError('Coordinate out of raster bounds.')

    def read(layer):
        with Image.open(rasters/f'wc2.1_5m_{layer}.tif') as raster:
            scale = raster.tag_v2[33550]
            tie = raster.tag_v2[33922]
            if raster.size != (4320,2160) or not np.allclose(scale[:2],1/12) or tie[3:5] != (-180,90):
                raise ValueError(f'Unexpected raster grid: {layer}')
            values = np.asarray(raster)[row,col].astype(float)
            nodata = str(raster.tag_v2.get(42113, '-3.4028234663852886e+38')).strip('\x00')
        values[(values<float(-1e25)) | (values==-9999) | (values==float(nodata))] = np.nan
        return values

    layers = [read('bio_3'),read('bio_15'),read('bio_18')]
    for variable, factor in [('wind',1),('srad',86.4)]:
        layers.append(np.array([read(f'{variable}_{i:02d}') for i in range(1,13)]).mean(axis=0)/factor)
    computed = np.column_stack(layers)
    error = np.abs(computed-points[COLUMNS])
    tolerance = 1e-4
    ok = np.isfinite(computed).all(axis=1) & error.le(tolerance).all(axis=1)
    return {'worldclim':'2.1, 1970-2000, 5 arcminutes', 'individual_rows':len(data),
            'coordinate_groups':len(points), 'distinct_raster_cells':len(set(zip(row,col))),
            'groups_passing_all_five':int(ok.sum()),'groups_failing':int((~ok).sum()),
            'abs_tolerance':tolerance,'max_absolute_error':error.max().to_dict()}


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('aligned_environment',type=Path)
    parser.add_argument('rasters',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    result = compare(args.aligned_environment, args.rasters)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    raise SystemExit(int(result['groups_failing']>0))
