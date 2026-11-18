"""
hotspot_slope_check.py — are stress hotspots steeper at fine scale than the
model's 2 m slope says?

The stress model works on the 2 m grid of micromet_loading.py.  This check
recomputes slope from the drone surface (5 cm DSM, block-averaged to 0.25–3 m)
and from the 3DEP lidar (1 and 2 m), and compares hotspot cells (the P95
nucleation-potential patches of ≥ 2 cells, as in <slug>_nucleation.kml) with
the other open start-zone cells.  For sub-2 m slopes it also reports the
steepest sub-cell inside each 2 m hotspot cell.

The drone DSM includes canopy, but forest and forest-edge cells are excluded
from both groups.  Its constant vertical datum offset does not affect slope.

Needs <slug>_loading_grids.npz from micromet_loading.py (default run).
Usage:  python src/hotspot_slope_check.py --site sisters
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from osgeo import gdal
from scipy import ndimage as ndi

gdal.UseExceptions()
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline import SITES, FIGURES                    # noqa: E402
from micromet_loading import horn_slope                # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--site', default='sisters', choices=list(SITES))
    ap.add_argument('--pctile', type=float, default=95.0, help='hotspot percentile of start-zone potential')
    a = ap.parse_args()
    cfg = SITES[a.site]; d = cfg['data_dir']
    slug = cfg['name'].lower().replace(' ', '_')
    g = np.load(FIGURES / f'{slug}_loading_grids.npz', allow_pickle=False)
    gt = tuple(float(v) for v in g['gt']); wkt = str(g['wkt'])
    H, W = g['slope_deg'].shape
    zones = g['zones']; names = [str(n) for n in g['zone_names']]
    P = np.where(g['region'] & ~g['forest'], g['potential'].astype('f8'), np.nan)
    inz = zones.any(0)
    thr = np.percentile(np.nan_to_num(P[inz]), a.pctile)
    lab, n = ndi.label(inz & (np.nan_to_num(P) >= thr) & (np.nan_to_num(P) > 0), np.ones((3, 3)))
    sz = ndi.sum(np.ones_like(lab), lab, np.arange(1, n + 1))
    hot = np.isin(lab, [i + 1 for i, s in enumerate(sz) if s >= 2])
    other = inz & np.isfinite(P) & ~hot
    bounds = (gt[0], gt[3] + H * gt[5], gt[0] + W * gt[1], gt[3])
    dsm = d / '260922_Sisters_Full_Ground-DSM.tiff'
    dem = d / cfg['source_raster']

    def warp(path, r):
        return gdal.Warp('', str(path), format='MEM', outputBounds=bounds, xRes=r, yRes=r,
                         resampleAlg='average', dstNodata=np.nan,
                         overviewLevel='NONE').ReadAsArray().astype('f8')

    def to_grid(arr, r, alg):
        m = gdal.GetDriverByName('MEM').Create('', arr.shape[1], arr.shape[0], 1, gdal.GDT_Float64)
        m.SetGeoTransform((bounds[0], r, 0, bounds[3], 0, -r)); m.SetProjection(wkt)
        m.GetRasterBand(1).WriteArray(arr); m.GetRasterBand(1).SetNoDataValue(np.nan)
        return gdal.Warp('', m, format='MEM', outputBounds=bounds, xRes=gt[1], yRes=-gt[5],
                         resampleAlg=alg, dstNodata=np.nan).ReadAsArray().astype('f8')

    rows = {'model (3DEP 2 m)': (g['slope_deg'].astype('f8'), None)}
    for r in (1.0, 2.0):
        rows[f'3DEP {r:g} m'] = (to_grid(horn_slope(warp(dem, r), r), r, 'average'), None)
    for r in (0.25, 0.5, 1.0, 2.0, 3.0):
        s = horn_slope(warp(dsm, r), r)
        rows[f'drone {r:g} m'] = (to_grid(s, r, 'average' if r < 2 else 'bilinear'),
                                  to_grid(s, r, 'max') if r < 2 else None)

    def q(arr, m):
        v = arr[m]; v = v[np.isfinite(v)]
        return np.percentile(v, [25, 50, 75])

    print(f"P{a.pctile:.0f} potential threshold {thr:.0f} Pa·day; hotspot cells {hot.sum()} "
          f"({hot.sum() * gt[1] ** 2:.0f} m²), other open start-zone cells {other.sum()}\n")
    print(f"{'slope source':18s} | hotspot median (IQR) | other open median (IQR) | "
          f"steepest sub-cell (median) | hotspot share > 50°")
    for k, (arr, mx) in rows.items():
        h25, h50, h75 = q(arr, hot); o25, o50, o75 = q(arr, other)
        mxs = f"{np.nanmedian(mx[hot]):5.1f}" if mx is not None else "    -"
        print(f"{k:18s} | {h50:5.1f} ({h25:4.1f}–{h75:4.1f})   | {o50:5.1f} ({o25:4.1f}–{o75:4.1f})       | "
              f"{mxs}                      | {np.mean(arr[hot] > 50):.0%}")

    m2 = rows['model (3DEP 2 m)'][0]; d1 = rows['drone 1 m'][0]; d05 = rows['drone 0.5 m'][0]
    print("\nHotspot cells per zone, median slope: model 2 m / drone 1 m / drone 0.5 m")
    for i, nm in enumerate(names):
        mk = hot & zones[i]
        if mk.sum():
            print(f"  {nm:11s} n={mk.sum():3d}: {np.median(m2[mk]):5.1f} / {np.nanmedian(d1[mk]):5.1f} / "
                  f"{np.nanmedian(d05[mk]):5.1f}   (drone 1 m − model: {np.nanmedian(d1[mk] - m2[mk]):+.1f}°)")
    for k in ('drone 1 m', 'drone 2 m'):
        dd = rows[k][0] - m2
        print(f"{k} − model 2 m: hotspot median {np.nanmedian(dd[hot]):+.1f}°, "
              f"other open {np.nanmedian(dd[other]):+.1f}°")


if __name__ == '__main__':
    main()
