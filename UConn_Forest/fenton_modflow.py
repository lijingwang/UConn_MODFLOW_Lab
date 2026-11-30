"""
Helper code for 03_Steady_State_Simple_Layers.ipynb (MODFLOW 6 with FloPy).

You do NOT need to edit this file. The notebook calls the functions below:

    fenton_site() -> run_model() -> plots, compare_wells()      (UConn Fenton Forest)
    load_site()   -> run_model() -> plots                       (any other US watershed: DEM from USGS 3DEP + layered cake; needs py3dep)

Units: metres, seconds. Hydraulic conductivity K is in m/s, recharge is given in mm/year.
The model is a steady-state, unconfined MODFLOW 6 model on a structured grid:
  * the edge of the watershed is a no-flow boundary (groundwater divide),
  * water leaves the model through a drain (DRN) at the land surface (springs, seepage, streams),
  * recharge is applied to the top active cell.
"""
import os
import sys
import shutil
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

IN_COLAB = 'google.colab' in sys.modules
MF6 = '/content/drive/MyDrive/mf6' if IN_COLAB else (shutil.which('mf6') or str(Path.home() / 'bin' / 'mf6'))
SEC_PER_YEAR = 365 * 24 * 3600

# Resolution tiers (m) and the maximum number of grid cells in the bounding box of the site.
TIERS = (1, 10, 30, 100)
MAX_CELLS = 250_000


# =====================================================================================
# 1. Site: shapefile -> DEM on a model grid
# =====================================================================================
class Site:
    """A model domain: DEM on a regular grid + a mask of active cells."""

    def __init__(self, dem, active, res, xmin, ymax, crs, poly=None, name='site'):
        self.dem = dem                  # (nrow, ncol) land-surface elevation (m), NaN outside the site
        self.active = active            # (nrow, ncol) bool
        self.res = float(res)           # cell size dx = dy (m)
        self.xmin = float(xmin)         # left edge of the grid (m)
        self.ymax = float(ymax)         # top edge of the grid (m)
        self.crs = crs
        self.poly = poly                # watershed polygon (same crs), or None
        self.name = name
        self.nrow, self.ncol = dem.shape

    @property
    def transform(self):
        from rasterio.transform import from_origin
        return from_origin(self.xmin, self.ymax, self.res, self.res)

    @property
    def extent(self):
        return [self.xmin, self.xmin + self.ncol * self.res, self.ymax - self.nrow * self.res, self.ymax]

    def summary(self):
        a = self.active
        print(f'Site "{self.name}"')
        print(f'  CRS               : {self.crs}')
        print(f'  Cell size         : {self.res:g} m')
        print(f'  Grid              : {self.nrow} rows x {self.ncol} cols = {self.nrow * self.ncol:,} cells')
        print(f'  Active cells      : {int(a.sum()):,}  ({a.sum() * self.res ** 2 / 1e6:.2f} km2)')
        print(f'  Land surface      : {np.nanmin(self.dem):.1f} to {np.nanmax(self.dem):.1f} m  '
              f'(relief {np.nanmax(self.dem) - np.nanmin(self.dem):.1f} m)')


def choose_resolution(bbox_area_m2, max_cells=MAX_CELLS):
    """Finest cell size (1, 10, 30 or 100 m) that keeps the bounding box under `max_cells` cells."""
    for r in TIERS:
        if bbox_area_m2 / r ** 2 <= max_cells:
            return r
    raise ValueError(
        f'Your site bounding box is {bbox_area_m2 / 1e6:,.0f} km2, which is too large even for {TIERS[-1]} m cells '
        f'(limit is about {max_cells * TIERS[-1] ** 2 / 1e6:,.0f} km2). Please use a smaller (sub-)watershed.')


def _grid(poly, res):
    """Grid aligned to multiples of `res` that covers the polygon."""
    minx, miny, maxx, maxy = poly.bounds
    x0 = np.floor(minx / res) * res
    y1 = np.ceil(maxy / res) * res
    ncol = int(np.ceil((maxx - x0) / res))
    nrow = int(np.ceil((y1 - miny) / res))
    return x0, y1, nrow, ncol


def _fetch_dem(poly, utm, res, x0, y1, nrow, ncol):
    """Download the USGS 3DEP DEM and resample it onto the model grid."""
    import geopandas as gpd
    import py3dep
    import rioxarray  # noqa: F401  (adds the .rio accessor)
    warnings.simplefilter('ignore')
    from rasterio.enums import Resampling
    from rasterio.transform import from_origin
    from shapely.geometry import box

    native = {1: 1, 10: 10, 30: 30, 100: 30}[res]       # 3DEP offers 1, 10, 30 m; 100 m is made from 30 m
    pad = 5 * native
    bb = box(*poly.buffer(pad).bounds)
    bb_ll = gpd.GeoSeries([bb], crs=utm).to_crs(4326).iloc[0]
    dem = py3dep.get_dem(bb_ll, resolution=native, crs=4326)
    method = Resampling.average if res > native else Resampling.bilinear
    out = dem.rio.reproject(utm, shape=(nrow, ncol), transform=from_origin(x0, y1, res, res),
                            resampling=method, nodata=np.nan)
    arr = np.array(out.squeeze(), dtype=float)
    arr[(arr < -100) | (arr > 9000)] = np.nan
    return arr


def load_site(shapefile, resolution=None, max_cells=MAX_CELLS, smooth_cells=None, name=None):
    """
    Read a watershed polygon (shapefile, zipped shapefile or GeoJSON) and build the model grid and DEM.

    The cell size is chosen automatically from the size of the site (bounding box):
        1 m (very small sites) -> 10 m -> 30 m -> 100 m (large sites)
    so that the grid has at most `max_cells` cells. Set `resolution` (1, 10, 30 or 100) to override.
    The DEM is downloaded from the USGS 3D Elevation Program (3DEP).
    """
    import geopandas as gpd
    import shapely
    from rasterio.features import rasterize
    from scipy import ndimage

    g = gpd.read_file(shapefile)
    g = g[g.geometry.notna() & ~g.geometry.is_empty]
    if len(g) == 0:
        raise ValueError(f'No polygons found in {shapefile}.')
    if g.crs is None:
        raise ValueError('The shapefile has no coordinate system (the .prj file is missing). '
                         'Upload all files of the shapefile (.shp .shx .dbf .prj) or a zipped shapefile.')
    if not all(t in ('Polygon', 'MultiPolygon') for t in g.geom_type):
        raise ValueError('The shapefile must contain polygon(s) (the watershed boundary), not lines or points.')

    utm = g.estimate_utm_crs()
    gu = g.to_crs(utm)
    geom = shapely.make_valid(gu.geometry.union_all() if hasattr(gu.geometry, 'union_all')
                              else gu.geometry.unary_union)
    minx, miny, maxx, maxy = geom.bounds
    bbox_area = (maxx - minx) * (maxy - miny)

    auto = resolution is None
    res = choose_resolution(bbox_area, max_cells) if auto else int(resolution)
    print(f'Site area {geom.area / 1e6:.3f} km2, bounding box {bbox_area / 1e6:.3f} km2 '
          f'-> {"automatic" if auto else "requested"} cell size = {res} m')

    candidates = [res] + ([10] if res == 1 else [])      # the 1 m DEM does not exist everywhere
    dem = None
    for r in candidates:
        x0, y1, nrow, ncol = _grid(geom, r)
        if nrow * ncol > 1.2 * max_cells and not auto:
            print(f'  WARNING: {nrow * ncol:,} cells is large; the model may be slow or run out of memory.')
        mask = rasterize([(geom, 1)], out_shape=(nrow, ncol), transform=_transform(x0, y1, r),
                         fill=0, dtype='uint8').astype(bool)
        if mask.sum() < 10:
            mask = rasterize([(geom, 1)], out_shape=(nrow, ncol), transform=_transform(x0, y1, r),
                             fill=0, dtype='uint8', all_touched=True).astype(bool)
        if mask.sum() < 10:
            raise ValueError(f'The site is too small for {r} m cells ({int(mask.sum())} cells). '
                             f'Check that the shapefile is the watershed polygon.')
        try:
            print(f'  Downloading {r} m DEM from USGS 3DEP ...')
            arr = _fetch_dem(geom, utm, r, x0, y1, nrow, ncol)
        except Exception as e:                                           # noqa: BLE001
            print(f'  {r} m DEM not available ({type(e).__name__}).')
            continue
        bad = np.isnan(arr[mask]).mean()
        if bad > 0.2:
            print(f'  {r} m DEM covers only {100 * (1 - bad):.0f}% of the site.')
            continue
        dem, res = arr, r
        break
    if dem is None:
        raise RuntimeError('Could not get a DEM for this site from USGS 3DEP. Is it inside the United States?')
    if res != candidates[0]:
        print(f'  -> Using {res} m cells instead.')

    # fill gaps by nearest valid cell, optionally smooth (lidar noise at 1 m), then clip to the site
    idx = ndimage.distance_transform_edt(np.isnan(dem), return_distances=False, return_indices=True)
    dem = dem[tuple(idx)]
    n = (5 if res == 1 else 0) if smooth_cells is None else int(smooth_cells)
    if n > 1:
        dem = ndimage.uniform_filter(dem, size=n, mode='nearest')
    dem = np.where(mask, dem, np.nan)

    site = Site(dem, mask, res, x0, y1, utm, geom, name or Path(str(shapefile)).stem)
    site.summary()
    return site


def _transform(x0, y1, res):
    from rasterio.transform import from_origin
    return from_origin(x0, y1, res, res)


# =====================================================================================
# 2. Part A site: the Fenton River watershed (UConn Forest), DEM only
# =====================================================================================
def fenton_site(dem_tif='model_inputs/dem_10m.tif', outline='UConn_Forest_boundary.shp'):
    """
    The Fenton River watershed in the UConn Forest: a 10 m USGS DEM, no other dataset.
    The subsurface is a layered cake that you define (thickness and K of each layer).
    """
    import rasterio
    warnings.simplefilter('ignore')
    with rasterio.open(dem_tif) as src:
        dem = src.read(1).astype(float)
        crs, bounds, res = src.crs, src.bounds, src.res[0]
    dem[dem < 0] = np.nan
    poly = None
    if outline and Path(outline).exists():
        import geopandas as gpd
        g = gpd.read_file(outline).to_crs(crs)
        poly = g.geometry.union_all() if hasattr(g.geometry, 'union_all') else g.geometry.unary_union
    site = Site(dem, np.isfinite(dem), res, bounds.left, bounds.top, crs, poly, 'Fenton Forest')
    site.summary()
    return site


def shapefile_mask(site, shapefile):
    """Cells of the model touched by the lines or polygons of a shapefile (for example streams)."""
    import geopandas as gpd
    from rasterio.features import rasterize
    g = gpd.read_file(shapefile)
    if g.crs is None:
        raise ValueError('The shapefile has no coordinate system (.prj file missing).')
    g = g.to_crs(site.crs)
    m = rasterize([(geom, 1) for geom in g.geometry if geom is not None and not geom.is_empty],
                  out_shape=(site.nrow, site.ncol), transform=site.transform, fill=0, dtype='uint8',
                  all_touched=True).astype(bool)
    m &= site.active
    if m.sum() == 0:
        raise ValueError('The shapefile does not overlap the active model domain.')
    return m


# =====================================================================================
# 3. The MODFLOW 6 model
# =====================================================================================
class Result:
    """Everything needed for plotting and answering the questions."""
    pass


def run_model(site, thickness, K, recharge_mm_yr, name='fenton', ws=None, vk_ratio=1.0, chd=None,
              stream_mask=None, stream_depth=0.0, verbose=True):
    """
    Build and run a steady-state MODFLOW 6 model.

    site           : Site from fenton_site() or load_site()
    thickness      : list with the thickness (m) of each layer, top to bottom. A number or a (nrow, ncol) array.
    K              : list with the horizontal hydraulic conductivity (m/s) of each layer (number or array)
    recharge_mm_yr : recharge rate (mm/year)
    vk_ratio       : vertical K / horizontal K (1 = isotropic)
    chd            : optional fixed head boundary, dict(mask=(nrow, ncol) bool array, head=elevation in m)
    stream_mask    : optional (nrow, ncol) bool array of stream cells (see fixed_head_mask). In these cells the
                     drain is lowered below the land surface by  (m), as in an incised channel
    stream_depth   : depth (m) of the stream channel below the land surface (0 = no incision)
    """
    import flopy

    if len(thickness) != len(K):
        raise ValueError('thickness and K must have the same number of layers.')
    nlay, nrow, ncol, dx = len(K), site.nrow, site.ncol, site.res
    active = site.active
    dem = site.dem

    top = np.where(active, dem, np.nanmean(dem))
    botm = np.zeros((nlay, nrow, ncol))
    thick = np.zeros((nlay, nrow, ncol))
    K3 = np.zeros((nlay, nrow, ncol))
    prev = top
    for k in range(nlay):
        t = np.maximum(np.broadcast_to(np.asarray(thickness[k], dtype=float), (nrow, ncol)), 0.1)
        thick[k] = t
        botm[k] = prev - t
        prev = botm[k]
        K3[k] = np.broadcast_to(np.asarray(K[k], dtype=float), (nrow, ncol))
        K3[k, ~active] = 1e-6
    if np.any(K3[:, active] <= 0):
        raise ValueError('Hydraulic conductivity must be positive.')
    idomain = np.repeat(active[None].astype(int), nlay, axis=0)

    ws = Path(ws) if ws else (Path('/content/fenton_ws') if IN_COLAB else Path('fenton_ws')) / name
    if ws.exists():
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=MF6, version='mf6', sim_ws=str(ws))
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, print_option='summary', complexity='complex', outer_dvclose=1e-2,
                         inner_dvclose=5e-3, outer_maximum=1000, inner_maximum=300,
                         linear_acceleration='bicgstab')
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, newtonoptions='NEWTON', save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=top, botm=botm,
                            idomain=idomain, xorigin=site.xmin, yorigin=site.ymax - nrow * dx)
    strt = np.stack([np.maximum(dem - 0.5, botm[0] + 0.1)] * nlay)
    strt = np.where(idomain == 1, strt, 100.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1] * nlay, k=K3, k33=K3 * vk_ratio, save_specific_discharge=True)

    # drain at the land surface: water leaves the model where the water table reaches the ground
    rr, cc = np.where(active)
    cond = K3[0, rr, cc] * dx * dx / (thick[0, rr, cc] / 2.0)
    elev = top[rr, cc].copy()
    if stream_mask is not None and stream_depth > 0:
        is_stream = np.asarray(stream_mask, dtype=bool)[rr, cc]
        elev[is_stream] = np.maximum(elev[is_stream] - stream_depth, botm[0, rr, cc][is_stream] + 0.05)
    drn = [[0, int(r), int(c), float(e), float(cv)] for r, c, e, cv in zip(rr, cc, elev, cond)]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data={0: drn}, pname='DRN', save_flows=True)

    # optional fixed-head boundary
    if chd is not None:
        m = np.asarray(chd['mask'], dtype=bool) & active
        cr, cc2 = np.where(m)
        spd = [[(k, int(r), int(c)), float(chd['head'])] for k in range(nlay) for r, c in zip(cr, cc2)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: spd}, pname='CHD')

    flopy.mf6.ModflowGwfrcha(gwf, recharge=recharge_mm_yr / 1000.0 / SEC_PER_YEAR, pname='RCHA')
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f'{name}.hds', budget_filerecord=f'{name}.cbc',
                           saverecord=[('HEAD', 'ALL'), ('BUDGET', 'ALL')])

    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        lst = ws / f'{name}.lst'
        if lst.exists():
            print(''.join(lst.read_text().splitlines(True)[-40:]))
        raise RuntimeError('MODFLOW did not converge. Check the listing above; try less extreme K or '
                           'recharge values, or thicker layers.')

    hraw = gwf.output.head().get_data()
    hds = np.where((np.abs(hraw) > 1e20) | ~active[None], np.nan, hraw)
    # water table = head in the top-most layer that is not dry (head above the layer bottom)
    wt = np.full((nrow, ncol), np.nan)
    for k in range(nlay - 1, -1, -1):
        ok_k = np.isfinite(hds[k]) & (hds[k] > botm[k] + 1e-6)
        wt = np.where(ok_k, hds[k], wt)
    wt = np.where(active, wt, np.nan)

    r = Result()
    r.site, r.name, r.ws = site, name, ws
    r.nlay, r.top, r.botm, r.thick, r.K = nlay, top, botm, thick, K3
    r.hds, r.wt = hds, wt
    r.depth_to_wt = np.clip(np.where(active, top - wt, np.nan), 0, None)
    r.recharge_mm_yr = recharge_mm_yr
    r.budget = _budget(ws / f'{name}.lst', active.sum() * dx * dx)
    if verbose:
        print(f'MODFLOW finished: {nlay} layers x {nrow} x {ncol} cells ({int(active.sum()):,} active per layer)')
        print(f'  Recharge {recharge_mm_yr:g} mm/yr = {recharge_mm_yr / 1000 / SEC_PER_YEAR:.2e} m/s')
        print(f'  Water table depth: mean {np.nanmean(r.depth_to_wt):.2f} m, '
              f'median {np.nanmedian(r.depth_to_wt):.2f} m, max {np.nanmax(r.depth_to_wt):.2f} m')
        if r.budget is not None and len(r.budget):
            q_in = r.budget.loc[r.budget.direction == 'IN', 'm3_per_s'].sum()
            q_out = r.budget.loc[r.budget.direction == 'OUT', 'm3_per_s'].sum()
            err = 100 * (q_out - q_in) / max(q_in, 1e-30)
            print(f'  Water budget: in = {q_in:.3e}, out = {q_out:.3e} m3/s (difference {err:+.1f}%)')
            if abs(err) > 2:
                print('  WARNING: inflow and outflow differ by more than 2%, the solution is not fully converged. '
                      'Treat the results with care (a coarser grid or less extreme K values usually helps).')
    return r


def _budget(lst_path, area_m2):
    """Water budget of the steady-state run as a table (inflows and outflows)."""
    import flopy
    try:
        inc, _ = flopy.utils.Mf6ListBudget(str(lst_path)).get_budget()
    except Exception:                                                   # noqa: BLE001
        return None
    rows = []
    for n in inc.dtype.names:
        if n.endswith('_IN') or n.endswith('_OUT'):
            if n.startswith('TOTAL'):
                continue
            q = float(inc[n][-1])
            rows.append((n.rsplit('_', 1)[0], n.rsplit('_', 1)[1], q))
    df = pd.DataFrame(rows, columns=['package', 'direction', 'm3_per_s'])
    df['mm_per_yr'] = df['m3_per_s'] / area_m2 * 1000 * SEC_PER_YEAR
    return df.loc[df['m3_per_s'] != 0].reset_index(drop=True)


def budget_table(r):
    """Water budget: how much water enters and leaves the model, in m3/s and mm/year over the site."""
    if r.budget is None:
        print('Water budget not available.')
        return None
    return r.budget.round({'m3_per_s': 6, 'mm_per_yr': 1})


def fixed_head_mask(site, shapefile):
    """
    Cells touched by a line or polygon shapefile (for example a lake shore, a river or the coast).
    Use with run_model(..., chd=dict(mask=fixed_head_mask(site, 'lake.shp'), head=<elevation in m>)).
    """
    m = shapefile_mask(site, shapefile)
    print(f'Fixed-head boundary: {int(m.sum())} cells')
    return m


# =====================================================================================
# 4. Plots
# =====================================================================================
def _outline(ax, site):
    if site.poly is None:
        return
    polys = getattr(site.poly, 'geoms', [site.poly])
    for p in polys:
        ax.plot(*p.exterior.xy, 'k-', lw=1)


def plot_site(site, title=None):
    """Plan view of the DEM and the grid resolution."""
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 6))
    im = ax.imshow(site.dem, cmap='terrain', extent=site.extent)
    _outline(ax, site)
    plt.colorbar(im, ax=ax, shrink=0.75, label='Land surface elevation (m)')
    ax.set_xlabel('Easting (m)')
    ax.set_ylabel('Northing (m)')
    ax.set_title(title or f'{site.name}: DEM, {site.nrow} rows x {site.ncol} cols, cell size {site.res:g} m')
    plt.tight_layout()
    plt.show()


def plot_inputs(r, title=None):
    """Plan view of the hydraulic conductivity K and the thickness of every layer."""
    import matplotlib.pyplot as plt
    s = r.site
    fig, axes = plt.subplots(2, r.nlay, figsize=(5.2 * r.nlay, 9), squeeze=False)
    for k in range(r.nlay):
        lk = np.log10(np.where(s.active, r.K[k], np.nan))
        a = axes[0, k]
        im = a.imshow(lk, cmap='YlOrBr_r', extent=s.extent)
        plt.colorbar(im, ax=a, shrink=0.7, label='log10 K (m/s)')
        a.set_title(f'Layer {k + 1}: K = {10 ** np.nanmin(lk):.1e} to {10 ** np.nanmax(lk):.1e} m/s', fontsize=10)
        b = axes[1, k]
        th = np.where(s.active, r.thick[k], np.nan)
        im = b.imshow(th, cmap='viridis', extent=s.extent)
        plt.colorbar(im, ax=b, shrink=0.7, label='Thickness (m)')
        b.set_title(f'Layer {k + 1}: thickness {np.nanmin(th):.1f} to {np.nanmax(th):.1f} m', fontsize=10)
        for ax in (a, b):
            _outline(ax, s)
            ax.set_xlabel('Easting (m)')
    axes[0, 0].set_ylabel('Northing (m)')
    axes[1, 0].set_ylabel('Northing (m)')
    if title:
        fig.suptitle(title)
    plt.tight_layout()
    plt.show()


def default_row(site):
    """Row of the grid with the most active cells (the longest cross-section)."""
    return int(np.argmax(site.active.sum(axis=1)))


def plot_section(r, row=None, value='K', title=None):
    """
    West-east cross-section along one grid row.
    value = 'K'    : colour = horizontal hydraulic conductivity of each layer
    value = 'head' : colour = hydraulic head in each layer
    The blue line is the water table. `row` = grid row number (default: the longest row).
    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    s = r.site
    row = default_row(s) if row is None else int(row)
    cols = np.where(s.active[row])[0]
    if len(cols) == 0:
        raise ValueError(f'Row {row} has no active cells. Choose a row between 0 and {s.nrow - 1}.')
    x = s.xmin + (np.arange(s.ncol) + 0.5) * s.res
    verts, vals = [], []
    for k in range(r.nlay):
        upper = r.top[row] if k == 0 else r.botm[k - 1, row]
        lower = r.botm[k, row]
        v = np.log10(r.K[k, row]) if value == 'K' else r.hds[k, row]
        for c in cols:
            x0, x1 = x[c] - s.res / 2, x[c] + s.res / 2
            verts.append([(x0, lower[c]), (x1, lower[c]), (x1, upper[c]), (x0, upper[c])])
            vals.append(v[c])
    fig, ax = plt.subplots(figsize=(14, 5))
    cmap, label = ('viridis', 'log10 horizontal K (m/s)') if value == 'K' else ('RdYlBu', 'Hydraulic head (m)')
    vals = np.array(vals)
    pc = PolyCollection(verts, array=vals, cmap=cmap, edgecolors='face', linewidths=0.3)
    lo_v, hi_v = np.nanmin(vals), np.nanmax(vals)
    pc.set_clim(lo_v, hi_v if hi_v > lo_v else lo_v + 1)
    ax.add_collection(pc)
    plt.colorbar(pc, ax=ax, shrink=0.8, pad=0.01, label=label)
    for k in range(r.nlay):                                  # layer boundaries
        ax.plot(x[cols], r.botm[k, row, cols], color='0.25', lw=0.8, ls='--' if k < r.nlay - 1 else '-',
                label='Layer boundaries' if k == 0 else None)
    ax.plot(x[cols], r.top[row, cols], 'k-', lw=1.5, label='Land surface')
    ax.plot(x[cols], r.wt[row, cols], color='C0', lw=2, label='Water table')
    ax.set_xlim(x[cols[0]], x[cols[-1]])
    lo = r.botm[-1, row, cols].min()
    hi = r.top[row, cols].max()
    ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.1 * (hi - lo))
    ax.set_xlabel('Easting (m)')
    ax.set_ylabel('Elevation (m)')
    ax.set_title(title or f'West-east cross-section (grid row {row}), colour = '
                          f'{"hydraulic conductivity" if value == "K" else "hydraulic head"}')
    ax.legend(loc='upper right')
    plt.tight_layout()
    plt.show()


def plot_watertable(r, title=None):
    """Plan view of the water table elevation and of the depth to the water table."""
    import matplotlib.pyplot as plt
    s = r.site
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    im0 = axes[0].imshow(r.wt, cmap='Blues_r', extent=s.extent)
    plt.colorbar(im0, ax=axes[0], shrink=0.8, label='Water table elevation (m)')
    vmax = max(1.0, float(np.nanpercentile(r.depth_to_wt, 98)))
    im1 = axes[1].imshow(r.depth_to_wt, cmap='YlOrBr', vmin=0, vmax=vmax, extent=s.extent)
    plt.colorbar(im1, ax=axes[1], shrink=0.8, label='Depth to water table (m)')
    xc = s.xmin + (np.arange(s.ncol) + 0.5) * s.res
    yc = s.ymax - (np.arange(s.nrow) + 0.5) * s.res
    axes[0].contour(xc, yc, np.ma.masked_invalid(r.wt), levels=10, colors='k', linewidths=0.5)
    axes[0].set_title('Water table elevation')
    axes[1].set_title('Depth to water table')
    for ax in axes:
        _outline(ax, s)
        ax.set_xlabel('Easting (m)')
    axes[0].set_ylabel('Northing (m)')
    if title:
        fig.suptitle(title)
    plt.tight_layout()
    plt.show()


def compare(r_a, r_b, label_a='Run A', label_b='Run B'):
    """Plan view of the water table difference (B minus A) and a table of summary numbers."""
    import matplotlib.pyplot as plt
    s = r_a.site
    d = r_b.wt - r_a.wt
    lim = max(0.1, float(np.nanpercentile(np.abs(d), 98)))
    fig, ax = plt.subplots(figsize=(7.5, 6))
    im = ax.imshow(d, cmap='RdBu', vmin=-lim, vmax=lim, extent=s.extent)
    plt.colorbar(im, ax=ax, shrink=0.8, label=f'Water table change: {label_b} minus {label_a} (m)')
    _outline(ax, s)
    ax.set_xlabel('Easting (m)')
    ax.set_ylabel('Northing (m)')
    plt.tight_layout()
    plt.show()
    return pd.DataFrame({
        label_a: [np.nanmean(r_a.wt), np.nanmean(r_a.depth_to_wt), np.nanmax(r_a.wt)],
        label_b: [np.nanmean(r_b.wt), np.nanmean(r_b.depth_to_wt), np.nanmax(r_b.wt)],
    }, index=['mean water table elevation (m)', 'mean depth to water table (m)', 'highest water table (m)']).round(2)


# =====================================================================================
# 5. Calibration: compare the model with observed wells
# =====================================================================================
def load_observations(csv, site):
    """
    Read the observation wells (csv with columns well, latitude, longitude, ground_elev_m, mean_head_m,
    mean_depth_to_water_m) and find the model cell of every well.
    """
    import geopandas as gpd
    # a file name is read; anything else (a table of wells) is copied
    obs = pd.read_csv(csv) if isinstance(csv, (str, os.PathLike)) else pd.DataFrame(csv).copy()
    pts = gpd.GeoSeries(gpd.points_from_xy(obs.longitude, obs.latitude), crs=4326).to_crs(site.crs)
    obs['col'] = ((pts.x - site.xmin) // site.res).astype(int)
    obs['row'] = ((site.ymax - pts.y) // site.res).astype(int)
    for _, o in obs.iterrows():
        if not (0 <= o.row < site.nrow and 0 <= o.col < site.ncol and site.active[o.row, o.col]):
            raise ValueError(f'Well {o.well} is outside the active model domain.')
    return obs


def compare_wells(r, obs):
    """
    Observed and simulated mean depth to the water table at the observation wells.
    We compare the DEPTH to the water table (below the land surface), not the head elevation, because the
    DEM and the surveyed ground elevation differ by up to about 1 m at the wells.
    Error = simulated minus observed (positive: the model water table is too deep).
    """
    rows = []
    for _, o in obs.iterrows():
        sim = float(r.depth_to_wt[o.row, o.col])
        rows.append(dict(well=o.well, observed_depth_m=o.mean_depth_to_water_m, simulated_depth_m=sim,
                         error_m=sim - o.mean_depth_to_water_m,
                         simulated_head_m=float(r.wt[o.row, o.col]), observed_head_m=o.mean_head_m))
    df = pd.DataFrame(rows)
    df.attrs['rmse'] = float(np.sqrt(np.mean(df.error_m ** 2)))
    return df


def basin_stats(r):
    """Whole-watershed summary of the depth to the water table (m). Two wells in the valley cannot constrain the uplands,
    so check these numbers too, not only the RMSE at the wells."""
    d = r.depth_to_wt[r.site.active]
    return dict(mean_depth_m=float(np.nanmean(d)), median_depth_m=float(np.nanmedian(d)),
                frac_deeper_10m=float(np.nanmean(d > 10.0)))


def plot_wells(r, obs, title=None):
    """Plan view of the wells (left) and observed against simulated depth to the water table (right)."""
    import matplotlib.pyplot as plt
    s = r.site
    cmp_ = compare_wells(r, obs)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    ax = axes[0]
    im = ax.imshow(r.depth_to_wt, cmap='YlOrBr', vmin=0, vmax=max(1.0, float(np.nanpercentile(r.depth_to_wt, 98))),
                   extent=s.extent)
    plt.colorbar(im, ax=ax, shrink=0.8, label='Simulated depth to water table (m)')
    xs = s.xmin + (obs.col.values + 0.5) * s.res
    ys = s.ymax - (obs.row.values + 0.5) * s.res
    ax.scatter(xs, ys, c='C0', edgecolor='k', s=60, zorder=5)
    for x, y, n in zip(xs, ys, obs.well):
        ax.annotate(n, (x, y), textcoords='offset points', xytext=(6, 6), fontsize=10)
    _outline(ax, s)
    ax.set_xlabel('Easting (m)')
    ax.set_ylabel('Northing (m)')
    ax.set_title('Observation wells')
    ax = axes[1]
    lim = max(3.0, float(np.nanmax(cmp_[['observed_depth_m', 'simulated_depth_m']].values)) * 1.15)
    ax.plot([0, lim], [0, lim], 'k--', lw=1, label='perfect match')
    for _, c in cmp_.iterrows():
        ax.scatter(c.observed_depth_m, c.simulated_depth_m, s=80, zorder=5, label=c.well)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel('Observed mean depth to water (m)')
    ax.set_ylabel('Simulated depth to water (m)')
    ax.set_title(f'RMSE = {cmp_.attrs["rmse"]:.2f} m')
    ax.legend()
    if title:
        fig.suptitle(title)
    plt.tight_layout()
    plt.show()
    return cmp_
