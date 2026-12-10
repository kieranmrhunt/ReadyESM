"""T63 run-local land-sea mask (Claude Code, 11 Nov 2026; Kieran chose "Patch out the specks").

The T63 six-month run 507 stopped in the seasonal albedo remap: the T63 land column at (251.25 E, 27.05 S), Easter
Island, has no source land within the remap's 12-degree search (src/seasonal_vegetation/remap.jl, distance
hypot(|dlon| periodic, |dlat|) in degrees, source lsm > 1e-6). This script copies SpeedyWeather's 0.1-degree
land-sea mask asset and sets lsm = 0 at every land pixel whose nearest source land, in BOTH seasonal sources
(albedo and vegetation cycles), is farther than MARGIN_DEG = 10.5 degrees by that same metric. 10.5 = 12 minus a
T63 cell half-diagonal (about 1.33 degrees in this metric), rounded down, so every T63 cell that keeps land has its
centre within 12 degrees of source land. Nothing else changes.
usage: python3 -I filter_land_specks.py MASK_IN ALBEDO_CYCLE VEGETATION_CYCLE MASK_OUT
"""
import sys, json, shutil
import numpy as np
from netCDF4 import Dataset
from scipy.spatial import cKDTree

MARGIN_DEG = 10.5
mask_in, albedo, vegetation, mask_out = sys.argv[1:5]

def source_tree(path):
    with Dataset(path) as d:
        lsm = np.asarray(d["lsm"][:], dtype=np.float64)          # (month, lat, lon)
        lat = np.asarray(d["latitude"][:], dtype=np.float64)
        lon = np.asarray(d["longitude"][:], dtype=np.float64)
    assert lsm.shape == (12, lat.size, lon.size)
    assert all(np.array_equal(lsm[0], lsm[m]) for m in range(12)), "lsm varies by month"
    jj, ii = np.nonzero(lsm[0] > 1e-6)
    pts = np.column_stack([np.mod(lon[ii], 360.0), lat[jj] + 90.0])   # shift lat to >= 0 for the box
    return cKDTree(pts, boxsize=[360.0, 1.0e6])

trees = [source_tree(albedo), source_tree(vegetation)]
with Dataset(mask_in) as d:
    lsm = np.asarray(d["lsm"][:])
    lat = np.asarray(d["lat"][:], dtype=np.float64)
    lon = np.asarray(d["lon"][:], dtype=np.float64)
    dims = d["lsm"].dimensions
assert dims == ("lat", "lon"), dims
jj, ii = np.nonzero(lsm > 0)
pts = np.column_stack([np.mod(lon[ii], 360.0), lat[jj] + 90.0])
dist = np.maximum(*[t.query(pts, k=1)[0] for t in trees])          # must be near land in both sources
remove = dist > MARGIN_DEG
shutil.copyfile(mask_in, mask_out)
with Dataset(mask_out, "r+") as d:
    v = d["lsm"]
    out = np.asarray(v[:]).copy()
    out[jj[remove], ii[remove]] = 0
    v[:] = out
    d.setncattr("readyesm_t63_note", "isolated land pixels farther than 10.5 deg (hypot of periodic dlon and dlat) "
                "from ERA5 1-degree seasonal source land set to 0 for the T63 run-local mask (Claude Code, 11 Nov 2026)")
# summary: removed pixels grouped by 1-degree box
groups = {}
for j, i in zip(jj[remove], ii[remove]):
    key = (round(float(lat[j])), round(float(np.mod(lon[i], 360.0))))
    groups[key] = groups.get(key, 0) + 1
summary = {"land_pixels": int(jj.size), "removed_pixels": int(remove.sum()),
           "removed_land_area_fraction_of_pixels": float(remove.sum() / jj.size),
           "max_kept_distance_deg": float(dist[~remove].max()),
           "groups_lat_lon_count": sorted([[k[0], k[1], n] for k, n in groups.items()])}
print(json.dumps(summary))
