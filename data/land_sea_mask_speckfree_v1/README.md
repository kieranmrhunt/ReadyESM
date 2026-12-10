# Land-sea mask without isolated land pixels

`land-sea_mask_t63_speckfree.nc` is a copy of the 0.1-degree land-sea mask
asset of SpeedyWeather. Three land pixels are set to sea: two at Easter
Island (27°S, 251°E) and one at Tristan da Cunha (37°S, 348°E).

At T63, these pixels make land columns. The 1-degree ERA5 seasonal albedo
and vegetation files have no land within 12 degrees of them, so the model
stops while it builds the seasonal remap. T31 has no land column at these
places.

`filter_land_specks.py` made the file on 11 November 2026. It sets to sea
each land pixel whose nearest land in either seasonal source is more than
10.5 degrees away. It uses the same distance as the remap. It removed 3 of
2,124,933 land pixels. Each remaining land pixel is within 7.96 degrees of
source land.

The T63 configurations name this file and its SHA-256 in
`atmosphere_land_sea_mask_path` and `atmosphere_land_sea_mask_sha256`.
`SHA256SUMS` lists both files.
