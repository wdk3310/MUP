import sys
from pathlib import Path

import numpy as np
import rasterio
from scipy import ndimage

DX = 50.0
LON_MIN, LON_MAX = 22.400, 22.490
LAT_MIN, LAT_MAX = 49.365, 49.435


def main(path):
    with rasterio.open(path) as src:
        r0, c0 = src.index(LON_MIN, LAT_MAX)
        r1, c1 = src.index(LON_MAX, LAT_MIN)
        pad = 5
        win = ((r0 - pad, r1 + pad), (c0 - pad, c1 + pad))
        z = src.read(1, window=win).astype(float)
        t = src.window_transform(win)

    lat_c = 0.5 * (LAT_MIN + LAT_MAX)
    m_per_deg_lat = 111_320.0
    m_per_deg_lon = 111_320.0 * np.cos(np.deg2rad(lat_c))
    px_x = t.a * m_per_deg_lon
    px_y = -t.e * m_per_deg_lat

    z_s = ndimage.uniform_filter(z, size=(max(1, round(DX / px_y)), max(1, round(DX / px_x))))
    nx = int((LON_MAX - LON_MIN) * m_per_deg_lon // DX)
    ny = int((LAT_MAX - LAT_MIN) * m_per_deg_lat // DX)
    x = (np.arange(nx) + 0.5) * DX
    y = (np.arange(ny) + 0.5) * DX
    lon = LON_MIN + x / m_per_deg_lon
    lat = LAT_MIN + y / m_per_deg_lat
    LON, LAT = np.meshgrid(lon, lat, indexing="ij")
    cols = (LON - t.c) / t.a - 0.5
    rows = (LAT - t.f) / t.e - 0.5
    zz = ndimage.map_coordinates(z_s, [rows, cols], order=1)

    out = Path(__file__).resolve().parents[1] / "data" / "solina_terrain.npz"
    out.parent.mkdir(exist_ok=True)
    np.savez_compressed(out, z=zz.astype(np.float32), dx=DX, lat0=LAT_MIN, lon0=LON_MIN)
    print(f"zapisano {out}: siatka {zz.shape}, z = {zz.min():.0f}..{zz.max():.0f} m")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "Copernicus_DSM_COG_10_N49_00_E022_00_DEM.tif")
