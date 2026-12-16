"""Split the MWRE polygon into 6-km DGOs (Section 3.2).

Steps:
1. Project the MWRE polygon and its centreline to UTM zone 44N (EPSG:32644).
2. Every 6 km along the centreline, draw a line perpendicular to the local
   centreline direction, long enough to cross the full width of the MWRE.
3. Split the polygon with all cut lines together.
4. Number the DGOs from upstream (0) to downstream, by the 6-km stretch of
   centreline that runs through each piece.
5. Save the DGOs in EPSG:32644 and in WGS 84 (EPSG:4326) for upload to GEE.

Input: outputs of 01_mwre_centreline.py.
"""

import argparse

import geopandas as gpd
import numpy as np
from shapely.geometry import LineString, MultiLineString, Point, Polygon
from shapely.ops import linemerge, nearest_points, split, substring, unary_union
from shapely.validation import make_valid

from common import OUT

UTM = "EPSG:32644"
SEGMENT_M = 6000        # DGO length along the centreline
TANGENT_WINDOW_M = 300  # stretch of centreline used for the local direction
UPSTREAM = (80.31, 26.53)  # Kanpur (lon, lat), start of the study reach

parser = argparse.ArgumentParser()
parser.add_argument("--mwre", default=OUT / "mwre_polygon.gpkg")
parser.add_argument("--centreline", default=OUT / "mwre_centreline.gpkg")
parser.add_argument("--simplify", type=float, default=0,
                    help="optional: simplify the MWRE outline by this many metres (default off)")
args = parser.parse_args()


def load_polygon(path):
    gdf = gpd.read_file(path).to_crs(UTM)
    poly = make_valid(unary_union(gdf.geometry))
    # keep only the polygon parts (make_valid can return lines or points too)
    if poly.geom_type == "GeometryCollection":
        poly = unary_union([g for g in poly.geoms if g.area > 0])
    return poly


def load_centreline(path):
    gdf = gpd.read_file(path).to_crs(UTM)
    line = unary_union(gdf.geometry)
    if line.geom_type == "MultiLineString":
        line = linemerge(line)
    if line.geom_type == "MultiLineString":
        parts = sorted(line.geoms, key=lambda g: g.length, reverse=True)
        print(f"Centreline has {len(parts)} parts; using the longest "
              f"({parts[0].length / 1000:.1f} of {line.length / 1000:.1f} km).")
        line = parts[0]
    # make sure the line runs from upstream to downstream
    start = gpd.GeoSeries([Point(UPSTREAM)], crs="EPSG:4326").to_crs(UTM).iloc[0]
    first, last = Point(line.coords[0]), Point(line.coords[-1])
    if last.distance(start) < first.distance(start):
        line = LineString(line.coords[::-1])
    return line


def cut_line(centreline, distance, envelope, half_length):
    """Perpendicular line at `distance`, trimmed to the part of the MWRE it crosses there."""
    a = centreline.interpolate(max(0, distance - TANGENT_WINDOW_M / 2))
    b = centreline.interpolate(min(centreline.length, distance + TANGENT_WINDOW_M / 2))
    dx, dy = b.x - a.x, b.y - a.y
    norm = np.hypot(dx, dy)
    if norm == 0:
        return None
    nx, ny = -dy / norm, dx / norm
    p = centreline.interpolate(distance)
    long_line = LineString([(p.x + nx * half_length, p.y + ny * half_length),
                            (p.x - nx * half_length, p.y - ny * half_length)])

    # keep only the piece crossing the envelope at this point, so the line
    # does not also cut a neighbouring meander bend (islands do not break it)
    pieces = long_line.intersection(envelope)
    if pieces.is_empty:
        return None
    parts = getattr(pieces, "geoms", [pieces])
    parts = [g for g in parts if g.geom_type == "LineString"]
    if not parts:
        return None
    piece = min(parts, key=lambda g: g.distance(p))
    # extend slightly beyond the outline so the split is clean
    return extend(piece, 5)


def extend(line, metres):
    (x0, y0), (x1, y1) = line.coords[0], line.coords[-1]
    d = np.hypot(x1 - x0, y1 - y0)
    if d == 0:
        return line
    ux, uy = (x1 - x0) / d, (y1 - y0) / d
    return LineString([(x0 - ux * metres, y0 - uy * metres), (x1 + ux * metres, y1 + uy * metres)])


polygon = load_polygon(args.mwre)
if args.simplify > 0:
    polygon = polygon.simplify(args.simplify, preserve_topology=True)
centreline = load_centreline(args.centreline)
# outline without islands, used only to trim the cut lines
envelope = unary_union([Polygon(p.exterior) for p in getattr(polygon, "geoms", [polygon])])
print(f"MWRE area: {polygon.area / 1e6:.1f} km2, centreline: {centreline.length / 1000:.1f} km")

# a cut line must reach across the widest part of the envelope
minx, miny, maxx, maxy = polygon.bounds
half_length = np.hypot(maxx - minx, maxy - miny)

distances = np.arange(SEGMENT_M, centreline.length, SEGMENT_M)
cuts = [cut_line(centreline, d, envelope, half_length) for d in distances]
missing = [int(d) for d, c in zip(distances, cuts) if c is None]
if missing:
    print(f"Warning: no cut line at {len(missing)} positions (m): {missing}")
cuts = [c for c in cuts if c is not None]

pieces = split(polygon, MultiLineString(cuts)).geoms


def stretch_number(piece):
    """Number of the 6-km stretch of centreline that runs through a piece."""
    inside = centreline.intersection(piece)
    parts = [g for g in getattr(inside, "geoms", [inside]) if g.length > 0]
    if parts:
        mid = max(parts, key=lambda g: g.length).interpolate(0.5, normalized=True)
    else:  # a side piece with no centreline: use the closest centreline point
        mid = nearest_points(piece, centreline)[1]
    return int(centreline.project(mid) // SEGMENT_M)


dgo_ids = [stretch_number(p) for p in pieces]
dgos = (gpd.GeoDataFrame({"DGO": dgo_ids}, geometry=list(pieces), crs=UTM)
        .dissolve(by="DGO").reset_index())

# centreline length inside each DGO, used to turn areas into widths
dgos["length_m"] = [
    substring(centreline, i * SEGMENT_M, min((i + 1) * SEGMENT_M, centreline.length)).length
    for i in dgos["DGO"]
]
dgos["area_km2"] = dgos.area / 1e6

# checks
expected = list(range(dgos["DGO"].max() + 1))
gaps = sorted(set(expected) - set(dgos["DGO"]))
area_diff = abs(dgos.area.sum() - polygon.area) / polygon.area
print(f"DGOs: {len(dgos)} (0 to {dgos['DGO'].max()})")
if gaps:
    print(f"Warning: missing DGO numbers {gaps}")
if area_diff > 1e-6:
    print(f"Warning: DGO area differs from the MWRE area by {100 * area_diff:.4f}%")
multi = dgos[dgos.geom_type == "MultiPolygon"]["DGO"].tolist()
if multi:
    print(f"Note: DGOs made of several parts (islands or bends): {multi}")

dgos.to_file(OUT / "ganga_dgos_utm44n.gpkg", driver="GPKG")
dgos.to_crs("EPSG:4326").to_file(OUT / "ganga_dgos_wgs84.shp")
print("Saved ganga_dgos_utm44n.gpkg and ganga_dgos_wgs84.shp in outputs/")
