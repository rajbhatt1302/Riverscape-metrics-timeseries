"""Vectorise the MWRE raster and draw its centreline (Sections 3.1 and 3.2).

Input: the MWRE GeoTIFF exported from gee/01_mwre_jrc.js
       (1 = water in at least one month between 1988 and 2021).
Output: outputs/mwre_polygon.gpkg and outputs/mwre_centreline.gpkg (EPSG:32644).
"""

import argparse

import geopandas as gpd
import networkx as nx
import rasterio
from centerline.geometry import Centerline
from rasterio.features import shapes
from shapely.geometry import LineString, Point, Polygon, shape
from shapely.ops import unary_union

from common import DATA, OUT

UTM = "EPSG:32644"
UPSTREAM = (80.31, 26.53)  # Kanpur (lon, lat)

parser = argparse.ArgumentParser()
parser.add_argument("--raster", default=DATA / "MWRE_1988_2021.tif")
parser.add_argument("--spacing", type=float, default=60,
                    help="outline point spacing for the Voronoi centreline (m)")
args = parser.parse_args()

# 1. raster to polygon
with rasterio.open(args.raster) as src:
    band = src.read(1)
    polys = [shape(geom) for geom, value in
             shapes(band, mask=band == 1, transform=src.transform) if value == 1]
    crs = src.crs

envelope = unary_union(polys)
parts = list(getattr(envelope, "geoms", [envelope]))
mwre = max(parts, key=lambda g: g.area)  # the river corridor; drops isolated ponds
if len(parts) > 1:
    print(f"Kept the largest of {len(parts)} water patches "
          f"({100 * mwre.area / envelope.area:.1f}% of the wetted area).")

mwre = gpd.GeoSeries([mwre], crs=crs).to_crs(UTM).iloc[0]
gpd.GeoDataFrame(geometry=[mwre], crs=UTM).to_file(OUT / "mwre_polygon.gpkg", driver="GPKG")
print(f"MWRE area: {mwre.area / 1e6:.1f} km2")

# 2. Voronoi centreline; islands are filled here only, so the centreline
#    does not split around them (the MWRE polygon itself keeps them)
outline = Polygon(mwre.exterior).simplify(args.spacing / 2)
skeleton = Centerline(outline, interpolation_distance=args.spacing).geometry

# 3. keep the main path through the skeleton, starting at the upstream end
graph = nx.Graph()
for seg in getattr(skeleton, "geoms", [skeleton]):
    coords = list(seg.coords)
    for a, b in zip(coords[:-1], coords[1:]):
        graph.add_edge(a, b, weight=Point(a).distance(Point(b)))

start_pt = gpd.GeoSeries([Point(UPSTREAM)], crs="EPSG:4326").to_crs(UTM).iloc[0]
leaves = [n for n in graph.nodes if graph.degree(n) == 1]
start = min(leaves, key=lambda n: Point(n).distance(start_pt))
dist, paths = nx.single_source_dijkstra(graph, start)
end = max(leaves, key=lambda n: dist.get(n, -1))
centreline = LineString(paths[end])

gpd.GeoDataFrame(geometry=[centreline], crs=UTM).to_file(OUT / "mwre_centreline.gpkg", driver="GPKG")
print(f"Centreline: {centreline.length / 1000:.1f} km, from upstream to downstream")
