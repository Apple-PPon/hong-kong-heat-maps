"""Step 01 helper for checking Landsat grid extents against the Hong Kong boundary."""

import hashlib
import json

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter
from pyproj import CRS, Transformer
from rasterio.transform import array_bounds
from shapely import union_all
from shapely.geometry import Polygon, box, mapping, shape
from shapely.ops import transform
from shapely.plotting import plot_polygon


def project(geometry, source, target):
    transformer = Transformer.from_crs(source, target, always_xy=True)
    return transform(transformer.transform, geometry)


def read_boundary(reference):
    source = json.loads((reference / "DCCA2019.source.json").read_bytes())
    raw = (reference / source["file"]).read_bytes()
    if hashlib.sha256(raw).hexdigest() != source["sha256"]:
        raise ValueError("Administrative boundary checksum differs from the source record")
    features = json.loads(raw)
    if len(features) != source["constituencies"] or len({f["CACODE"] for f in features}) != len(features):
        raise ValueError("Constituency count or identifiers inconsistent")
    crs_definitions = {f["json_ogc_wkt_crs"] for f in features}
    if len(crs_definitions) != 1:
        raise ValueError("Inconsistent constituency coordinate systems")
    crs_id = CRS.from_wkt(crs_definitions.pop()).to_json_dict().get("id", {})
    if f"{crs_id.get('authority')}:{crs_id.get('code')}" != source["crs"]:
        raise ValueError("Boundary coordinate system differs from source record")
    polygons = [shape(f["json_geometry"]) for f in features]
    if any(p.is_empty or not p.is_valid or p.geom_type not in {"Polygon", "MultiPolygon"} for p in polygons):
        raise ValueError("Empty or invalid constituency polygon")
    merged = union_all(polygons, grid_size=0.001)
    if merged.geom_type != "Polygon":
        raise ValueError("Unexpected dissolved geometry for the archived boundary")
    # Adjacent constituencies leave sub-square-metre slivers along shared edges.
    holes = [ring for ring in merged.interiors if Polygon(ring).area >= 1]
    boundary = Polygon(merged.exterior, holes)
    if not boundary.is_valid:
        raise ValueError("Invalid merged administrative extent")
    return boundary, source, len(merged.interiors) - len(holes)


def write_coverage(root, stage, footprints):
    boundary, source, slivers = read_boundary(root / "data/reference")
    if not footprints:
        raise ValueError("No verified export grids available for the overlay")

    figure = Figure(figsize=(9, 7), layout="constrained", facecolor="white")
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    plot_polygon(boundary, ax=ax, add_points=False, facecolor="#dbece7", edgecolor="#245c52",
                 linewidth=1.3, label="Hong Kong administrative extent (includes sea)")
    grids, coverage = [], []
    for index, ((crs, width, height, affine), count) in enumerate(sorted(footprints.items())):
        # Densify each straight source edge before transforming it into the local map CRS.
        extent = box(*array_bounds(height, width, affine)).segmentize(500)
        extent = project(extent, crs, source["crs"])
        grids.append(extent)
        fraction = boundary.intersection(extent).area / boundary.area
        coverage.append(dict(crs=crs, scenes=count, width=width, height=height,
                             administrative_area_fraction=fraction))
        plot_polygon(extent, ax=ax, add_points=False, facecolor="none",
                     edgecolor=("#b75b15", "#294d78")[index % 2],
                     linestyle=("-", "--")[index % 2], linewidth=1.6,
                     label=f"{crs} export grid  ·  {count} scenes")
    fraction = boundary.intersection(union_all(grids)).area / boundary.area
    if not all(grid["administrative_area_fraction"] > 0 for grid in coverage):
        raise ValueError("A verified Landsat export grid misses the administrative extent")
    ax.set_aspect("equal")
    ax.autoscale()
    ax.margins(0.06)
    ax.grid(True, color="#c5ced2", linewidth=0.5, alpha=0.6)
    ax.set_axisbelow(True)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(FuncFormatter(lambda meters, _: f"{meters / 1000:.0f}"))
    ax.set_xlabel("Easting (km)   ·   Hong Kong 1980 Grid")
    ax.set_ylabel("Northing (km)")
    ax.set_title("Hong Kong study extent and Landsat export grids", loc="left", pad=12, weight="bold")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), frameon=False, fontsize=9)
    geographic = project(boundary, source["crs"], "EPSG:4326")
    if not geographic.is_valid:
        raise ValueError("Invalid administrative extent after reprojection to WGS84")
    figure.savefig(stage / "boundary_coverage.png", dpi=160, bbox_inches="tight", pad_inches=0.18)
    feature = {
        "type": "Feature",
        "properties": {"source": source["title"], "publisher": source["publisher"],
                       "catalog_url": source["catalog_url"], "includes_sea": True},
        "geometry": mapping(geographic),
    }
    (stage / "hk_admin_extent.geojson").write_text(json.dumps(feature) + "\n")
    return {
        "status": "pass", "boundary_source": source["catalog_url"],
        "constituencies": source["constituencies"], "area_crs": source["crs"],
        "dissolve_precision_m": 0.001, "internal_slivers_under_1_m2_removed": slivers,
        "administrative_area_km2": boundary.area / 1e6, "grids": coverage,
        "all_grids_administrative_area_fraction": fraction,
        "interpretation": "Geometric overlap of exported rectangles with the administrative extent, "
                          "including sea. Valid land and cloud-free observations require pixel screening.",
    }
