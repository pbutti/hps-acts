#!/usr/bin/env python3
"""Figures of the hps-acts Gen3 tracking geometry: volumes, portals ("boundaries") and sensitive surfaces.

Gen3/cuboid counterpart of ACTS Examples/Scripts/MaterialMapping/GeometryVisualisationAndMaterialHandling.py (the
script actso2 runs on its Gen1 geometry-map.json). That script cannot be used as is on hps-acts: the Gen1
MaterialMapJsonConverter only writes the World volume of a Gen3 geometry (no layers, approach or boundary surfaces),
and the script draws only cylinders and discs in R-z. Here the geometry is walked directly with a
TrackingGeometryMutableVisitor (volumes, portals, surfaces) and drawn in the HPS tracking frame
(x = beam = z_det, y = bend plane = x_det, z = vertical = y_det; B along z).

Outputs in --outdir:
  volumes_and_layers.png           all volumes + sensitive surfaces, side view (x-z) and bend view (x-y)
  layers_for_volume_<N>.png        one per volume holding sensors: its sensors (labelled) + its portals
  boundaries.png                   all portal surfaces, coloured by the volume they belong to
  sensitive_surfaces_beamview.png  beam view (y-z) of every module layer: sensor outlines, axial vs stereo
  geometry_3d.png                  3D view: sensors + volume wireframes
  tracking_geometry.obj            ACTS ObjVisualization3D dump (open in any OBJ viewer, e.g. MeshLab, Blender)
  geometry_summary.json            volumes, portals and sensors with their geometry ids and positions

usage: plot_tracking_geometry.py <geometry.json> [--outdir DIR]   (always built in the tracking frame)
Needs `source hps-acts/env.sh` (acts + hpsacts importable). Example:
  python3 tools/plot_tracking_geometry.py data/geometry/HPS_Run2021Pass1_v10-dev_14272_geometry.json --outdir plots
"""
import argparse
import json
import os
from collections import defaultdict

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.transforms  # noqa: E402,F401
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

import acts  # noqa: E402
import hpsacts  # noqa: E402

# categorical slots 1..8 (fixed order); module-layer volume i gets slot i (beam order, adjacent volumes differ)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
NEUTRAL = "#8a8a8a"  # volumes without sensors (World, Upstream)
AXIAL, STEREO = SERIES[0], SERIES[1]
TEXT = "#222222"
GRID = "#e4e4e4"
# Beam: from the target (~origin) at BEAM_ANGLE to z_det in the x_det-z_det plane, i.e. y_trk = tan(a) * x_trk.
# 30.52 mrad = compact constant beam_angle of the 2021 detectors (the SVT is rotated by the same angle).
BEAM_ANGLE = 0.03052

# axis index -> label, tracking frame
AX = {0: "x = beam (z$_{det}$) [mm]", 1: "y = bend (x$_{det}$) [mm]", 2: "z = vertical (y$_{det}$) [mm]"}
VIEWS = [("side view (x-z)", 0, 2), ("bend-plane view (x-y)", 0, 1)]


# ------------------------------------------------------------------------------------------------ geometry walk
class Collector(acts.TrackingGeometryMutableVisitor):
    def __init__(self):
        super().__init__()
        self.volumes, self.portals, self.surfaces = [], [], []

    def visitVolume(self, volume):
        self.volumes.append(volume)

    def visitPortal(self, portal):
        self.portals.append(portal)

    def visitSurface(self, surface):
        self.surfaces.append(surface)


def plane_corners(surface, gctx):
    """Global corners (4x3) of a plane surface with rectangle bounds [minX, minY, maxX, maxY]."""
    x0, y0, x1, y1 = surface.bounds.values()
    d = acts.Vector3(1, 0, 0)
    return np.array([np.asarray(surface.localToGlobal(gctx, acts.Vector2(u, v), d), dtype=float)
                     for u, v in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))])


def collect(geometryJson):
    opts = hpsacts.BuildOptions()  # default: HPS tracking frame (the views below assume beam = x)
    geo = hpsacts.buildTrackingGeometry(geometryJson, opts)
    gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
    col = Collector()
    geo.trackingGeometry.apply(col)

    volumes = {}
    for v in col.volumes:
        b = v.volumeBounds
        if str(b.type()) != "VolumeBoundsType.Cuboid":
            raise RuntimeError(f"volume {v.volumeName}: only cuboid volumes are drawn, got {b.type()}")
        c = np.asarray(v.localToGlobalTransform(gctx).translation, dtype=float)
        h = np.array(b.values()[:3], dtype=float)
        volumes[v.geometryId.volume] = dict(id=v.geometryId.volume, name=v.volumeName, center=c, half=h,
                                            lo=c - h, hi=c + h)

    portals = {}
    for p in col.portals:  # a portal shared by two volumes can be visited twice: keep one per geometry id
        s = p.surface
        gid = s.geometryId
        portals.setdefault(gid.value, dict(volume=gid.volume, boundary=gid.boundary, gid=gid.value,
                                           corners=plane_corners(s, gctx), tags=list(p.tags)))

    info = {(s.geometryId.value if hasattr(s.geometryId, "value") else int(s.geometryId)): s for s in geo.sensors}
    sensors = []
    for s in col.surfaces:
        if not s.isSensitive:
            continue
        gid = s.geometryId
        e = info[gid.value]
        layerTag = f"L{e.moduleLayer}{'t' if e.top else 'b'}"
        side = "" if e.moduleLayer <= 4 else (" hole" if str(e.side) == "ELECTRON" else " slot")
        sensors.append(dict(volume=gid.volume, sensitive=gid.sensitive, gid=gid.value, name=e.name,
                            sensorId=e.sensorId, moduleLayer=e.moduleLayer, top=e.top, axial=e.axial,
                            side=str(e.side), short=f"{layerTag} {'axial' if e.axial else 'stereo'}{side}",
                            thickness=s.thickness, corners=plane_corners(s, gctx),
                            center=np.asarray(s.center(gctx), dtype=float),
                            normal=np.asarray(s.normal(gctx, s.center(gctx), acts.Vector3(1, 0, 0)), dtype=float)))
    return geo, volumes, portals, sensors


# ------------------------------------------------------------------------------------------------------ drawing
def vcolor(vol, volumes_with_sensors):
    ids = sorted(volumes_with_sensors)
    return SERIES[ids.index(vol) % len(SERIES)] if vol in ids else NEUTRAL


def style(ax, i, j, title=None):
    ax.set_xlabel(AX[i], color=TEXT)
    ax.set_ylabel(AX[j], color=TEXT)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if title:
        ax.set_title(title, color=TEXT, loc="left")


def draw_box(ax, v, i, j, color, lw=1.2, ls="-", label=None, fill=False):
    ax.add_patch(Rectangle((v["lo"][i], v["lo"][j]), 2 * v["half"][i], 2 * v["half"][j], fill=fill,
                           facecolor=color, alpha=0.08 if fill else 1, edgecolor=color, lw=lw, ls=ls, label=label))
    if fill:  # opaque outline on top of the translucent fill
        ax.add_patch(Rectangle((v["lo"][i], v["lo"][j]), 2 * v["half"][i], 2 * v["half"][j], fill=False,
                               edgecolor=color, lw=lw, ls=ls))


def draw_quad(ax, corners, i, j, color, lw=2.0, ls="-", label=None, alpha_fill=0.0):
    ax.add_patch(Polygon(corners[:, [i, j]], closed=True, fill=alpha_fill > 0, facecolor=color,
                         alpha=None, edgecolor=color, lw=lw, ls=ls, label=label))


def draw_beam(ax, i, j, x0, x1, label=True):
    """Beam line in a view with the beam axis horizontal (i = 0): y = tan(a) x in x-y, z = 0 in x-z."""
    if i != 0:
        return
    t = np.tan(BEAM_ANGLE) if j == 1 else 0.0
    ax.plot([x0, x1], [t * x0, t * x1], color=TEXT, lw=0.9, ls=(0, (6, 3)), zorder=0.5,
            label=(f"beam ({BEAM_ANGLE * 1e3:.2f} mrad to z$_{{det}}$)" if j == 1 else "beam plane (y$_{det}$ = 0)")
            if label else None)


def fit(ax, lo, hi, i, j, pad=0.04):
    di, dj = hi[i] - lo[i], hi[j] - lo[j]
    ax.set_xlim(lo[i] - pad * di, hi[i] + pad * di)
    ax.set_ylim(lo[j] - pad * dj, hi[j] + pad * dj)


def plot_volumes_and_layers(out, volumes, sensors, vws, title):
    fig, axes = plt.subplots(2, 1, figsize=(20, 12))
    world = max(volumes.values(), key=lambda v: np.prod(v["half"]))
    for ax, (vt, i, j) in zip(axes, VIEWS):
        for vid in sorted(volumes):
            v = volumes[vid]
            c = vcolor(vid, vws)
            lab = f"v: {vid}, {v['name']}" + ("" if vid in vws else " (no sensors)")
            draw_box(ax, v, i, j, c, lw=1.0 if vid in vws else 1.4, ls="-" if vid in vws else ":",
                     label=lab, fill=vid in vws)
        for s in sensors:
            draw_quad(ax, s["corners"], i, j, vcolor(s["volume"], vws), lw=2.0)
        draw_beam(ax, i, j, world["lo"][i], world["hi"][i])
        fit(ax, world["lo"], world["hi"], i, j, pad=0.02)
        style(ax, i, j, f"{title} - volumes and sensitive surfaces, {vt}")
    axes[0].legend(loc="center left", bbox_to_anchor=(1.0, -0.1), frameon=False)
    h = [l for l in axes[1].get_lines() if l.get_label().startswith("beam")]
    axes[1].legend(handles=h, loc="lower right", frameon=True, framealpha=0.9, edgecolor="none")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "volumes_and_layers.png"), dpi=120, bbox_inches="tight")
    plt.close(fig)


def label_sensors(ax, vs, i, j, xspan, yspan, fontsize=9):
    """Number-only labels (sensitive id) beyond the outer edge of the sensors, spread along the axis and joined to
    their sensor by a leader line, so that sensors overlapping in this projection keep readable labels."""
    groups = defaultdict(list)
    for s in vs:
        c = s["corners"]
        k = int(np.argmax(np.abs(c[:, j])))
        groups[1.0 if c[k, j] >= 0 else -1.0].append((c[:, i].mean(), c[k, i], c[k, j], s))
    for sign, items in groups.items():
        items.sort(key=lambda t: t[0])
        edge = max(abs(t[2]) for t in items) * sign + sign * 0.06 * yspan
        xm = np.mean([t[0] for t in items])
        step = 0.05 * xspan
        for n, (xc, xk, yk, s) in enumerate(items):
            ax.annotate(str(s["sensitive"]), xy=(xk, yk), xytext=(xm + (n - (len(items) - 1) / 2) * step, edge),
                        fontsize=fontsize, color=TEXT, ha="center", va="bottom" if sign > 0 else "top",
                        arrowprops=dict(arrowstyle="-", color=NEUTRAL, lw=0.6, shrinkA=1, shrinkB=0))


def sensor_table(vs):
    rows = [f"{'sen':>3}  {'name':<40} {'sensorId':>8}"]
    for s in sorted(vs, key=lambda s: s["sensitive"]):
        rows.append(f"{s['sensitive']:>3}  {s['name']:<40} {s['sensorId']:>8}")
    return "\n".join(rows)


def plot_layers_for_volume(out, v, volumes, sensors, portals, vws, title):
    vs = [s for s in sensors if s["volume"] == v["id"]]
    if not vs:
        return None
    allc = np.concatenate([s["corners"] for s in vs])
    lo, hi = allc.min(axis=0), allc.max(axis=0)
    fig, axes = plt.subplots(1, 3, figsize=(24, 8.5), gridspec_kw=dict(width_ratios=[1, 1, 0.75]))
    for ax, (vt, i, j) in zip(axes[:2], VIEWS):
        drawn = set()
        for s in sorted(vs, key=lambda s: s["sensitive"]):
            key = "axial" if s["axial"] else "stereo"
            draw_quad(ax, s["corners"], i, j, AXIAL if s["axial"] else STEREO, lw=2.0,
                      label=f"{key} sensor" if key not in drawn else None)
            drawn.add(key)
        label_sensors(ax, vs, i, j, (hi[i] - lo[i]) + 24, hi[j] - lo[j])
        draw_beam(ax, i, j, lo[i] - 12, hi[i] + 12)
        # x: sensors +-12 mm (the volume is much longer, its extent is in the title); transverse: sensors + 15 %
        dj = hi[j] - lo[j]
        ax.set_xlim(lo[i] - 12, hi[i] + 12)
        ax.set_ylim(min(lo[j], 0) - 0.18 * dj, max(hi[j], 0) + 0.18 * dj)
        style(ax, i, j, vt)
    axes[0].legend(loc="best", frameon=True, framealpha=0.9, edgecolor="none")
    axes[1].legend(loc="best", frameon=True, framealpha=0.9, edgecolor="none")
    axes[2].axis("off")
    axes[2].text(0.0, 0.98, sensor_table(vs), family="monospace", fontsize=9, va="top", color=TEXT,
                 transform=axes[2].transAxes)
    own = sorted(p["boundary"] for p in portals.values() if p["volume"] == v["id"])
    fig.suptitle(f"{title} - volume {v['id']} ({v['name']}): {len(vs)} sensitive surfaces; volume x = "
                 f"[{v['lo'][0]:.1f}, {v['hi'][0]:.1f}] mm, y = [{v['lo'][1]:.1f}, {v['hi'][1]:.1f}], "
                 f"z = [{v['lo'][2]:.1f}, {v['hi'][2]:.1f}]; portals with vol={v['id']}: b = {own}",
                 color=TEXT, x=0.01, ha="left")
    fig.tight_layout()
    fn = f"layers_for_volume_{v['id']}.png"
    fig.savefig(os.path.join(out, fn), dpi=120)
    plt.close(fig)
    return fn


def plot_boundaries(out, volumes, portals, vws, title):
    fig, axes = plt.subplots(2, 1, figsize=(20, 12))
    world = max(volumes.values(), key=lambda v: np.prod(v["half"]))
    nolayer = [vid for vid in sorted(volumes) if vid not in vws]
    lstyle = {vid: (":" if vid == world["id"] else "-.") for vid in nolayer}
    for ax, (vt, i, j) in zip(axes, VIEWS):
        seen = set()
        for p in sorted(portals.values(), key=lambda p: (p["volume"], p["boundary"])):
            vid = p["volume"]
            c = vcolor(vid, vws)
            lab = f"v: {vid}, {volumes[vid]['name']}" if vid not in seen else None
            seen.add(vid)
            pc = p["corners"]
            ext = pc.max(axis=0) - pc.min(axis=0)
            kw = dict(color=c, lw=1.8 if vid in vws else 1.4, ls=lstyle.get(vid, "--"), label=lab)
            if ext[i] < 1e-3 or ext[j] < 1e-3:  # edge-on in this view: one segment (keeps the dash pattern)
                a, b = pc[np.argmin(pc[:, i] + pc[:, j])], pc[np.argmax(pc[:, i] + pc[:, j])]
                ax.plot([a[i], b[i]], [a[j], b[j]], **kw)
            else:
                draw_quad(ax, pc, i, j, c, lw=kw["lw"], ls=kw["ls"], label=lab)
            if ext[i] < 1e-3:  # plane normal to the beam: label its id at the top
                ax.annotate(f"{vid}|{p['boundary']}", xy=(pc[0, i], pc[:, j].max()), fontsize=8, color=TEXT,
                            ha="center", va="bottom", xytext=(0, 2), textcoords="offset points")
            elif ext[j] < 1e-3:  # plane parallel to the beam, edge-on in this view: label at its left end
                ax.annotate(f"{vid}|{p['boundary']}", xy=(pc[:, i].mean() - 0.15 * ext[i], pc[0, j]), fontsize=8,
                            color=TEXT, ha="center", va="bottom", xytext=(0, 2), textcoords="offset points")
        fit(ax, world["lo"], world["hi"], i, j, pad=0.03)
        style(ax, i, j, f"{title} - portal surfaces (Gen3 boundaries), {vt}; labels = vol|bnd of the portal "
                        "geometry id")
    axes[0].legend(loc="center left", bbox_to_anchor=(1.0, -0.1), frameon=False,
                   title="volume in the portal geometry id")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "boundaries.png"), dpi=120, bbox_inches="tight")
    plt.close(fig)


def plot_beamview(out, volumes, sensors, vws, title):
    ids = sorted(vws)
    n = len(ids)
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(6.5 * ncol, 5.4 * nrow), squeeze=False)
    i, j = 1, 2
    for ax, vid in zip(axes.flat, ids):
        v = volumes[vid]
        vs = [s for s in sensors if s["volume"] == vid]
        allc = np.concatenate([s["corners"] for s in vs])
        lo, hi = allc.min(axis=0), allc.max(axis=0)
        for s in sorted(vs, key=lambda s: s["axial"]):
            col = AXIAL if s["axial"] else STEREO
            draw_quad(ax, s["corners"], i, j, col, lw=1.8)
            cen = s["corners"].mean(axis=0)
            off = (-1 if s["axial"] else 1) * 0.18 * abs(s["corners"][:, j].max() - s["corners"][:, j].min())
            ax.annotate(f"{s['sensitive']}{'a' if s['axial'] else 's'}", xy=(cen[i], cen[j] + np.sign(cen[j]) * off),
                        fontsize=9, color=TEXT, ha="center", va="center")
        xb = np.mean([s["center"][0] for s in vs])  # beam position at the mean x of the layer's sensors
        yb = np.tan(BEAM_ANGLE) * xb
        ax.axhline(0, color=NEUTRAL, lw=0.8, ls=(0, (6, 3)))
        ax.plot([yb], [0], marker="+", ms=12, mew=1.6, color=TEXT)
        m = 0.08 * max(hi[i] - lo[i], hi[j] - lo[j])
        ax.set_xlim(min(lo[i], 0) - m, max(hi[i], 0) + m)
        ax.set_ylim(min(lo[j], 0) - m, max(hi[j], 0) + m)
        ax.set_aspect("equal", adjustable="box")
        style(ax, i, j, f"v: {vid}, {v['name']}")
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    leg = list(axes.flat)[n] if n < nrow * ncol else axes.flat[0]
    leg.plot([], [], color=AXIAL, lw=2, label="axial sensor  (label <sen>a)")
    leg.plot([], [], color=STEREO, lw=2, label="stereo sensor (label <sen>s)")
    leg.plot([], [], color=TEXT, marker="+", ls="", ms=10, label="beam at the layer (y = tan(a) x, z = 0)")
    leg.plot([], [], color=NEUTRAL, ls=(0, (6, 3)), label="beam plane (z = y$_{det}$ = 0)")
    leg.legend(loc="center", frameon=False, fontsize=12,
               title="<sen> = sensitive id of the geometry id\neach panel zoomed to its own sensors")
    fig.suptitle(f"{title} - sensitive surfaces, beam view (y-z), looking upstream (+x towards the viewer)",
                 color=TEXT, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "sensitive_surfaces_beamview.png"), dpi=110)
    plt.close(fig)


def plot_3d(out, volumes, sensors, vws, title):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig = plt.figure(figsize=(16, 10))
    ax = fig.add_subplot(111, projection="3d")
    for s in sensors:
        c = vcolor(s["volume"], vws)
        ax.add_collection3d(Poly3DCollection([s["corners"]], facecolor=c, edgecolor=c, alpha=0.55, lw=0.6))
    edges = [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
    for vid, v in volumes.items():
        if vid not in vws:
            continue
        cs = np.array([[v["lo"][0] if a == 0 else v["hi"][0], v["lo"][1] if b == 0 else v["hi"][1],
                        v["lo"][2] if c == 0 else v["hi"][2]] for a in (0, 1) for b in (0, 1) for c in (0, 1)])
        for e0, e1 in edges:
            ax.plot(*zip(cs[e0], cs[e1]), color=vcolor(vid, vws), lw=0.5, alpha=0.6)
        ax.text(v["center"][0], v["lo"][1], v["hi"][2], v["name"], color=TEXT, fontsize=9)
    allc = np.concatenate([np.array([v["lo"], v["hi"]]) for vid, v in volumes.items() if vid in vws])
    lo, hi = allc.min(axis=0), allc.max(axis=0)
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_zlim(lo[2], hi[2])
    ax.set_box_aspect((hi - lo) / (hi - lo).max() * np.array([1, 2, 2]))  # transverse x2 for readability
    ax.set_xlabel("x = beam [mm]"); ax.set_ylabel("y = bend [mm]"); ax.set_zlabel("z = vertical [mm]")
    ax.view_init(elev=22, azim=-60)
    ax.set_title(f"{title} - sensors and module-layer volumes (transverse axes stretched x2)", color=TEXT)
    fig.savefig(os.path.join(out, "geometry_3d.png"), dpi=120, bbox_inches="tight")
    plt.close(fig)


def write_obj(out, geo):
    gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
    obj = acts.ObjVisualization3D()
    geo.trackingGeometry.visualize(obj, gctx)
    fn = os.path.join(out, "tracking_geometry.obj")
    obj.write(fn)
    return fn


def write_summary(out, geo, volumes, portals, sensors):
    r = lambda a: [round(float(x), 4) for x in a]  # noqa: E731
    summ = dict(
        detector=geo.detector, frame=str(geo.frame), alignmentSource=geo.alignmentSource,
        volumes=[dict(id=v["id"], name=v["name"], center=r(v["center"]), halfLengths=r(v["half"]),
                      nSensitive=sum(s["volume"] == v["id"] for s in sensors),
                      portals=sorted(p["boundary"] for p in portals.values() if p["volume"] == v["id"]))
                 for v in sorted(volumes.values(), key=lambda v: v["id"])],
        portals=[dict(geometryId=p["gid"], volume=p["volume"], boundary=p["boundary"],
                      center=r(p["corners"].mean(axis=0)), tags=p["tags"])
                 for p in sorted(portals.values(), key=lambda p: (p["volume"], p["boundary"]))],
        sensors=[dict(geometryId=s["gid"], volume=s["volume"], sensitive=s["sensitive"], name=s["name"],
                      sensorId=s["sensorId"], moduleLayer=s["moduleLayer"], top=s["top"], axial=s["axial"],
                      side=s["side"], thickness=round(s["thickness"], 4), center=r(s["center"]),
                      normal=r(s["normal"]))
                 for s in sorted(sensors, key=lambda s: s["gid"])],
    )
    with open(os.path.join(out, "geometry_summary.json"), "w") as f:
        json.dump(summ, f, indent=2)


def main():
    global BEAM_ANGLE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("geometry", help="hps-acts geometry JSON (hps-java SvtGeometryExporter output)")
    ap.add_argument("--outdir", default=None, help="output directory (default: <detector>_geometry_plots)")
    ap.add_argument("--beam-angle", type=float, default=BEAM_ANGLE,
                    help="beam angle to z_det in the bend plane [rad] (default: 0.03052, compact beam_angle 2021)")
    a = ap.parse_args()

    BEAM_ANGLE = a.beam_angle
    geo, volumes, portals, sensors = collect(a.geometry)
    title = geo.detector
    out = a.outdir or f"{title}_geometry_plots"
    os.makedirs(out, exist_ok=True)
    if str(geo.frame).split(".")[-1].lower() != "tracking":
        raise RuntimeError(f"expected a tracking-frame geometry, got {geo.frame}")
    vws = {s["volume"] for s in sensors}

    per_vol = defaultdict(int)
    for s in sensors:
        per_vol[s["volume"]] += 1
    print(f"{title}: frame {geo.frame}, {len(volumes)} volumes, {len(portals)} portals, {len(sensors)} sensors")
    for vid in sorted(volumes):
        v = volumes[vid]
        print(f"  v {vid:2d} {v['name']:9s} x=[{v['lo'][0]:8.1f},{v['hi'][0]:8.1f}] "
              f"y=[{v['lo'][1]:7.1f},{v['hi'][1]:7.1f}] z=[{v['lo'][2]:6.1f},{v['hi'][2]:6.1f}]  "
              f"sensors={per_vol[vid]}  portals={sum(p['volume'] == vid for p in portals.values())}")

    plot_volumes_and_layers(out, volumes, sensors, vws, title)
    files = ["volumes_and_layers.png"]
    for vid in sorted(volumes):
        fn = plot_layers_for_volume(out, volumes[vid], volumes, sensors, portals, vws, title)
        if fn:
            files.append(fn)
    plot_boundaries(out, volumes, portals, vws, title)
    plot_beamview(out, volumes, sensors, vws, title)
    plot_3d(out, volumes, sensors, vws, title)
    files += ["boundaries.png", "sensitive_surfaces_beamview.png", "geometry_3d.png"]
    write_obj(out, geo)
    write_summary(out, geo, volumes, portals, sensors)
    files += ["tracking_geometry.obj", "geometry_summary.json"]
    print("wrote to", os.path.abspath(out) + ":", " ".join(files))


if __name__ == "__main__":
    main()
