"""
CellLab - Chromatin v1 - TEMPORARY visualization rig for the Phase 5 visual
checkpoint. Read-only: everything here is object_merge'd from already-
validated production outputs. Never modifies CELLLAB_CHROMATIN_V1 or any
upstream module. Safe to delete entirely after the visual checkpoint.
"""

import hou

VIZ_OBJ = "ZZ_TMP_CHROMATIN_VIZ"
VIZ_PATH = "/obj/" + VIZ_OBJ

NUCLEUS_OUT = "/obj/CELLLAB_NUCLEUS_V1/OUT_NUCLEUS"
NUCLEOLUS_OUT = "/obj/CELLLAB_NUCLEOLUS_V1/OUT_NUCLEOLUS"
TERRITORY_SEEDS_OUT = "/obj/CELLLAB_CHROMATIN_V1/GENERATE_TERRITORY_SEEDS"
TERRITORIES_OUT = "/obj/CELLLAB_CHROMATIN_V1/OUT_CHROMATIN_TERRITORIES"
SKELETON_OUT = "/obj/CELLLAB_CHROMATIN_V1/OUT_CHROMATIN_SKELETON"
PRIMARY_OUT = "/obj/CELLLAB_CHROMATIN_V1/OUT_CHROMATIN_PRIMARY_FIBERS"
COMBINED_OUT = "/obj/CELLLAB_CHROMATIN_V1/OUT_CHROMATIN_SECONDARY_FIBERS"

VEX_TERRITORY_COLOR = r"""
// deterministic, visually distinct color per territory_id (golden-angle hue spread)
int tid = i@territory_id;
float hue = frac(tid * 0.61803398875);
vector hsv = set(hue, 0.75, 0.95);
v@Cd = hsvtorgb(hsv);
"""

VEX_SECONDARY_COLOR = r"""
// same territory hue, but paled/desaturated so secondary reads as "finer/lighter" than primary
int tid = i@parent_territory_id;
float hue = frac(tid * 0.61803398875);
vector hsv = set(hue, 0.35, 1.0);
v@Cd = hsvtorgb(hsv);
"""

VEX_SPLIT_COLOR_BY_IS_SECONDARY = r"""
// combined primary+secondary stream: color primary strong, secondary pale, both by territory hue
int tid = i@territory_id;
float hue = frac(tid * 0.61803398875);
if (i@is_secondary == 1) {
    v@Cd = hsvtorgb(set(hue, 0.35, 1.0));
    f@_viz_width = 0.0013;
} else {
    v@Cd = hsvtorgb(set(hue, 0.8, 0.9));
    f@_viz_width = 0.0032;
}
"""

VEX_SKELETON_NODE_COLOR = r"""
int tid = i@territory_id;
float hue = frac(tid * 0.61803398875);
v@Cd = hsvtorgb(set(hue, 0.6, 1.0));
int is_root = (f@skeleton_root_distance == 0.0);
f@pscale = is_root ? 0.007 : 0.0045;
"""

VEX_SKELETON_EDGE_WIDTH = r"""
int tid = i@territory_id;
float hue = frac(tid * 0.61803398875);
v@Cd = hsvtorgb(set(hue, 0.5, 0.85));
"""

VEX_NUCLEUS_SHELL_COLOR = r"""
v@Cd = set(0.72, 0.74, 0.80);
"""

VEX_NUCLEOLUS_COLOR = r"""
v@Cd = set(0.85, 0.55, 0.30);
"""

VEX_TERRITORY_POINTCLOUD_COLOR = r"""
int tid = i@territory_id;
float hue = frac(tid * 0.61803398875);
v@Cd = hsvtorgb(set(hue, 0.65, 0.9));
f@pscale = 0.0035;
"""

VEX_TERRITORY_MARKER_COLOR = r"""
int tid = i@territory_id;
float hue = frac(tid * 0.61803398875);
v@Cd = hsvtorgb(set(hue, 0.9, 1.0));
f@pscale = 0.018;
"""

VEX_THIN_POINTCLOUD = r"""
// keep 1 in 6 points, deterministic
if (@ptnum % 6 != 0) { removepoint(0, @ptnum); }
"""

VEX_FILTER_TERRITORIES = r"""
string np = "CH_VIZ_KEEP_LIST";
int keep[] = KEEP_ARRAY;
int tid = i@territory_id;
int found = 0;
for (int i = 0; i < len(keep); i++) { if (keep[i] == tid) { found = 1; break; } }
if (!found) { removepoint(0, @ptnum); }
"""


def make_wrangle(parent, name, run_over, snippet, inputs):
    n = parent.createNode("attribwrangle", name)
    n.parm("class").set(run_over)
    n.parm("snippet").set(snippet)
    for i, src in enumerate(inputs):
        if src is not None:
            n.setInput(i, src)
    return n


def make_copytopoints(parent, name, template_input, target_input):
    # copytopoints::2.0 does NOT copy Cd/pscale onto the instanced geometry
    # by default (found live - markers rendered flat gray) - must opt in via
    # the "Attributes from Target" multiparm.
    n = parent.createNode("copytopoints::2.0", name)
    n.setInput(0, template_input)
    n.setInput(1, target_input)
    n.parm("targetattribs").set(1)
    n.parm("useapply1").set(1)
    n.parm("applyattribs1").set("Cd pscale")
    n.parm("applymethod1").set(0)
    return n


def make_polywire(parent, name, input_node, radius=None, scale_attrib=None):
    # polywire's own output normals are degenerate (0,0,0) - found live,
    # every tube rendered pure black under smooth shading regardless of
    # correct Cd (diffuse term dot(N,L) was always 0). A Normal SOP pass
    # recomputes proper surface normals after the tube mesh is built.
    n = parent.createNode("polywire", name)
    n.setInput(0, input_node)
    if scale_attrib:
        n.parm("usescaleattrib").set("attrib")
        n.parm("scaleattrib").set(scale_attrib)
        n.parm("radius").set(1.0)
    elif radius is not None:
        n.parm("radius").set(radius)
    normal = parent.createNode("normal", name + "_N")
    normal.setInput(0, n)
    return normal


def build():
    print("=" * 72)
    print("BUILD VIZ RIG STARTED")
    obj = hou.node("/obj")
    existing = obj.node(VIZ_OBJ)
    if existing:
        print("Existing viz object found - deleting for clean rebuild.")
        existing.destroy()

    geo = obj.createNode("geo", VIZ_OBJ)
    for c in geo.children():
        c.destroy()

    def om(name, path, xformtype=2):
        n = geo.createNode("object_merge", name)
        n.parm("numobj").set(1)
        n.parm("xformtype").set(xformtype)
        n.parm("objpath1").set(path)
        return n

    om_nucleus = om("OM_NUCLEUS", NUCLEUS_OUT)
    om_nucleolus = om("OM_NUCLEOLUS", NUCLEOLUS_OUT)
    om_seeds = om("OM_TERRITORY_SEEDS", TERRITORY_SEEDS_OUT)
    om_territories = om("OM_TERRITORIES", TERRITORIES_OUT)
    om_skeleton = om("OM_SKELETON", SKELETON_OUT)
    om_primary = om("OM_PRIMARY", PRIMARY_OUT)
    om_combined = om("OM_COMBINED", COMBINED_OUT)

    # -- nucleus cutaway shell (shared by several shots) --------------------
    nucleus_clip = geo.createNode("clip::2.0", "NUCLEUS_CUTAWAY")
    nucleus_clip.setInput(0, om_nucleus)
    nucleus_clip.parm("clipop").set("below")
    nucleus_clip.parm("dofill").set(1)
    nucleus_clip.parmTuple("dir").set((0.0, 0.0, 1.0))
    nucleus_clip.parmTuple("origin").set((0.0, 0.0, 0.0))
    nucleus_color = make_wrangle(geo, "NUCLEUS_SHELL_COLOR", "point", VEX_NUCLEUS_SHELL_COLOR, [nucleus_clip])

    nucleolus_color = make_wrangle(geo, "NUCLEOLUS_COLOR", "point", VEX_NUCLEOLUS_COLOR, [om_nucleolus])

    # -- territory shot: colored downsampled point cloud + marker spheres --
    territory_pc_color = make_wrangle(geo, "TERRITORY_POINTCLOUD_COLOR", "point", VEX_TERRITORY_POINTCLOUD_COLOR, [om_territories])
    territory_pc_thin = make_wrangle(geo, "TERRITORY_PC_THIN", "point", VEX_THIN_POINTCLOUD, [territory_pc_color])

    marker_sphere = geo.createNode("sphere", "MARKER_SPHERE_TEMPLATE")
    marker_sphere.parm("type").set(2)
    marker_sphere.parmTuple("rad").set((1.0, 1.0, 1.0))

    territory_marker_color = make_wrangle(geo, "TERRITORY_MARKER_COLOR", "point", VEX_TERRITORY_MARKER_COLOR, [om_seeds])
    territory_markers = make_copytopoints(geo, "TERRITORY_MARKERS", marker_sphere, territory_marker_color)

    out_territory_shot = geo.createNode("merge", "OUT_SHOT_TERRITORIES")
    out_territory_shot.setInput(0, nucleus_color)
    out_territory_shot.setInput(1, territory_pc_thin)
    out_territory_shot.setInput(2, territory_markers)

    # -- skeleton shot: node spheres + edge tubes ---------------------------
    skeleton_node_color = make_wrangle(geo, "SKELETON_NODE_COLOR", "point", VEX_SKELETON_NODE_COLOR, [om_skeleton])
    skeleton_node_spheres = make_copytopoints(geo, "SKELETON_NODE_SPHERES", marker_sphere, skeleton_node_color)

    skeleton_edge_color = make_wrangle(geo, "SKELETON_EDGE_COLOR", "point", VEX_SKELETON_EDGE_WIDTH, [om_skeleton])
    skeleton_edge_tubes = make_polywire(geo, "SKELETON_EDGE_TUBES", skeleton_edge_color, radius=0.0022)

    out_skeleton_shot = geo.createNode("merge", "OUT_SHOT_SKELETON")
    out_skeleton_shot.setInput(0, nucleus_color)
    out_skeleton_shot.setInput(1, skeleton_node_spheres)
    out_skeleton_shot.setInput(2, skeleton_edge_tubes)

    # -- primary fiber shot ---------------------------------------------
    primary_color = make_wrangle(geo, "PRIMARY_COLOR", "point", VEX_TERRITORY_COLOR, [om_primary])
    primary_tubes = make_polywire(geo, "PRIMARY_TUBES", primary_color, radius=0.0032)

    out_primary_shot = geo.createNode("merge", "OUT_SHOT_PRIMARY")
    out_primary_shot.setInput(0, nucleus_color)
    out_primary_shot.setInput(1, primary_tubes)

    # -- secondary fiber shot (primary thick + secondary thin, combined) ---
    combined_split_color = make_wrangle(geo, "COMBINED_SPLIT_COLOR", "point", VEX_SPLIT_COLOR_BY_IS_SECONDARY, [om_combined])
    combined_tubes = make_polywire(geo, "COMBINED_TUBES", combined_split_color, scale_attrib="_viz_width")

    out_secondary_shot = geo.createNode("merge", "OUT_SHOT_SECONDARY")
    out_secondary_shot.setInput(0, nucleus_color)
    out_secondary_shot.setInput(1, combined_tubes)

    # -- full hierarchy shot: subset of territories to reduce clutter ------
    keep_ids = [0, 5, 11, 17, 22]
    filter_snippet = VEX_FILTER_TERRITORIES.replace("KEEP_ARRAY", "{%s}" % ",".join(str(i) for i in keep_ids))

    hier_seeds = make_wrangle(geo, "HIER_FILTER_SEEDS", "detail", filter_snippet, [territory_marker_color])
    hier_skel_nodes = make_wrangle(geo, "HIER_FILTER_SKEL_NODES", "detail", filter_snippet, [skeleton_node_color])
    hier_skel_edges_pre = make_wrangle(geo, "HIER_FILTER_SKEL_EDGES_PRE", "primitive",
                                        "int keep[] = {%s}; int tid = i@territory_id; int found=0; for(int i=0;i<len(keep);i++){if(keep[i]==tid){found=1;break;}} if(!found){removeprim(0,@primnum,1);}" % ",".join(str(i) for i in keep_ids),
                                        [skeleton_edge_color])
    hier_primary_pre = make_wrangle(geo, "HIER_FILTER_PRIMARY_PRE", "primitive",
                                     "int keep[] = {%s}; int tid = i@territory_id; int found=0; for(int i=0;i<len(keep);i++){if(keep[i]==tid){found=1;break;}} if(!found){removeprim(0,@primnum,1);}" % ",".join(str(i) for i in keep_ids),
                                     [primary_color])
    hier_combined_pre = make_wrangle(geo, "HIER_FILTER_COMBINED_PRE", "primitive",
                                      "int keep[] = {%s}; int tid = i@territory_id; int found=0; for(int i=0;i<len(keep);i++){if(keep[i]==tid){found=1;break;}} if(!found){removeprim(0,@primnum,1);}" % ",".join(str(i) for i in keep_ids),
                                      [combined_split_color])

    hier_skel_nodes_spheres = make_copytopoints(geo, "HIER_SKEL_NODE_SPHERES", marker_sphere, hier_skel_nodes)

    hier_skel_edge_tubes = make_polywire(geo, "HIER_SKEL_EDGE_TUBES", hier_skel_edges_pre, radius=0.0022)
    hier_primary_tubes = make_polywire(geo, "HIER_PRIMARY_TUBES", hier_primary_pre, radius=0.0032)
    hier_combined_tubes = make_polywire(geo, "HIER_COMBINED_TUBES", hier_combined_pre, scale_attrib="_viz_width")

    hier_markers = make_copytopoints(geo, "HIER_MARKERS", marker_sphere, hier_seeds)

    out_hierarchy_shot = geo.createNode("merge", "OUT_SHOT_HIERARCHY")
    out_hierarchy_shot.setInput(0, nucleus_color)
    out_hierarchy_shot.setInput(1, hier_markers)
    out_hierarchy_shot.setInput(2, hier_skel_nodes_spheres)
    out_hierarchy_shot.setInput(3, hier_skel_edge_tubes)
    out_hierarchy_shot.setInput(4, hier_combined_tubes)

    # -- closeup shot: single territory, full detail (skeleton+primary+secondary)
    closeup_id = 11
    closeup_snip = "int tid=i@territory_id; if (tid != %d) { removeprim(0,@primnum,1); }" % closeup_id
    closeup_snip_pt = "int tid=i@territory_id; if (tid != %d) { removepoint(0,@ptnum); }" % closeup_id

    closeup_skel_nodes = make_wrangle(geo, "CLOSEUP_SKEL_NODES", "point", closeup_snip_pt, [skeleton_node_color])
    closeup_skel_edges = make_wrangle(geo, "CLOSEUP_SKEL_EDGES", "primitive", closeup_snip, [skeleton_edge_color])
    closeup_combined = make_wrangle(geo, "CLOSEUP_COMBINED", "primitive", closeup_snip, [combined_split_color])

    closeup_skel_spheres = make_copytopoints(geo, "CLOSEUP_SKEL_SPHERES", marker_sphere, closeup_skel_nodes)

    closeup_skel_tubes = make_polywire(geo, "CLOSEUP_SKEL_TUBES", closeup_skel_edges, radius=0.002)
    closeup_combined_tubes = make_polywire(geo, "CLOSEUP_COMBINED_TUBES", closeup_combined, scale_attrib="_viz_width")

    out_closeup_shot = geo.createNode("merge", "OUT_SHOT_CLOSEUP")
    out_closeup_shot.setInput(0, closeup_skel_spheres)
    out_closeup_shot.setInput(1, closeup_skel_tubes)
    out_closeup_shot.setInput(2, closeup_combined_tubes)

    # -- nucleolus avoidance shot --------------------------------------
    out_nucleolus_shot = geo.createNode("merge", "OUT_SHOT_NUCLEOLUS_AVOIDANCE")
    out_nucleolus_shot.setInput(0, nucleus_color)
    out_nucleolus_shot.setInput(1, nucleolus_color)
    out_nucleolus_shot.setInput(2, combined_tubes)

    geo.layoutChildren()
    print("VIZ RIG BUILD COMPLETE:", geo.path())
    return {
        "geo": geo,
        "territories": out_territory_shot,
        "skeleton": out_skeleton_shot,
        "primary": out_primary_shot,
        "secondary": out_secondary_shot,
        "hierarchy": out_hierarchy_shot,
        "closeup": out_closeup_shot,
        "nucleolus": out_nucleolus_shot,
        "combined_tubes": combined_tubes,
    }


# ---------------------------------------------------------------------------
# Lighting + camera + render helpers
# ---------------------------------------------------------------------------

def create_lights():
    obj = hou.node("/obj")
    for name, pos, intensity in (
        ("ZZ_TMP_KEY_LIGHT", (0.5, 0.8, 1.2), 2.0),
        ("ZZ_TMP_FILL_LIGHT", (-0.8, -0.3, 0.6), 0.8),
    ):
        existing = obj.node(name)
        if existing:
            existing.destroy()
        light = obj.createNode("hlight", name)
        light.parm("light_intensity").set(intensity)
        light.parmTuple("t").set(pos)
    print("lights created: ZZ_TMP_KEY_LIGHT, ZZ_TMP_FILL_LIGHT")


def set_cam_lookat(cam_path, eye, target, up=(0, 1, 0)):
    # setWorldTransform() (not local t/r parms) - this camera has an
    # object-level Input link to _mcp_cam_center, so local parm values do
    # NOT equal world position; setWorldTransform() correctly accounts for
    # that chain (verified live: worldTransform() readback matches intent).
    cam = hou.node(cam_path)
    eye_v = hou.Vector3(eye)
    target_v = hou.Vector3(target)
    up_v = hou.Vector3(up)
    z = (eye_v - target_v).normalized()
    x = up_v.cross(z).normalized()
    y = z.cross(x).normalized()
    mat = hou.Matrix4((
        x[0], x[1], x[2], 0,
        y[0], y[1], y[2], 0,
        z[0], z[1], z[2], 0,
        eye_v[0], eye_v[1], eye_v[2], 1,
    ))
    cam.setWorldTransform(mat)


def render_shot(display_node, eye, target, out_filename, up=(0, 1, 0),
                 cam_path="/obj/_mcp_render_cam", res=(1280, 960)):
    import os
    geo_root = display_node.parent()
    for c in geo_root.children():
        if hasattr(c, "setDisplayFlag"):
            try:
                c.setDisplayFlag(False)
            except Exception:
                pass
    display_node.setDisplayFlag(True)
    display_node.setRenderFlag(True)

    set_cam_lookat(cam_path, eye, target, up)

    rop = hou.node("/out/MCP_OGL_RENDER")
    rop.parm("vobjects").set(geo_root.name())
    rop.parm("camera").set(cam_path)
    rop.parm("shadingmode").set("smooth")
    rop.parm("backfacecull").set(0)
    rop.parm("shadows").set(0)
    rop.parm("res1").set(res[0])
    rop.parm("res2").set(res[1])

    out_dir = r"C:/PROJECTS/HDA/CellLaB/docs/screenshots"
    out_path = out_dir + "/" + out_filename
    if os.path.exists(out_path):
        v = 2
        stem, ext = out_filename.rsplit(".", 1)
        while os.path.exists("%s/%s_v%03d.%s" % (out_dir, stem, v, ext)):
            v += 1
        out_path = "%s/%s_v%03d.%s" % (out_dir, stem, v, ext)
        print("NOTE: %s already existed - writing %s instead" % (out_filename, out_path))

    rop.parm("picture").set(out_path)
    rop.render()
    ok = os.path.exists(out_path)
    size = os.path.getsize(out_path) if ok else 0
    print("RENDERED: %s (exists=%s, %d bytes)" % (out_path, ok, size))
    return out_path


if __name__ == "__main__":
    result = build()
    for k, n in result.items():
        if k == "geo":
            continue
        n.cook(force=True)
        g = n.geometry()
        print(k, "-> points:", len(g.points()), "prims:", len(g.prims()), "errors:", n.errors())
