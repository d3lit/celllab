"""
CellLab - Base Mesh v1 - prototype SOP network builder.

Run from Houdini: Windows -> Python Shell, or File -> Run Script.

WHAT THIS BUILDS
    /obj/CELLLAB_BASE_MESH_V1 containing ordinary SOP nodes only (no HDA):

    BASE_ICOSAHEDRON
      -> TRIANGULAR_SUBDIVIDE      (subnet: N chained single-pass subdivision wrangles)
      -> PROJECT_TO_RADIUS
      -> TANGENTIAL_RELAX          (subnet: N deterministic relax+reproject passes)
      -> PROJECT_TO_RADIUS_FINAL
      -> COMPUTE_NORMALS
      -> CREATE_REST_ATTRIBUTES
      -> VALIDATE_BASE_MESH
      -> OUT_BASE_MESH

NOTES ON ASSUMPTIONS (per CLAUDE.md: never silently assume node/parameter names)
    BASE_ICOSAHEDRON's solid-type parameter is found at build time by scanning
    the node's live menu labels for "Icosahedron" (not a guessed index/name),
    and the resolved label is printed so it can be visually confirmed.
    TRIANGULAR_SUBDIVIDE does NOT use the Subdivide SOP at all - in this
    Houdini version its OpenSubdiv algorithms (including the one labeled
    "Bilinear") always split n-gons into quads rather than doing a pure
    triangle-preserving linear split, which was confirmed by an earlier test
    run producing 0/960 triangle primitives. TRIANGULAR_SUBDIVIDE is instead a
    subnet of hand-written VEX wrangles, one per subdivision level, each doing
    one deterministic 1-to-4 edge-midpoint triangle subdivision pass,
    guaranteeing both triangle-only output and the exact 10*4^level+2
    point-count formula used by VALIDATE_BASE_MESH. An earlier version used a
    single wrangle looping internally over all levels; that was replaced after
    live testing showed it silently produced wrong topology - see the
    TRIANGULAR_SUBDIVIDE comment in build() for the full finding.
    COMPUTE_NORMALS' "type" parm (which attribute class N is written as)
    defaults to "Vertices" in this Houdini version, not "Points" - found by
    live-inspecting its menu labels, never assumed, and explicitly set to
    "Points". Left at its default this caused VALIDATE_BASE_MESH's
    point(0,"N",i) read to silently see a missing point attribute (zero
    vector) and report every point as inward-facing regardless of true
    orientation - see the COMPUTE_NORMALS comment in build().

LIVE VS. BUILD-TIME PARAMETERS
    cell_radius and relax_strength are wired as live channel references
    (VEX chf()) from OUT_BASE_MESH, so editing them on OUT_BASE_MESH and
    recooking updates the mesh without re-running this script.

    subdivision_level and relax_iterations are NOT live: each determines
    how many nodes exist inside a subnet (TRIANGULAR_SUBDIVIDE /
    TANGENTIAL_RELAX respectively), decided at graph construction time.
    Changing either exposed parameter value after the fact is for
    documentation only, until this module is converted into an HDA with a
    proper iteration mechanism. subdivision_level was originally a live
    chi() reference read inside a single looping wrangle; that was changed
    to a baked, chained-per-pass subnet after discovering the loop version
    was silently producing wrong topology - see the TRIANGULAR_SUBDIVIDE
    corrections comment in build() for the full empirical finding. This is
    intentional - see corrections list.

This script does not use nearpoints(), spatial repulsion, randomness, or a
random seed anywhere. TANGENTIAL_RELAX uses only connectivity-based
neighbours() (topology-derived, deterministic).
"""

import hou
import traceback


OBJ_NAME = "CELLLAB_BASE_MESH_V1"
OBJ_PATH = "/obj/" + OBJ_NAME
OUT_NODE_NAME = "OUT_BASE_MESH"
# NOTE: VEX snippets below reference this node via hardcoded relative paths
# ("../OUT_BASE_MESH" or "../../OUT_BASE_MESH") rather than string-templating
# a Python constant into the VEX text. VEX itself uses "%" as its modulo
# operator (see the edge-iteration code), which collides with Python's "%"
# string-formatting operator - templating VEX code that way is unsafe.
# If you rename OUT_NODE_NAME, update the hardcoded paths in the VEX strings
# to match.

DEFAULT_CELL_RADIUS = 1.0
DEFAULT_SUBDIVISION_LEVEL = 3
DEFAULT_RELAX_ITERATIONS = 10
DEFAULT_RELAX_STRENGTH = 0.5

EDGE_CV_WARNING_THRESHOLD = 0.15
RADIUS_ERROR_TOLERANCE = 1.0e-4


# ---------------------------------------------------------------------------
# VEX snippets (deterministic, no randomness, no spatial queries)
# ---------------------------------------------------------------------------

VEX_TRIANGULAR_SUBDIVIDE_SINGLE_PASS = """
// Deterministic linear (non-smoothing) 1-to-4 triangular subdivision via
// edge midpoints: every triangle becomes 4 triangles sharing new
// edge-midpoint points. Exactly ONE pass per node (no internal loop) -
// see CORRECTIONS in the module docstring for why. This node's own
// input (index 0) is a genuinely separate, already-cooked upstream
// node's output, so nprimitives(0)/primpoint(0,...)/point(0,"P",...)
// correctly see that input - there is no same-wrangle self-referential
// read here, which is exactly the property the old looped version was
// missing.
int nprims_before = nprimitives(0);

string edgekeys[];
int    edgemidpts[];

for (int p = 0; p < nprims_before; p++) {
    int pt0 = primpoint(0, p, 0);
    int pt1 = primpoint(0, p, 1);
    int pt2 = primpoint(0, p, 2);

    int a01 = min(pt0, pt1);
    int b01 = max(pt0, pt1);
    string key01 = itoa(a01) + "_" + itoa(b01);
    int idx01 = find(edgekeys, key01);
    int m01;
    if (idx01 < 0) {
        vector pA01 = point(0, "P", pt0);
        vector pB01 = point(0, "P", pt1);
        m01 = addpoint(0, (pA01 + pB01) * 0.5);
        push(edgekeys, key01);
        push(edgemidpts, m01);
    } else {
        m01 = edgemidpts[idx01];
    }

    int a12 = min(pt1, pt2);
    int b12 = max(pt1, pt2);
    string key12 = itoa(a12) + "_" + itoa(b12);
    int idx12 = find(edgekeys, key12);
    int m12;
    if (idx12 < 0) {
        vector pA12 = point(0, "P", pt1);
        vector pB12 = point(0, "P", pt2);
        m12 = addpoint(0, (pA12 + pB12) * 0.5);
        push(edgekeys, key12);
        push(edgemidpts, m12);
    } else {
        m12 = edgemidpts[idx12];
    }

    int a20 = min(pt2, pt0);
    int b20 = max(pt2, pt0);
    string key20 = itoa(a20) + "_" + itoa(b20);
    int idx20 = find(edgekeys, key20);
    int m20;
    if (idx20 < 0) {
        vector pA20 = point(0, "P", pt2);
        vector pB20 = point(0, "P", pt0);
        m20 = addpoint(0, (pA20 + pB20) * 0.5);
        push(edgekeys, key20);
        push(edgemidpts, m20);
    } else {
        m20 = edgemidpts[idx20];
    }

    int t1 = addprim(0, "poly");
    addvertex(0, t1, pt0);
    addvertex(0, t1, m01);
    addvertex(0, t1, m20);

    int t2 = addprim(0, "poly");
    addvertex(0, t2, pt1);
    addvertex(0, t2, m12);
    addvertex(0, t2, m01);

    int t3 = addprim(0, "poly");
    addvertex(0, t3, pt2);
    addvertex(0, t3, m20);
    addvertex(0, t3, m12);

    int t4 = addprim(0, "poly");
    addvertex(0, t4, m01);
    addvertex(0, t4, m12);
    addvertex(0, t4, m20);
}

for (int p = nprims_before - 1; p >= 0; p--) {
    removeprim(0, p, 0);
}
"""

VEX_PROJECT_TO_RADIUS_TOPLEVEL = """
float r = chf("../OUT_BASE_MESH/cell_radius");
if (length(@P) > 1e-8) {
    @P = normalize(@P) * r;
}
"""

VEX_PROJECT_TO_RADIUS_SUBNET = """
float r = chf("../../OUT_BASE_MESH/cell_radius");
if (length(@P) > 1e-8) {
    @P = normalize(@P) * r;
}
"""

VEX_TANGENTIAL_RELAX_PASS = """
// Deterministic connectivity-based tangential Laplacian relax.
// Uses topology neighbours() only - no nearpoints(), no randomness, no seed.
float strength = chf("../../OUT_BASE_MESH/relax_strength");
int neighbors[] = neighbours(0, @ptnum);
int ncount = len(neighbors);

if (ncount > 0) {
    vector centroid = {0, 0, 0};
    for (int i = 0; i < ncount; i++) {
        centroid += point(0, "P", neighbors[i]);
    }
    centroid /= ncount;

    vector laplacian = centroid - @P;
    vector radial = normalize(@P);
    vector tangential = laplacian - radial * dot(laplacian, radial);

    @P = @P + tangential * strength;
}
"""

VEX_CREATE_REST_ATTRIBUTES = """
v@rest   = @P;
v@rest_P = @P;
i@id         = @ptnum;
i@surface_id = @ptnum;
"""

VEX_VALIDATE_BASE_MESH = """
// Detail-mode validation pass. Runs once. Writes val_* detail attributes
// that the Python build script reads back and reports on.

float cell_radius        = chf("../OUT_BASE_MESH/cell_radius");
int   subdivision_level  = chi("../OUT_BASE_MESH/subdivision_level");

int npts   = npoints(0);
int nprims = nprimitives(0);

// --- 1. all primitives are triangles ---------------------------------
int nontriangle_count = 0;
for (int p = 0; p < nprims; p++) {
    if (primvertexcount(0, p) != 3) {
        nontriangle_count += 1;
    }
}

// --- 2-5. edge topology: boundary / non-manifold / euler -------------
// Parallel arrays instead of an associative map: edgekeys[i] <-> edgecounts[i]
// <-> edgelens[i]. Avoids VEX foreach-over-map/associative-array syntax,
// which turned out not to behave as expected in this Houdini version -
// find()/push() on plain typed arrays are a more standard, stable pattern.
// O(edges^2) worst case, fine at prototype subdivision levels; would need
// revisiting if subdivision_level is pushed much higher.
string edgekeys[];
int    edgecounts[];
float  edgelens[];

for (int p = 0; p < nprims; p++) {
    int vcount = primvertexcount(0, p);
    for (int i = 0; i < vcount; i++) {
        int pt0 = primpoint(0, p, i);
        int pt1 = primpoint(0, p, (i + 1) % vcount);
        int a = min(pt0, pt1);
        int b = max(pt0, pt1);
        string key = itoa(a) + "_" + itoa(b);

        int idx = find(edgekeys, key);
        if (idx < 0) {
            vector p0 = point(0, "P", pt0);
            vector p1 = point(0, "P", pt1);
            push(edgekeys, key);
            push(edgecounts, 1);
            push(edgelens, distance(p0, p1));
        } else {
            edgecounts[idx] += 1;
        }
    }
}

int unique_edges = len(edgekeys);
int boundary_edges    = 0;
int nonmanifold_edges = 0;
float minlen = 1e18;
float maxlen = -1e18;
float sumlen = 0.0;

for (int e = 0; e < unique_edges; e++) {
    int ecount = edgecounts[e];
    if (ecount == 1) { boundary_edges += 1; }
    if (ecount > 2)  { nonmanifold_edges += 1; }

    float elen = edgelens[e];
    if (elen < minlen) { minlen = elen; }
    if (elen > maxlen) { maxlen = elen; }
    sumlen += elen;
}

float meanlen = (unique_edges > 0) ? sumlen / unique_edges : 0.0;

float variance = 0.0;
for (int e2 = 0; e2 < unique_edges; e2++) {
    float d = edgelens[e2] - meanlen;
    variance += d * d;
}
variance = (unique_edges > 0) ? variance / unique_edges : 0.0;
float stddev = sqrt(variance);
float cv = (meanlen > 0) ? stddev / meanlen : 0.0;

int euler_characteristic = npts - unique_edges + nprims;

// --- 6. outward normals ------------------------------------------------
int inward_normal_count = 0;
for (int i = 0; i < npts; i++) {
    vector p = point(0, "P", i);
    vector n = point(0, "N", i);
    if (dot(normalize(n), normalize(p)) <= 0) {
        inward_normal_count += 1;
    }
}

// --- 7. radius error -----------------------------------------------------
float max_radius_error = 0.0;
float sum_radius_error = 0.0;
for (int i = 0; i < npts; i++) {
    vector pi = point(0, "P", i);
    float rlen = length(pi);
    float err = abs(rlen - cell_radius);
    if (err > max_radius_error) { max_radius_error = err; }
    sum_radius_error += err;
}
float mean_radius_error = (npts > 0) ? sum_radius_error / npts : 0.0;

// --- 8. duplicate points ---------------------------------------------
// Same parallel-array pattern as the edge histogram above.
string poskeys[];
int    poscounts[];
for (int i = 0; i < npts; i++) {
    vector p = point(0, "P", i);
    string pkey = sprintf("%.5f_%.5f_%.5f", p.x, p.y, p.z);

    int idx = find(poskeys, pkey);
    if (idx < 0) {
        push(poskeys, pkey);
        push(poscounts, 1);
    } else {
        poscounts[idx] += 1;
    }
}
int duplicate_point_count = 0;
for (int k = 0; k < len(poscounts); k++) {
    if (poscounts[k] > 1) { duplicate_point_count += 1; }
}

// --- 9. expected point count: 10 * 4^level + 2 ------------------------
int expected_points  = 10 * (int)pow(4.0, subdivision_level) + 2;
int point_count_ok   = (npts == expected_points);

// --- write results as detail attributes --------------------------------
i@val_point_count          = npts;
i@val_expected_point_count = expected_points;
i@val_point_count_ok       = point_count_ok;

i@val_prim_count         = nprims;
i@val_nontriangle_count  = nontriangle_count;

i@val_unique_edge_count      = unique_edges;
i@val_boundary_edge_count    = boundary_edges;
i@val_nonmanifold_edge_count = nonmanifold_edges;

i@val_euler_characteristic = euler_characteristic;

i@val_inward_normal_count = inward_normal_count;

f@val_max_radius_error  = max_radius_error;
f@val_mean_radius_error = mean_radius_error;

i@val_duplicate_point_count = duplicate_point_count;

f@val_min_edge_length  = minlen;
f@val_max_edge_length  = maxlen;
f@val_mean_edge_length = meanlen;
f@val_edge_length_cv   = cv;
"""


# ---------------------------------------------------------------------------
# Defensive parameter helpers - never silently assume, always report
# ---------------------------------------------------------------------------

def find_and_set_menu_by_label(node, label_substring, description):
    """Scan every parm on node for a menu whose label contains label_substring
    (case-insensitive) and set it. Avoids guessing parm names/indices, which
    differ across Houdini versions - inspects the live menu content instead."""
    for p in node.parms():
        try:
            labels = p.parmTemplate().menuLabels()
        except Exception:
            continue
        if not labels:
            continue
        for i, lbl in enumerate(labels):
            if label_substring.lower() in lbl.lower():
                p.set(i)
                print("  [OK] {}.{} set to index {} -> '{}'   ({})".format(
                    node.path(), p.name(), i, lbl, description))
                return True
    print("  [WARNING] No menu parameter on {} has an item matching '{}'. {} NOT set.".format(
        node.path(), label_substring, description))
    return False


def find_and_set_menu_by_label_on_parm(node, parm_name, label_substring, description):
    """Like find_and_set_menu_by_label, but scoped to one named parm. Needed
    when a node has multiple menu parms that share a label substring (e.g.
    the Normal SOP's "type" parm and its "grouptype" parm both have a
    "Points" entry) - scanning all parms could silently set the wrong one."""
    parm = node.parm(parm_name)
    if parm is None:
        print("  [WARNING] {} has no parm named '{}'. {} NOT set.".format(
            node.path(), parm_name, description))
        return False
    try:
        labels = parm.parmTemplate().menuLabels()
    except Exception:
        labels = None
    if not labels:
        print("  [WARNING] {}.{} has no menu labels. {} NOT set.".format(
            node.path(), parm_name, description))
        return False
    for i, lbl in enumerate(labels):
        if label_substring.lower() in lbl.lower():
            parm.set(i)
            print("  [OK] {}.{} set to index {} -> '{}'   ({})".format(
                node.path(), parm_name, i, lbl, description))
            return True
    print("  [WARNING] {}.{} has no item matching '{}'. {} NOT set.".format(
        node.path(), parm_name, label_substring, description))
    return False


def dump_menu_parms(node):
    print("  [INFO] Menu-type parameters on {}:".format(node.path()))
    any_found = False
    for p in node.parms():
        try:
            labels = p.parmTemplate().menuLabels()
        except Exception:
            continue
        if labels:
            any_found = True
            print("      {} : {}".format(p.name(), list(labels)))
    if not any_found:
        print("      (none found)")


def safe_set_string(node, parm_candidates, value, description):
    for name in parm_candidates:
        parm = node.parm(name)
        if parm is not None:
            try:
                parm.set(value)
                print("  [OK] {}.{} = '{}'   ({})".format(node.path(), name, value, description))
                return True
            except Exception:
                continue
    print("  [WARNING] none of {} found/settable on {}. {} NOT set - please set manually.".format(
        parm_candidates, node.path(), description))
    return False


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------

def build():
    created_nodes = []

    obj_level = hou.node("/obj")

    existing = obj_level.node(OBJ_NAME)
    if existing is not None:
        print("Existing node found at {} - deleting for clean rebuild.".format(OBJ_PATH))
        existing.destroy()

    geo_node = obj_level.createNode("geo", OBJ_NAME)
    created_nodes.append(geo_node)

    # remove any auto-created default children (e.g. a default file SOP)
    for child in geo_node.children():
        child.destroy()

    # --- BASE_ICOSAHEDRON ------------------------------------------------
    base = geo_node.createNode("platonic", "BASE_ICOSAHEDRON")
    created_nodes.append(base)
    # Solid-type menu content/order is not assumed - the live menu is
    # scanned for an item whose label contains "Icosahedron".
    if not find_and_set_menu_by_label(base, "icosahedron", "solid type should be Icosahedron"):
        dump_menu_parms(base)

    # --- TRIANGULAR_SUBDIVIDE (subnet: N chained single-pass wrangles) ------
    # Implemented directly in VEX rather than the Subdivide SOP. The
    # Subdivide SOP's OpenSubdiv "Bilinear" algorithm (found via live
    # menu-label search) turned out to always split n-gons into quads in
    # this Houdini version - confirmed empirically (F=960 from a 20-face
    # icosahedron over 3 iterations is exactly the quad-doubling count, and
    # VALIDATE_BASE_MESH reported 960/960 primitives as non-triangle). No
    # pure "Loop, unsmoothed" scheme was found either, and Loop-with-
    # smoothing would pre-smooth positions before TANGENTIAL_RELAX runs,
    # which conflicts with keeping subdivision purely topological.
    #
    # This is one chained wrangle PER subdivision level, each doing exactly
    # one 1-to-4 edge-midpoint pass - NOT a single wrangle looping
    # internally over SUBDIV_LEVEL iterations. An earlier single-wrangle
    # version looped over `for (int iter = 0; iter < SUBDIV_LEVEL; iter++)`
    # re-reading nprimitives(0)/primpoint(0,...)/point(0,"P",...) each pass;
    # empirically (instrumented with debug detail attributes and verified
    # against the real output geometry) those reads stayed pinned to the
    # ORIGINAL 12-point/20-triangle input snapshot on every iteration, even
    # though addprim()/addpoint()/removeprim() writes did land in the real
    # output. Each "iteration" therefore re-subdivided the base mesh from
    # scratch instead of the previous iteration's result, and independently
    # re-added its own copies of the same edge-midpoints - confirmed by
    # subdivision_level=3 producing exactly 12 + 3*30 = 102 points (30
    # duplicate groups) and 3*80 = 240 primitives, instead of the correct
    # 642 points / 1280 primitives, with a validation report showing wrong
    # Euler characteristic and inward normals. Splitting subdivision into
    # one node per pass sidesteps this entirely: each node's input (index 0)
    # is a separate, already-cooked upstream node's real output, so its
    # reads are never stale. This mirrors TANGENTIAL_RELAX below, which
    # already used this same chained-node-per-iteration pattern.
    #
    # Consequence: subdivision_level is BAKED into the node graph at Python
    # build time, exactly like relax_iterations - it is no longer a live
    # chi() channel reference. See LIVE VS. BUILD-TIME PARAMETERS above.
    subdivide = geo_node.createNode("subnet", "TRIANGULAR_SUBDIVIDE")
    created_nodes.append(subdivide)
    subdivide.setInput(0, base)

    for c in subdivide.children():
        c.destroy()

    n_subdiv_passes = max(DEFAULT_SUBDIVISION_LEVEL, 0)
    subdiv_indirect_in = subdivide.indirectInputs()[0]
    subdiv_prev = subdiv_indirect_in

    if n_subdiv_passes == 0:
        subdiv_passthrough = subdivide.createNode("null", "SUBDIVIDE_PASSTHROUGH")
        subdiv_passthrough.setInput(0, subdiv_prev)
        created_nodes.append(subdiv_passthrough)
        subdiv_prev = subdiv_passthrough
    else:
        for i in range(1, n_subdiv_passes + 1):
            idx = "{:02d}".format(i)
            subdiv_pass = subdivide.createNode("attribwrangle", "SUBDIVIDE_PASS_" + idx)
            subdiv_pass.setInput(0, subdiv_prev)
            safe_set_string(subdiv_pass, ["class"], "detail", "run over Detail (Only Once)")
            subdiv_pass.parm("snippet").set(VEX_TRIANGULAR_SUBDIVIDE_SINGLE_PASS)
            created_nodes.append(subdiv_pass)
            subdiv_prev = subdiv_pass

    subdiv_prev.setDisplayFlag(True)
    subdiv_prev.setRenderFlag(True)
    subdivide.layoutChildren()

    # --- PROJECT_TO_RADIUS -------------------------------------------------
    project = geo_node.createNode("attribwrangle", "PROJECT_TO_RADIUS")
    created_nodes.append(project)
    project.setInput(0, subdivide)
    project.parm("snippet").set(VEX_PROJECT_TO_RADIUS_TOPLEVEL)

    # --- TANGENTIAL_RELAX (subnet: deterministic chained passes) ----------
    relax_subnet = geo_node.createNode("subnet", "TANGENTIAL_RELAX")
    created_nodes.append(relax_subnet)
    relax_subnet.setInput(0, project)

    for c in relax_subnet.children():
        c.destroy()

    n_passes = max(DEFAULT_RELAX_ITERATIONS, 0)
    indirect_in = relax_subnet.indirectInputs()[0]
    prev = indirect_in

    if n_passes == 0:
        passthrough = relax_subnet.createNode("null", "RELAX_PASSTHROUGH")
        passthrough.setInput(0, prev)
        created_nodes.append(passthrough)
        prev = passthrough
    else:
        for i in range(1, n_passes + 1):
            idx = "{:02d}".format(i)

            relax_pass = relax_subnet.createNode("attribwrangle", "TANGENTIAL_RELAX_PASS_" + idx)
            relax_pass.setInput(0, prev)
            relax_pass.parm("snippet").set(VEX_TANGENTIAL_RELAX_PASS)
            created_nodes.append(relax_pass)

            reproject_pass = relax_subnet.createNode("attribwrangle", "REPROJECT_PASS_" + idx)
            reproject_pass.setInput(0, relax_pass)
            reproject_pass.parm("snippet").set(VEX_PROJECT_TO_RADIUS_SUBNET)
            created_nodes.append(reproject_pass)

            prev = reproject_pass

    prev.setDisplayFlag(True)
    prev.setRenderFlag(True)
    relax_subnet.layoutChildren()

    # --- PROJECT_TO_RADIUS_FINAL -------------------------------------------
    project_final = geo_node.createNode("attribwrangle", "PROJECT_TO_RADIUS_FINAL")
    created_nodes.append(project_final)
    project_final.setInput(0, relax_subnet)
    project_final.parm("snippet").set(VEX_PROJECT_TO_RADIUS_TOPLEVEL)

    # --- COMPUTE_NORMALS -----------------------------------------------------
    # The Normal SOP's "type" parm (which attribute class to write N as)
    # defaults to "Vertices" in this Houdini version, NOT "Points" - found
    # by live-inspecting its menu labels ('Points','Vertices','Primitives',
    # 'Detail'), never assumed. Left at its default, N ends up as a vertex
    # attribute; CREATE_REST_ATTRIBUTES/VALIDATE_BASE_MESH downstream both
    # read it with VEX point(0,"N",i), which only sees POINT attributes -
    # against a vertex-only N that call silently returns a zero vector, so
    # normalize(N) is degenerate and dot(normalize(N),normalize(P)) <= 0
    # for literally every point regardless of true orientation. This
    # produced an earlier validation run reporting all 642/642 points as
    # "inward-facing", which was chased down a wrong path (suspecting
    # BASE_ICOSAHEDRON winding) before being confirmed as this attribute-
    # class mismatch by testing Normal SOP output directly with type
    # explicitly forced to each option. type must be set to "Points".
    compute_normals = geo_node.createNode("normal", "COMPUTE_NORMALS")
    created_nodes.append(compute_normals)
    compute_normals.setInput(0, project_final)
    find_and_set_menu_by_label_on_parm(
        compute_normals, "type", "points", "write N as a point attribute, not vertex")

    # --- CREATE_REST_ATTRIBUTES --------------------------------------------
    rest_attrs = geo_node.createNode("attribwrangle", "CREATE_REST_ATTRIBUTES")
    created_nodes.append(rest_attrs)
    rest_attrs.setInput(0, compute_normals)
    rest_attrs.parm("snippet").set(VEX_CREATE_REST_ATTRIBUTES)

    # --- VALIDATE_BASE_MESH --------------------------------------------------
    validate = geo_node.createNode("attribwrangle", "VALIDATE_BASE_MESH")
    created_nodes.append(validate)
    validate.setInput(0, rest_attrs)
    safe_set_string(validate, ["class"], "detail", "run over Detail (Only Once)")
    validate.parm("snippet").set(VEX_VALIDATE_BASE_MESH)

    # --- OUT_BASE_MESH -------------------------------------------------------
    out_node = geo_node.createNode("null", OUT_NODE_NAME)
    created_nodes.append(out_node)
    out_node.setInput(0, validate)

    ptg = out_node.parmTemplateGroup()
    ptg.append(hou.FloatParmTemplate(
        "cell_radius", "Cell Radius", 1,
        default_value=(DEFAULT_CELL_RADIUS,), min=0.001, max=100.0))
    ptg.append(hou.IntParmTemplate(
        "subdivision_level", "Subdivision Level", 1,
        default_value=(DEFAULT_SUBDIVISION_LEVEL,), min=0, max=6))
    ptg.append(hou.IntParmTemplate(
        "relax_iterations", "Relax Iterations", 1,
        default_value=(DEFAULT_RELAX_ITERATIONS,), min=0, max=50))
    ptg.append(hou.FloatParmTemplate(
        "relax_strength", "Relax Strength", 1,
        default_value=(DEFAULT_RELAX_STRENGTH,), min=0.0, max=1.0))
    out_node.setParmTemplateGroup(ptg)

    print("  [NOTE] subdivision_level={} was baked into TRIANGULAR_SUBDIVIDE at "
          "build time ({} pass nodes), and relax_iterations={} was baked into "
          "TANGENTIAL_RELAX at build time ({} pass pairs). Editing either on {} "
          "afterward is documentation only until this module becomes an HDA. "
          "cell_radius and relax_strength ARE live - edit + recook to update "
          "without rebuilding."
          .format(n_subdiv_passes, n_subdiv_passes, n_passes, n_passes, out_node.path()))

    out_node.setDisplayFlag(True)
    out_node.setRenderFlag(True)

    # --- documentation sticky note -------------------------------------------
    note = geo_node.createStickyNote("DOWNSTREAM_CONTRACT_NOTE")
    note.setText(
        "DOWNSTREAM CONTRACT - CellLab Base Mesh v1\n"
        "\n"
        "- Point count, point order and topology set here MUST be preserved.\n"
        "  Downstream deformation modules must not add, remove, weld, or\n"
        "  re-order points, and must not change primitive winding/topology.\n"
        "- Deformation modules may write to P and N only.\n"
        "- v@rest and v@rest_P are frozen at build time - never overwrite them.\n"
        "- i@id and i@surface_id are stable per-point identifiers - never reassign.\n"
        "- cell_radius and relax_strength are live channel refs (VEX chf())\n"
        "  from OUT_BASE_MESH - edit + recook to update without rebuilding.\n"
        "  TRIANGULAR_SUBDIVIDE is a subnet of hand-written VEX 1-to-4 edge-\n"
        "  midpoint subdivision passes, one node per level (not the Subdivide\n"
        "  SOP - that node's OpenSubdiv algorithms only produced quads in this\n"
        "  Houdini version; and not a single looping wrangle either - that\n"
        "  silently produced wrong topology, see build() comments).\n"
        "- subdivision_level is baked into the TRIANGULAR_SUBDIVIDE subnet's\n"
        "  node count, and relax_iterations into TANGENTIAL_RELAX's, both at\n"
        "  Python build time - re-run the build script to change either.\n"
        "  Both become properly live once this module is converted into an HDA.\n"
        "- Edge-length coefficient of variation (CV) is reported but only WARNS\n"
        "  above 0.15 - it never hard-fails validation by itself."
    )
    try:
        note.setPosition(hou.Vector2(-6, 3))
        note.setSize(hou.Vector2(7, 3.4))
        note.setColor(hou.Color((1.0, 0.95, 0.6)))
    except Exception:
        pass

    geo_node.layoutChildren()
    geo_node.moveToGoodPosition()

    # --- force cook so validation attributes and node errors are current ---
    out_node.cook(force=True)

    return geo_node, out_node, created_nodes


def report_created_nodes(created_nodes):
    print("-" * 72)
    print("CREATED NODES ({}):".format(len(created_nodes)))
    for n in created_nodes:
        print("  " + n.path())
    print("-" * 72)


def report_node_errors_and_warnings(geo_node):
    print("NODE ERRORS AND WARNINGS")
    any_issues = False

    def check(n):
        found = False
        errs = n.errors()
        warns = n.warnings()
        if errs:
            found = True
            print("  ERROR in {}:".format(n.path()))
            for e in errs:
                print("      " + e)
        if warns:
            found = True
            print("  WARNING in {}:".format(n.path()))
            for w in warns:
                print("      " + w)
        return found

    for n in geo_node.children():
        if check(n):
            any_issues = True
        if n.type().name() == "subnet":
            for sc in n.children():
                if check(sc):
                    any_issues = True

    if not any_issues:
        print("  No node errors or warnings reported.")
    print("-" * 72)


def report_validation(out_node):
    print("VALIDATE_BASE_MESH REPORT")
    geo = out_node.geometry()

    def gi(name):
        return geo.attribValue(name)

    def gf(name):
        return geo.attribValue(name)

    point_count          = gi("val_point_count")
    expected_point_count = gi("val_expected_point_count")
    point_count_ok        = bool(gi("val_point_count_ok"))

    prim_count         = gi("val_prim_count")
    nontriangle_count  = gi("val_nontriangle_count")

    unique_edges      = gi("val_unique_edge_count")
    boundary_edges    = gi("val_boundary_edge_count")
    nonmanifold_edges = gi("val_nonmanifold_edge_count")

    euler = gi("val_euler_characteristic")

    inward_normal_count = gi("val_inward_normal_count")

    max_radius_error  = gf("val_max_radius_error")
    mean_radius_error = gf("val_mean_radius_error")

    duplicate_point_count = gi("val_duplicate_point_count")

    min_edge  = gf("val_min_edge_length")
    max_edge  = gf("val_max_edge_length")
    mean_edge = gf("val_mean_edge_length")
    edge_cv   = gf("val_edge_length_cv")

    checks = []
    checks.append(("All primitives are triangles", nontriangle_count == 0,
                    "non-triangle prims: {}".format(nontriangle_count)))
    checks.append(("No boundary edges", boundary_edges == 0,
                    "boundary edges: {}".format(boundary_edges)))
    checks.append(("No non-manifold edges", nonmanifold_edges == 0,
                    "non-manifold edges: {}".format(nonmanifold_edges)))
    checks.append(("Every edge belongs to exactly two primitives",
                    (boundary_edges == 0 and nonmanifold_edges == 0),
                    "derived from boundary + non-manifold edge counts"))
    checks.append(("Euler characteristic V - E + F == 2", euler == 2,
                    "V={} E={} F={} -> chi={}".format(point_count, unique_edges, prim_count, euler)))
    checks.append(("Outward-facing normals", inward_normal_count == 0,
                    "inward-facing points: {}".format(inward_normal_count)))
    checks.append(("Radius error within tolerance ({})".format(RADIUS_ERROR_TOLERANCE),
                    max_radius_error <= RADIUS_ERROR_TOLERANCE,
                    "max err: {:.8f}  mean err: {:.8f}".format(max_radius_error, mean_radius_error)))
    checks.append(("No duplicate points", duplicate_point_count == 0,
                    "duplicate point groups: {}".format(duplicate_point_count)))
    checks.append(("Point count matches 10*4^level+2", point_count_ok,
                    "actual: {}  expected: {}".format(point_count, expected_point_count)))

    all_passed = True
    for label, ok, detail in checks:
        status = "PASS" if ok else "FAIL"
        if not ok:
            all_passed = False
        print("  [{}] {} - {}".format(status, label, detail))

    print("")
    print("  Edge length stats:")
    print("    min  = {:.6f}".format(min_edge))
    print("    max  = {:.6f}".format(max_edge))
    print("    mean = {:.6f}".format(mean_edge))
    print("    CV   = {:.6f}".format(edge_cv))
    if edge_cv > EDGE_CV_WARNING_THRESHOLD:
        print("  [WARNING] edge length CV {:.4f} exceeds warning threshold {:.2f}. "
              "This does NOT fail validation by itself - consider more relax_iterations "
              "or higher relax_strength if uniformity matters for the current use case."
              .format(edge_cv, EDGE_CV_WARNING_THRESHOLD))
    else:
        print("  [OK] edge length CV within warning threshold ({:.2f}).".format(EDGE_CV_WARNING_THRESHOLD))

    print("")
    if all_passed:
        print("  OVERALL VALIDATION: PASSED")
    else:
        print("  OVERALL VALIDATION: FAILED - see FAIL lines above")
    print("-" * 72)


# ---------------------------------------------------------------------------
# Execution wrapper
# ---------------------------------------------------------------------------

try:
    print("=" * 72)
    print("BUILD STARTED")
    print("Target: {}".format(OBJ_PATH))
    print("=" * 72)

    geo_node, out_node, created_nodes = build()

    report_created_nodes(created_nodes)
    report_node_errors_and_warnings(geo_node)
    report_validation(out_node)

    out_node.setSelected(True, clear_all_selected=True)

    print("BUILD COMPLETE")
    print("CREATED NODE:", geo_node.path())
    print("OUTPUT NODE:", out_node.path())
    print("=" * 72)

except Exception:
    error_text = traceback.format_exc()
    print(error_text)

    # Best-effort: even on a failed/partial build, surface per-node cook
    # errors and warnings so the real underlying cause (e.g. a VEX compile
    # error) is visible instead of only the generic cook-failure exception.
    partial_geo = hou.node(OBJ_PATH)
    if partial_geo is not None:
        print("Reporting node errors/warnings from the partially-built network:")
        try:
            report_node_errors_and_warnings(partial_geo)
        except Exception:
            print("  (failed to gather node error report)")

    hou.ui.displayMessage(
        error_text,
        severity=hou.severityType.Error,
        title="Houdini Build Error"
    )

    raise
