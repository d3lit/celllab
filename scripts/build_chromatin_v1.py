"""
CellLab - Chromatin v1 - prototype SOP network builder (Stage 10 v2).

Run from Houdini: Windows -> Python Shell, or File -> Run Script.
Safe to run repeatedly (destroys and rebuilds /obj/CELLLAB_CHROMATIN_V1 only;
never touches upstream production modules).

WHAT THIS BUILDS
    /obj/CELLLAB_CHROMATIN_V1, reading (read-only, via object_merge) from:
        /obj/CELLLAB_NUCLEUS_V1/OUT_NUCLEUS
        /obj/CELLLAB_NUCLEUS_V1/OUT_NUCLEUS_SDF
        /obj/CELLLAB_NUCLEOLUS_V1/OUT_NUCLEOLUS
        /obj/CELLLAB_NUCLEOLUS_V1/OUT_NUCLEOLUS_SDF

    Hierarchy: Nuclear Interior -> Chromosome Territories -> Territory
    Skeleton Graph -> Primary Chromatin Fibers -> Secondary Chromatin
    Fibers -> Chromatin Points -> Chromatin Fields -> Chromatin Occupancy SDF.

CONVENTIONS CARRIED OVER FROM NUCLEUS V1 / NUCLEOLUS V1 (read live from the
existing production networks before writing a single line of this file):
    - Detail-mode wrangles read live parameters via chi()/chf()/chv() against
      the OUT_* null's own parameters (e.g. chf(np + "/chromatin_...")) so
      most values stay live-editable without a full rebuild. Counts that
      change node topology (e.g. skeleton node counts if ever unrolled into
      per-node subnets) would need baking; this module keeps that kind of
      per-territory iteration INSIDE wrangles (bounded for loops over a
      small requested count), not as separate created nodes, so nothing here
      needs to be baked - all chromatin_* parameters stay live.
    - Deterministic per-index hashing: int base = i*2654435761 + seed*40503;
      random(base+1 / 7919 / 104729) for independent axes. No rand()/other
      non-deterministic sources anywhere.
    - Interior point candidate generation is done by hand in VEX (addpoint
      in a bounded attempt loop against a live SDF via volumesample), NOT
      via the native Scatter SOP - this project's established pattern
      (GENERATE_NUCLEUS_INTERIOR_CANDIDATES in Nucleolus v1), kept here for
      exact violation/rejection accounting and consistency.
    - True nucleus/nucleolus extents are read from each SDF's own live
      primintrinsic("bounds", prim) - NEVER from nucleus_available_radius_x/
      y/z (that attribute is Cytoplasm's available room around the nucleus,
      not the nucleus's own size; using it was confirmed in Nucleus v1 /
      Nucleolus v1 to cause ~88% candidate rejection).
    - Iterative position-correction wrangles (relaxation, constraint
      projection) always keep a local working_p[] array and read input
      geometry exactly once; setpointattrib() is only called once at the
      very end. Houdini VEX point(0,"P",i) does NOT reliably see writes made
      earlier in the SAME wrangle execution - confirmed live in Nucleolus v1
      (CONSTRAIN_TO_NUCLEUS). Violating this silently produces wrong output.
    - Constraint projection uses bounded bisection (8 iterations) between a
      known-safe point (e.g. territory/parent center) and the violating
      point - never an unbounded while loop.
    - Coherent fields (heterochromatin/euchromatin/etc.) are built from
      noise() modulated by depth/bias terms, never per-point rand() speckle.
    - Validation nodes aggregate every check via hasdetailattrib guards and
      explicit error() calls, writing one final *_validation_passed int.

NOTE ON EXISTING SEED FIELDS
    OUT_NUCLEUS and OUT_NUCLEOLUS already carry placeholder point attributes
    chromatin_density / heterochromatin_probability / euchromatin_probability
    (declared for exactly this future module). This build's own
    SAMPLE_CHROMATIN_FIELDS stage samples them from the merged input via
    nearpoint() as a coherent prior, then layers the depth/lamina/nucleolus-
    association model from spec section 7 on top - it does not throw them
    away and recompute from scratch.
"""

import hou


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

OBJ_NAME = "CELLLAB_CHROMATIN_V1"
OBJ_PATH = "/obj/" + OBJ_NAME
# OUT_MAIN is the 50,000-point interior candidate cloud (Phase 1 output) AND
# the live-parameter home (NP below) - renamed from OUT_CHROMATIN_POINTS
# (audit finding: that name collided with the future Phase 9 "final
# primary+secondary resampled points" output, which is a DIFFERENT
# geometry that does not exist yet). A separate, currently unconnected
# OUT_CHROMATIN_POINTS stub null is created at the end of build() and
# reserved for Phase 9 - see the "Phase 9 reserved" comment there.
OUT_MAIN = "OUT_CHROMATIN_INTERIOR_CANDIDATES"

NUCLEUS_OUT = "/obj/CELLLAB_NUCLEUS_V1/OUT_NUCLEUS"
NUCLEUS_SDF_OUT = "/obj/CELLLAB_NUCLEUS_V1/OUT_NUCLEUS_SDF"
NUCLEOLUS_OUT = "/obj/CELLLAB_NUCLEOLUS_V1/OUT_NUCLEOLUS"
NUCLEOLUS_SDF_OUT = "/obj/CELLLAB_NUCLEOLUS_V1/OUT_NUCLEOLUS_SDF"

NP = "/obj/" + OBJ_NAME + "/" + OUT_MAIN  # live-parameter home, mirrors nucleolus convention

DEFAULTS = {
    # section 6 - nuclear interior sampling
    "chromatin_interior_point_count": 50000,
    "chromatin_sampling_seed": 0,
    "chromatin_nuclear_clearance": 0.02,
    "chromatin_nucleolus_clearance": 0.02,
    "chromatin_sampling_mode": 0,
    # section 8 - territories
    "chromatin_territory_count": 23,
    "territory_density_power": 1.0,
    "territory_depth_power": 1.0,
    "territory_spacing_power": 2.0,
    "territory_min_spacing": 0.08,
    "territory_anisotropy": 0.15,
    "territory_boundary_influence": 0.15,
    "chromatin_territory_seed_mode": 0,
    # section 10 - skeleton
    "territory_skeleton_nodes": 12,
    "territory_skeleton_neighbor_count": 3,
    "territory_skeleton_loop_probability": 0.15,
    "territory_skeleton_max_edge_length": 0.15,
    "territory_skeleton_seed": 0,
    # section 11 - primary fibers
    "primary_fibers_per_territory": 4,
    "primary_fiber_points": 64,
    "primary_fiber_step": 0.015,
    "primary_fiber_persistence": 0.85,
    "primary_fiber_noise_scale": 4.0,
    "primary_fiber_noise_strength": 0.2,
    "primary_fiber_seed": 0,
    "primary_fiber_skeleton_attraction": 0.65,
    "primary_fiber_territory_attraction": 0.2,
    "primary_fiber_max_step_correction": 0.05,
    "primary_relax_iterations": 4,
    "chromatin_relax_strength": 0.3,
    "chromatin_repulsion_radius": 0.02,
    "chromatin_repulsion_strength": 0.25,
    # section 12 - secondary fibers
    "secondary_fibers_per_primary": 3,
    "secondary_fiber_points": 32,
    "secondary_fiber_length": 0.10,
    "secondary_branch_angle": 35.0,
    "secondary_branch_angle_variation": 20.0,
    "secondary_parent_follow": 0.45,
    "secondary_persistence": 0.75,
    "secondary_noise_scale": 8.0,
    "secondary_noise_strength": 0.25,
    "secondary_seed": 0,
    "secondary_relax_iterations": 3,
    "secondary_repulsion_radius": 0.012,
    "secondary_repulsion_strength": 0.2,
    "secondary_primary_attraction": 0.35,
}

REPORT_LINES = []
CREATED_NODES = []


def log(msg):
    print(msg)
    REPORT_LINES.append(msg)


def note(node_path, msg):
    log("  [OK] %s  (%s)" % (node_path, msg))


# ---------------------------------------------------------------------------
# VEX snippets
# ---------------------------------------------------------------------------

VEX_DECLARE_NUCLEUS_ANCHOR_ATTRIBS = r"""
// DECLARE_NUCLEUS_ANCHOR_ATTRIBS - point mode. Gives the nucleus_sdf VDB
// anchor point neutral defaults for every OUT_NUCLEUS point attribute so
// the MERGE_INPUT_STREAMS merge does not warn about attribute mismatch.
// Same additive-hygiene pattern as Nucleolus v1's DECLARE_SDF_ANCHOR_ATTRIBS.
f@chromatin_density = 0.0;
v@nucleus_axis_x = set(1.0, 0.0, 0.0);
v@nucleus_axis_y = set(0.0, 1.0, 0.0);
v@nucleus_axis_z = set(0.0, 0.0, 1.0);
i@nucleus_surface_id = -1;
f@nucleus_available_radius_x = 0.0;
f@nucleus_available_radius_y = 0.0;
f@nucleus_available_radius_z = 0.0;
i@id = -1;
f@nucleolus_probability = 0.0;
v@nucleus_rest_local = set(0.0, 0.0, 0.0);
f@nuclear_offset = 0.0;
v@nucleus_rest = set(0.0, 0.0, 0.0);
i@nuclear_layer = -1;
f@nuclear_pore_probability = 0.0;
f@heterochromatin_probability = 0.0;
f@nuclear_pole_bias = 0.0;
f@nuclear_envelope_thickness = 0.0;
v@nucleus_center = set(0.0, 0.0, 0.0);
f@nuclear_equator_bias = 0.0;
f@nuclear_depth = 0.0;
f@euchromatin_probability = 0.0;
f@nucleus_constraint_displacement = 0.0;
v@N = set(0.0, 0.0, 1.0);
"""

VEX_DECLARE_NUCLEOLUS_ANCHOR_ATTRIBS = r"""
// DECLARE_NUCLEOLUS_ANCHOR_ATTRIBS - point mode. Same purpose as
// DECLARE_NUCLEUS_ANCHOR_ATTRIBS but for the nucleolus_sdf VDB anchor
// point against OUT_NUCLEOLUS's point attribute set.
i@nucleolus_id = -1;
f@distance_to_nuclear_envelope = 0.0;
i@nucleus_surface_id = -1;
f@nuclear_pore_probability = 0.0;
f@ribosome_assembly_probability = 0.0;
v@nucleolus_rest_local = set(0.0, 0.0, 0.0);
f@rrna_transcription_probability = 0.0;
f@nucleolus_scale = 0.0;
i@id = -1;
f@no_local_available_radius = 0.0;
f@dense_fibrillar_component_probability = 0.0;
i@nucleolus_seed_id = -1;
f@nuclear_equator_bias = 0.0;
v@N = set(0.0, 0.0, 1.0);
f@nucleus_constraint_displacement = 0.0;
v@nucleus_axis_x = set(1.0, 0.0, 0.0);
v@nucleus_axis_y = set(0.0, 1.0, 0.0);
v@nucleus_axis_z = set(0.0, 0.0, 1.0);
f@euchromatin_probability = 0.0;
i@nucleolus_surface_id = -1;
f@nuclear_depth = 0.0;
f@nucleolus_core_bias = 0.0;
f@nucleolus_probability = 0.0;
f@fibrillar_center_probability = 0.0;
f@distance_to_nuclear_envelope_norm = 0.0;
f@chromatin_density = 0.0;
f@nucleolus_surface_depth = 0.0;
f@nuclear_offset = 0.0;
v@nucleus_rest = set(0.0, 0.0, 0.0);
f@nuclear_envelope_thickness = 0.0;
f@heterochromatin_probability = 0.0;
f@nucleus_available_radius_x = 0.0;
f@nucleus_available_radius_y = 0.0;
p@nucleolus_orient = set(0.0, 0.0, 0.0, 1.0);
f@nucleus_available_radius_z = 0.0;
f@nucleolus_shell_bias = 0.0;
v@nucleus_rest_local = set(0.0, 0.0, 0.0);
v@nucleolus_rest = set(0.0, 0.0, 0.0);
i@nuclear_layer = -1;
v@no_captured_nucleus_center = set(0.0, 0.0, 0.0);
f@nuclear_pole_bias = 0.0;
v@nucleolus_center = set(0.0, 0.0, 0.0);
f@granular_component_probability = 0.0;
f@nucleolus_radius = 0.0;
v@nucleus_center = set(0.0, 0.0, 0.0);
"""

VEX_CAPTURE_INPUT_CONTRACT = r"""
// CAPTURE_INPUT_CONTRACT - detail mode, run once. input0 = merged
// nucleus envelope+SDF stream, input1 = merged nucleolus envelope+SDF
// stream. Never trusts prior reports - verifies live every cook, same
// discipline as Nucleus v1 / Nucleolus v1's own CAPTURE_INPUT_CONTRACT.

int ok = 1;

if (!hasdetailattrib(0, "nucleus_validation_passed")) {
    ok = 0; error("CAPTURE_INPUT_CONTRACT: missing nucleus_validation_passed");
} else if (detail(0, "nucleus_validation_passed", 0) != 1) {
    ok = 0; error("CAPTURE_INPUT_CONTRACT: nucleus_validation_passed != 1");
}

if (!hasdetailattrib(1, "nucleolus_validation_passed")) {
    ok = 0; error("CAPTURE_INPUT_CONTRACT: missing nucleolus_validation_passed");
} else if (detail(1, "nucleolus_validation_passed", 0) != 1) {
    ok = 0; error("CAPTURE_INPUT_CONTRACT: nucleolus_validation_passed != 1");
}

int nucleus_vdb_count = 0;
int nucleus_sdf_prim = -1;
for (int i = 0; i < nprimitives(0); i++) {
    if (primintrinsic(0, "typename", i) == "VDB") { nucleus_vdb_count += 1; nucleus_sdf_prim = i; }
}
if (nucleus_vdb_count != 1) { ok = 0; error("CAPTURE_INPUT_CONTRACT: expected exactly 1 nucleus VDB primitive, found " + itoa(nucleus_vdb_count)); }

int nucleolus_vdb_count = 0;
int nucleolus_sdf_prim = -1;
for (int i = 0; i < nprimitives(1); i++) {
    if (primintrinsic(1, "typename", i) == "VDB") { nucleolus_vdb_count += 1; nucleolus_sdf_prim = i; }
}
if (nucleolus_vdb_count != 1) { ok = 0; error("CAPTURE_INPUT_CONTRACT: expected exactly 1 nucleolus VDB primitive, found " + itoa(nucleolus_vdb_count)); }

int nucleus_active_voxels = 0;
if (nucleus_sdf_prim >= 0) {
    nucleus_active_voxels = primintrinsic(0, "activevoxelcount", nucleus_sdf_prim);
    if (nucleus_active_voxels <= 0) { ok = 0; error("CAPTURE_INPUT_CONTRACT: nucleus SDF has 0 active voxels"); }
}
int nucleolus_active_voxels = 0;
if (nucleolus_sdf_prim >= 0) {
    nucleolus_active_voxels = primintrinsic(1, "activevoxelcount", nucleolus_sdf_prim);
    if (nucleolus_active_voxels <= 0) { ok = 0; error("CAPTURE_INPUT_CONTRACT: nucleolus SDF has 0 active voxels"); }
}

vector center = hasdetailattrib(0, "nucleus_center") ? detail(0, "nucleus_center", 0) : set(0.0, 0.0, 0.0);
vector axis_x = hasdetailattrib(0, "nucleus_axis_x") ? detail(0, "nucleus_axis_x", 0) : set(1.0, 0.0, 0.0);
vector axis_y = hasdetailattrib(0, "nucleus_axis_y") ? detail(0, "nucleus_axis_y", 0) : set(0.0, 1.0, 0.0);
vector axis_z = hasdetailattrib(0, "nucleus_axis_z") ? detail(0, "nucleus_axis_z", 0) : set(0.0, 0.0, 1.0);

// True nucleus extent from the SDF's own world-space bounding box, NOT
// nucleus_available_radius_x/y/z (that is Cytoplasm's available room, a
// documented footgun in Nucleus v1 / Nucleolus v1). 1.15x safety margin
// for the same reason recorded there: AABB corners projected onto
// possibly-rotated local axes can slightly underestimate true extent.
float bbox_radius_x = 1.0; float bbox_radius_y = 1.0; float bbox_radius_z = 1.0;
if (nucleus_sdf_prim >= 0) {
    float b[] = primintrinsic(0, "bounds", nucleus_sdf_prim);
    if (len(b) == 6) {
        vector bbox_min = set(b[0], b[2], b[4]);
        vector bbox_max = set(b[1], b[3], b[5]);
        vector local_min = set(dot(bbox_min - center, axis_x), dot(bbox_min - center, axis_y), dot(bbox_min - center, axis_z));
        vector local_max = set(dot(bbox_max - center, axis_x), dot(bbox_max - center, axis_y), dot(bbox_max - center, axis_z));
        bbox_radius_x = max(abs(local_min.x), abs(local_max.x)) * 1.15;
        bbox_radius_y = max(abs(local_min.y), abs(local_max.y)) * 1.15;
        bbox_radius_z = max(abs(local_min.z), abs(local_max.z)) * 1.15;
    }
}

i@ch_input_valid = ok;
i@ch_nucleus_vdb_count = nucleus_vdb_count;
i@ch_nucleolus_vdb_count = nucleolus_vdb_count;
i@ch_nucleus_sdf_active_voxel_count = nucleus_active_voxels;
i@ch_nucleolus_sdf_active_voxel_count = nucleolus_active_voxels;
v@ch_captured_nucleus_center = center;
v@ch_captured_nucleus_axis_x = axis_x;
v@ch_captured_nucleus_axis_y = axis_y;
v@ch_captured_nucleus_axis_z = axis_z;
f@ch_captured_bbox_radius_x = bbox_radius_x;
f@ch_captured_bbox_radius_y = bbox_radius_y;
f@ch_captured_bbox_radius_z = bbox_radius_z;
"""

VEX_GENERATE_NUCLEAR_INTERIOR_POINTS = r"""
// GENERATE_NUCLEAR_INTERIOR_POINTS - detail mode, run once. Builds
// deterministic candidate points strictly inside nucleus_sdf, outside the
// nuclear-envelope clearance band, and outside nucleolus_sdf + its own
// clearance band. Same hashing/candidate-loop technique validated in
// Nucleolus v1's GENERATE_NUCLEUS_INTERIOR_CANDIDATES, extended with a
// second SDF rejection test. input0 = CAPTURE_INPUT_CONTRACT detail attribs
// + nucleus_sdf (from input1) + nucleolus_sdf (from input2) all reachable
// via volumesample against their own input index.

string np = "CH_NP_PLACEHOLDER";
int mode = chi(np + "/chromatin_sampling_mode");
int requested_count = chi(np + "/chromatin_interior_point_count");
int seed = chi(np + "/chromatin_sampling_seed");
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");

if (mode == 2) {
    warning("GENERATE_NUCLEAR_INTERIOR_POINTS: mode 2 (Reserved Adaptive) not implemented in v1 - falling back to Mode 0 (Deterministic Volume Scatter).");
    mode = 0;
}

vector center = v@ch_captured_nucleus_center;
vector axis_x = v@ch_captured_nucleus_axis_x;
vector axis_y = v@ch_captured_nucleus_axis_y;
vector axis_z = v@ch_captured_nucleus_axis_z;
float radius_x = f@ch_captured_bbox_radius_x;
float radius_y = f@ch_captured_bbox_radius_y;
float radius_z = f@ch_captured_bbox_radius_z;

int original_prim_count = nprimitives(0);
int generated_count = 0;
int rejected_nucleus_count = 0;
int rejected_nucleolus_count = 0;

if (mode == 0) {
    int max_attempts = max(requested_count * 20, 1000);
    for (int i = 0; i < max_attempts; i++) {
        if (generated_count >= requested_count) { break; }

        int base = i * 2654435761 + seed * 40503;
        float rx = random(base + 1) * 2.0 - 1.0;
        float ry = random(base + 7919) * 2.0 - 1.0;
        float rz = random(base + 104729) * 2.0 - 1.0;

        vector local_pos = set(rx * radius_x, ry * radius_y, rz * radius_z);
        vector world_pos = center + axis_x * local_pos.x + axis_y * local_pos.y + axis_z * local_pos.z;

        float nuc_sdf = volumesample(1, "nucleus_sdf", world_pos);
        if (nuc_sdf >= 0.0 || abs(nuc_sdf) < nuclear_clearance) { rejected_nucleus_count += 1; continue; }

        float nol_sdf = volumesample(2, "nucleolus_sdf", world_pos);
        if (nol_sdf <= 0.0 || nol_sdf < nucleolus_clearance) { rejected_nucleolus_count += 1; continue; }

        int newpt = addpoint(0, world_pos);
        setpointattrib(0, "id", newpt, i, "set");
        setpointattrib(0, "chromatin_point_id", newpt, generated_count, "set");
        generated_count += 1;
    }
} else if (mode == 1) {
    vector res = volumeres(1, "nucleus_sdf");
    int rx_dim = (int)res.x; int ry_dim = (int)res.y; int rz_dim = (int)res.z;
    int total_voxels = rx_dim * ry_dim * rz_dim;
    // stride chosen so the voxel-center sweep yields roughly requested_count
    // samples before clearance rejection - bounded, deterministic.
    float ratio = (float)total_voxels / (float)max(requested_count, 1);
    int stride = max((int)pow(max(ratio, 1.0), 1.0 / 3.0), 1);
    int idcounter = 0;
    for (int ix = 0; ix < rx_dim; ix += stride) {
        for (int iy = 0; iy < ry_dim; iy += stride) {
            for (int iz = 0; iz < rz_dim; iz += stride) {
                if (generated_count >= requested_count) { break; }
                vector ivec = set(ix, iy, iz);
                vector world_pos = volumeindextopos(1, "nucleus_sdf", ivec);

                float nuc_sdf = volumesample(1, "nucleus_sdf", world_pos);
                if (nuc_sdf >= 0.0 || abs(nuc_sdf) < nuclear_clearance) { rejected_nucleus_count += 1; idcounter += 1; continue; }
                float nol_sdf = volumesample(2, "nucleolus_sdf", world_pos);
                if (nol_sdf <= 0.0 || nol_sdf < nucleolus_clearance) { rejected_nucleolus_count += 1; idcounter += 1; continue; }

                int newpt = addpoint(0, world_pos);
                setpointattrib(0, "id", newpt, idcounter, "set");
                setpointattrib(0, "chromatin_point_id", newpt, generated_count, "set");
                generated_count += 1;
                idcounter += 1;
            }
        }
    }
}

// strip the original CAPTURE_INPUT_CONTRACT anchor point/prim now that
// sampling is done - primitive-mode removeprim(...,1) avoids Cytoplasm
// v1's orphaned-degenerate-primitive defect from point-mode removepoint().
for (int p = original_prim_count - 1; p >= 0; p--) {
    removeprim(0, p, 1);
}

i@ch_interior_generated_count = generated_count;
i@ch_interior_rejected_nucleus_count = rejected_nucleus_count;
i@ch_interior_rejected_nucleolus_count = rejected_nucleolus_count;
i@ch_interior_sampling_mode_resolved = mode;
"""

VEX_SAMPLE_CHROMATIN_FIELDS = r"""
// SAMPLE_CHROMATIN_FIELDS - point mode. input0 = interior candidates,
// input1 = nucleus envelope ONLY (OBJECT_MERGE_NUCLEUS, no SDF anchor
// point, so nearpoint() prior lookup never picks up the anchor's neutral
// 0.0 defaults), input2 = nucleus_sdf alone (volumesample), input3 =
// nucleolus_sdf alone (volumesample). Builds per-point:
//   distance_to_nuclear_envelope, distance_to_nucleolus,
//   normalized_nuclear_depth, radial_direction, nuclear_gradient,
//   chromatin_density, heterochromatin_probability, euchromatin_probability,
//   lamina_association_probability, nucleolus_association_probability,
//   territory_boundary_bias.
// All coherent (noise()-modulated), no per-point rand() speckle, per spec
// section 7.

vector center = v@ch_captured_nucleus_center;

// --- distances -----------------------------------------------------------
float nuc_sdf = volumesample(2, "nucleus_sdf", @P);
float dist_to_envelope = abs(nuc_sdf);
f@distance_to_nuclear_envelope = dist_to_envelope;

float nol_sdf = volumesample(3, "nucleolus_sdf", @P);
f@distance_to_nucleolus = max(nol_sdf, 0.0);

vector nuc_grad = volumegradient(2, "nucleus_sdf", @P);
float grad_len = length(nuc_grad);
v@nuclear_gradient = (grad_len > 1e-8) ? nuc_grad / grad_len : set(0.0, 0.0, 1.0);
v@radial_direction = (grad_len > 1e-8) ? (nuc_grad / grad_len) : normalize(@P - center + set(1e-6, 0.0, 0.0));

// normalized depth: 0 at envelope, 1 at deepest interior point relative to
// this candidate's own distance-to-center - bounded blend, not a raw ratio
// (raw dist/(dist+dist_to_center) already used upstream for nucleolus
// placement; reuse the same normalized form here for consistency).
float dist_to_center = length(@P - center);
float eps = 1e-6;
f@normalized_nuclear_depth = clamp(dist_to_envelope / max(dist_to_envelope + dist_to_center, eps), 0.0, 1.0);

// --- inherited prior from Nucleus v1 / Nucleolus v1 seed fields ----------
int nearest = nearpoint(1, @P);
float prior_density = (nearest >= 0) ? point(1, "chromatin_density", nearest) : 0.5;
float prior_hetero = (nearest >= 0) ? point(1, "heterochromatin_probability", nearest) : 0.5;
float prior_eu = (nearest >= 0) ? point(1, "euchromatin_probability", nearest) : 0.5;

// --- coherent modulation (deterministic noise, no per-point rand) --------
float n = noise(@P * 6.0 + set(11.3, 4.7, 8.1));
float depth = f@normalized_nuclear_depth;

// lamina association: strong near envelope, falls off with depth.
float lamina = clamp(fit(depth, 0.0, 0.25, 1.0, 0.0), 0.0, 1.0);
f@lamina_association_probability = clamp(lamina * (0.75 + 0.25 * n), 0.0, 1.0);

// nucleolus association: strong just outside the nucleolus exclusion zone,
// falling off with distance beyond it.
string np = "CH_NP_PLACEHOLDER";
float nol_dist = f@distance_to_nucleolus;
float nol_clearance = chf(np + "/chromatin_nucleolus_clearance");
float nol_assoc = clamp(fit(nol_dist, nol_clearance, nol_clearance * 6.0, 1.0, 0.0), 0.0, 1.0);
f@nucleolus_association_probability = clamp(nol_assoc * (0.75 + 0.25 * n), 0.0, 1.0);

// heterochromatin: enriched near envelope and near nucleolus-adjacent
// regions; euchromatin: enriched deep interior, away from both.
float hetero = clamp(0.5 * lamina + 0.5 * nol_assoc, 0.0, 1.0);
hetero = clamp(hetero * 0.6 + prior_hetero * 0.4 + (n - 0.5) * 0.15, 0.0, 1.0);
float eu = clamp(depth * (1.0 - 0.4 * nol_assoc), 0.0, 1.0);
eu = clamp(eu * 0.6 + prior_eu * 0.4 + (0.5 - n) * 0.15, 0.0, 1.0);

// renormalize so hetero+eu never both saturate at 1 (transitional middle).
float total = hetero + eu;
if (total > 1.0) { hetero /= total; eu /= total; }

f@heterochromatin_probability = clamp(hetero, 0.0, 1.0);
f@euchromatin_probability = clamp(eu, 0.0, 1.0);
f@chromatin_density = clamp((hetero * 0.7 + (1.0 - eu) * 0.3) * 0.6 + prior_density * 0.4, 0.0, 1.0);

// territory_boundary_bias: placeholder coherent field (low-frequency noise)
// consumed later by ASSIGN_CHROMOSOME_TERRITORIES for soft boundary bias -
// deliberately independent of hetero/eu so it does not correlate territory
// shape with chromatin class.
f@territory_boundary_bias = clamp(noise(@P * 2.0 + set(91.0, 17.0, 53.0)), 0.0, 1.0);
"""

VEX_GENERATE_TERRITORY_SEEDS = r"""
// GENERATE_TERRITORY_SEEDS - detail mode, run once. input0 = the 50,000
// validated interior candidates (SAMPLE_CHROMATIN_FIELDS output - NOT
// consumed/mutated there; this node reads it fresh), input1 = OPTIONAL
// artist seed point cloud (Mode 2 contract: each point's P is one artist
// territory seed; if unconnected/empty, falls back to Mode 0 with a
// warning - deliberately not 128 vector parameters, per spec), input2 =
// nucleus_sdf alone, input3 = nucleolus_sdf alone (both for seed
// containment validation - Mode 0/1 seeds are literal copies of already
// -filtered candidates and are safe by construction, but Mode 2 artist
// positions are not, so every seed is defensively re-validated here
// regardless of mode).
//
// Same deterministic-tie-break-by-id, used[]-array greedy selection
// pattern validated in Nucleolus v1's SELECT_NUCLEOLUS_SEEDS.

string np = "CH_NP_PLACEHOLDER";
int mode = chi(np + "/chromatin_territory_seed_mode");
int requested_count = chi(np + "/chromatin_territory_count");
float density_power = chf(np + "/territory_density_power");
float depth_power = chf(np + "/territory_depth_power");
float spacing_power = chf(np + "/territory_spacing_power");
float min_spacing = chf(np + "/territory_min_spacing");
float boundary_influence = chf(np + "/territory_boundary_influence");
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");

int npts = npoints(0);
vector radii = set(f@ch_captured_bbox_radius_x, f@ch_captured_bbox_radius_y, f@ch_captured_bbox_radius_z);
float diag = max(length(radii) * 2.0, 1e-6);

float base_scores[];
float peak_scores[];
for (int i = 0; i < npts; i++) {
    float dens = clamp(point(0, "chromatin_density", i), 0.0, 1.0);
    float depth = clamp(point(0, "normalized_nuclear_depth", i), 0.0, 1.0);
    float hetero = clamp(point(0, "heterochromatin_probability", i), 0.0, 1.0);
    float eu = clamp(point(0, "euchromatin_probability", i), 0.0, 1.0);
    push(base_scores, pow(dens, density_power) * pow(depth, depth_power));
    push(peak_scores, (dens + clamp(abs(hetero - eu), 0.0, 1.0) + depth) / 3.0);
}

vector selected_pos[];
int selected_src_idx[];
float selected_score[];
int fallback_count = 0;
int artist_npts = npoints(1);

// AUDIT NOTE: Mode 2 is RESERVED / UNSUPPORTED in v1 - it has no stable
// public input contract (input 1 is not a promoted/documented SOP input,
// just an internal wire point). This fallback exists purely as a safe
// default when someone selects the menu item; it is not a finished
// production path. See the parameter's menu label.
if (mode == 2 && artist_npts <= 0) {
    warning("GENERATE_TERRITORY_SEEDS: mode 2 (Artist Seeds, Reserved/Unsupported) requested but input 1 has no points connected - falling back to Mode 0 (Weighted Farthest Point).");
    mode = 0;
}

if (mode == 2) {
    int use_count = min(artist_npts, requested_count);
    for (int k = 0; k < use_count; k++) {
        vector apos = point(1, "P", k);
        int nearest = nearpoint(0, apos);
        push(selected_pos, apos);
        push(selected_src_idx, nearest);
        push(selected_score, (nearest >= 0) ? base_scores[nearest] : 0.0);
    }
} else if (mode == 1) {
    // Probability Peaks: static ranking (chromatin_density + hetero/eu
    // differentiation + normalized depth), greedy spacing-filtered pick,
    // no re-scoring against already-selected seeds (that dynamic behavior
    // is Mode 0's job).
    int used[];
    for (int i = 0; i < npts; i++) { push(used, 0); }
    for (int k = 0; k < requested_count; k++) {
        float best_score = -1.0;
        int best_idx = -1;
        for (int i = 0; i < npts; i++) {
            if (used[i]) { continue; }
            int too_close = 0;
            vector p = point(0, "P", i);
            for (int s = 0; s < len(selected_pos); s++) {
                if (distance(p, selected_pos[s]) < min_spacing) { too_close = 1; break; }
            }
            if (too_close) { continue; }
            int cur_id = point(0, "chromatin_point_id", i);
            int is_tie = 0;
            if (best_idx >= 0) {
                int best_id_val = point(0, "chromatin_point_id", best_idx);
                is_tie = (peak_scores[i] == best_score) && (cur_id < best_id_val);
            }
            if (peak_scores[i] > best_score || is_tie) { best_score = peak_scores[i]; best_idx = i; }
        }
        if (best_idx < 0) { break; }
        used[best_idx] = 1;
        vector best_p = point(0, "P", best_idx);
        push(selected_pos, best_p);
        push(selected_src_idx, best_idx);
        push(selected_score, best_score);
    }
} else {
    // Mode 0 (default): Weighted Farthest Point.
    int used[];
    for (int i = 0; i < npts; i++) { push(used, 0); }
    for (int k = 0; k < requested_count; k++) {
        float best_final = -1.0;
        int best_idx = -1;
        for (int i = 0; i < npts; i++) {
            if (used[i]) { continue; }
            vector p = point(0, "P", i);
            float final_score = base_scores[i];
            if (len(selected_pos) > 0) {
                float min_dist_to_existing = 1e18;
                for (int s = 0; s < len(selected_pos); s++) {
                    float d = distance(p, selected_pos[s]);
                    if (d < min_dist_to_existing) { min_dist_to_existing = d; }
                }
                if (min_dist_to_existing < min_spacing) { continue; }
                float norm_dist = clamp(min_dist_to_existing / diag, 0.0, 1.0);
                final_score = base_scores[i] * pow(norm_dist, spacing_power);
            }
            float bbias = clamp(point(0, "territory_boundary_bias", i), 0.0, 1.0);
            final_score *= lerp(1.0, 1.0 - bbias, boundary_influence);

            int cur_id2 = point(0, "chromatin_point_id", i);
            int is_tie = 0;
            if (best_idx >= 0) {
                int best_id_val2 = point(0, "chromatin_point_id", best_idx);
                is_tie = (final_score == best_final) && (cur_id2 < best_id_val2);
            }
            if (final_score > best_final || is_tie) { best_final = final_score; best_idx = i; }
        }
        if (best_idx < 0) { break; }
        used[best_idx] = 1;
        vector best_p2 = point(0, "P", best_idx);
        push(selected_pos, best_p2);
        push(selected_src_idx, best_idx);
        push(selected_score, best_final);
    }
}

int resolved_count = len(selected_pos);
if (resolved_count < requested_count) {
    warning("GENERATE_TERRITORY_SEEDS: resolved_count " + itoa(resolved_count) + " < requested_count " + itoa(requested_count) + " - insufficient valid spacing available in this nucleus/parameter combination.");
}

float radius_estimates[];
for (int a = 0; a < resolved_count; a++) {
    float min_d = diag;
    for (int b = 0; b < resolved_count; b++) {
        if (a == b) { continue; }
        float d = distance(selected_pos[a], selected_pos[b]);
        if (d < min_d) { min_d = d; }
    }
    push(radius_estimates, clamp(min_d * 0.5, min_spacing * 0.5, diag * 0.5));
}

// Defensive containment re-validation for EVERY seed regardless of mode
// (cheap at <=128 seeds; the only mode that can actually fail this is
// Mode 2). Invalid seeds snap to their backing candidate position - or, if
// none exists (artist point too far from any interior candidate), snap
// to the nucleus center as the last-resort deterministic safe point.
vector fallback_center = v@ch_captured_nucleus_center;
int invalid_count = 0;
for (int k = 0; k < resolved_count; k++) {
    vector p = selected_pos[k];
    int bad = 0;
    if (!isfinite(length(p))) { bad = 1; }
    float nuc_sdf = volumesample(2, "nucleus_sdf", p);
    if (nuc_sdf >= 0.0 || abs(nuc_sdf) < nuclear_clearance) { bad = 1; }
    float nol_sdf = volumesample(3, "nucleolus_sdf", p);
    if (nol_sdf <= 0.0 || nol_sdf < nucleolus_clearance) { bad = 1; }

    if (bad) {
        invalid_count += 1;
        fallback_count += 1;
        int src = selected_src_idx[k];
        selected_pos[k] = (src >= 0) ? point(0, "P", src) : fallback_center;
    }
}

// diagnostics computed from the in-memory arrays (unaffected by the point
// add/remove below).
int seed_id_arr[];
for (int k = 0; k < resolved_count; k++) {
    int src = selected_src_idx[k];
    int sid = (src >= 0) ? point(0, "chromatin_point_id", src) : (100000 + k);
    push(seed_id_arr, sid);
}
int dup_count = 0;
for (int a = 0; a < resolved_count; a++) {
    for (int b = a + 1; b < resolved_count; b++) {
        if (seed_id_arr[a] == seed_id_arr[b]) { dup_count += 1; }
    }
}

float spacing_min = 1e18; float spacing_max = 0.0; float spacing_sum = 0.0; int spacing_samples = 0;
for (int a = 0; a < resolved_count; a++) {
    for (int b = a + 1; b < resolved_count; b++) {
        float d = distance(selected_pos[a], selected_pos[b]);
        spacing_min = min(spacing_min, d);
        spacing_max = max(spacing_max, d);
        spacing_sum += d;
        spacing_samples += 1;
    }
}
float spacing_mean = (spacing_samples > 0) ? spacing_sum / spacing_samples : 0.0;
if (spacing_samples == 0) { spacing_min = 0.0; spacing_max = 0.0; }

for (int k = 0; k < resolved_count; k++) {
    int newpt = addpoint(0, selected_pos[k]);
    setpointattrib(0, "territory_id", newpt, k, "set");
    setpointattrib(0, "territory_seed_id", newpt, seed_id_arr[k], "set");
    setpointattrib(0, "territory_center", newpt, selected_pos[k], "set");
    setpointattrib(0, "territory_seed_score", newpt, selected_score[k], "set");
    setpointattrib(0, "territory_radius_estimate", newpt, radius_estimates[k], "set");
    int src = selected_src_idx[k];
    float td = (src >= 0) ? point(0, "chromatin_density", src) : 0.5;
    float th = (src >= 0) ? point(0, "heterochromatin_probability", src) : 0.5;
    float te = (src >= 0) ? point(0, "euchromatin_probability", src) : 0.5;
    setpointattrib(0, "territory_chromatin_density", newpt, td, "set");
    setpointattrib(0, "territory_heterochromatin_probability", newpt, th, "set");
    setpointattrib(0, "territory_euchromatin_probability", newpt, te, "set");
}

int original_point_count = npts;
for (int p = original_point_count - 1; p >= 0; p--) {
    removepoint(0, p, 1);
}

i@ch_territory_requested_count = requested_count;
i@ch_territory_resolved_count = resolved_count;
i@ch_territory_seed_duplicate_count = dup_count;
i@ch_territory_seed_invalid_count = invalid_count;
i@ch_territory_seed_fallback_count = fallback_count;
i@ch_territory_seed_mode_resolved = mode;
f@ch_territory_seed_spacing_min = spacing_min;
f@ch_territory_seed_spacing_max = spacing_max;
f@ch_territory_seed_spacing_mean = spacing_mean;
"""

VEX_ASSIGN_CHROMOSOME_TERRITORIES = r"""
// ASSIGN_CHROMOSOME_TERRITORIES - point mode, one execution per interior
// candidate. input0 = the 50,000 interior candidates (fresh from
// SAMPLE_CHROMATIN_FIELDS, still carrying ch_captured_* detail attribs),
// input1 = GENERATE_TERRITORY_SEEDS output (resolved_count seed points).
// O(points x territories) - acceptable for v1 per spec (50000 x 128 =
// 6.4M worst case), no spatial acceleration needed; profiled separately.

string np = "CH_NP_PLACEHOLDER";
float anisotropy = chf(np + "/territory_anisotropy");
float boundary_influence = chf(np + "/territory_boundary_influence");

vector axis_x = v@ch_captured_nucleus_axis_x;
vector axis_y = v@ch_captured_nucleus_axis_y;
vector axis_z = v@ch_captured_nucleus_axis_z;
vector bbox_r = set(f@ch_captured_bbox_radius_x, f@ch_captured_bbox_radius_y, f@ch_captured_bbox_radius_z);
float mean_r = max((bbox_r.x + bbox_r.y + bbox_r.z) / 3.0, 1e-6);
vector aniso_scale = set(mean_r / max(bbox_r.x, 1e-6), mean_r / max(bbox_r.y, 1e-6), mean_r / max(bbox_r.z, 1e-6));
vector blended_scale = lerp(set(1.0, 1.0, 1.0), aniso_scale, anisotropy);

float bbias = clamp(f@territory_boundary_bias, 0.0, 1.0);
float boundary_mult = lerp(1.0, 1.0 + bbias, boundary_influence);

int nseeds = npoints(1);
int best_id = -1;
float best_weighted = 1e18;
float best_raw = 0.0;
int second_best_id = -1;
float second_best_weighted = 1e18;

for (int s = 0; s < nseeds; s++) {
    vector center = point(1, "territory_center", s);
    int tid = point(1, "territory_id", s);
    vector delta = @P - center;

    float iso_dist = length(delta);
    vector local_delta = set(dot(delta, axis_x), dot(delta, axis_y), dot(delta, axis_z));
    float aniso_dist = length(local_delta * blended_scale);
    float dist = lerp(iso_dist, aniso_dist, anisotropy);
    float weighted = dist * boundary_mult;

    if (weighted < best_weighted) {
        second_best_weighted = best_weighted; second_best_id = best_id;
        best_weighted = weighted; best_id = tid; best_raw = dist;
    } else if (weighted < second_best_weighted) {
        second_best_weighted = weighted; second_best_id = tid;
    }
}

i@territory_id = best_id;
f@territory_distance = best_raw;

// normalized distance: 0 at own territory center, 1 at the approximate
// bisector toward the second-nearest territory - a local, bounded proxy
// for "distance to inferred territory boundary" without a full Voronoi
// build (deferred to the skeleton/fiber stages which only need soft bias,
// not an exact boundary surface).
float boundary_dist = (second_best_id >= 0) ? (best_weighted + second_best_weighted) * 0.5 : max(best_raw, 1e-6);
boundary_dist = max(boundary_dist, 1e-6);
float norm_dist = clamp(best_raw / boundary_dist, 0.0, 1.0);
f@territory_normalized_distance = norm_dist;
f@territory_core_bias = clamp(1.0 - norm_dist, 0.0, 1.0);
f@territory_shell_bias = clamp(norm_dist, 0.0, 1.0);
"""

VEX_COMPUTE_TERRITORY_POPULATION_BALANCE = r"""
// COMPUTE_TERRITORY_POPULATION_BALANCE - detail mode, run once. input0 =
// ASSIGN_CHROMOSOME_TERRITORIES output (50,000 assigned candidates),
// input1 = GENERATE_TERRITORY_SEEDS output (authoritative territory_id
// list, so genuinely EMPTY territories - zero assigned points - are
// still detected even though they have no matching candidate at all).
// Passes input0 through unchanged (population diagnostics only).

int nseeds = npoints(1);
int npts = npoints(0);

int seed_tids[];
int seed_counts[];
for (int s = 0; s < nseeds; s++) {
    int stid = point(1, "territory_id", s);
    push(seed_tids, stid);
    push(seed_counts, 0);
}

for (int i = 0; i < npts; i++) {
    int tid = point(0, "territory_id", i);
    int idx = find(seed_tids, tid);
    if (idx >= 0) { seed_counts[idx] += 1; }
}

int pop_min = 999999999; int pop_max = 0; float pop_sum = 0.0;
int empty_count = 0;
for (int s = 0; s < nseeds; s++) {
    int c = seed_counts[s];
    pop_min = min(pop_min, c);
    pop_max = max(pop_max, c);
    pop_sum += c;
    if (c == 0) { empty_count += 1; }
}
float pop_mean = (nseeds > 0) ? pop_sum / nseeds : 0.0;
if (nseeds == 0) { pop_min = 0; }

float variance_sum = 0.0;
int underpop_count = 0;
for (int s = 0; s < nseeds; s++) {
    float d = (float)seed_counts[s] - pop_mean;
    variance_sum += d * d;
    if (pop_mean > 0.0 && (float)seed_counts[s] < 0.1 * pop_mean) { underpop_count += 1; }
}
float pop_stddev = (nseeds > 0) ? sqrt(variance_sum / nseeds) : 0.0;
float pop_cv = (pop_mean > 1e-6) ? pop_stddev / pop_mean : 0.0;

if (empty_count > 0) {
    error("COMPUTE_TERRITORY_POPULATION_BALANCE: " + itoa(empty_count) + " territories have ZERO assigned points.");
}
if (underpop_count > 0) {
    warning("COMPUTE_TERRITORY_POPULATION_BALANCE: " + itoa(underpop_count) + " territories are underpopulated (< 10% of mean population).");
}

i@ch_territory_population_min = pop_min;
i@ch_territory_population_max = pop_max;
f@ch_territory_population_mean = pop_mean;
f@ch_territory_population_cv = pop_cv;
i@ch_empty_territory_count = empty_count;
i@ch_underpopulated_territory_count = underpop_count;
"""

VEX_BUILD_TERRITORY_SKELETONS = r"""
// BUILD_TERRITORY_SKELETONS - detail mode, run once. input0 = the 50,000
// territory-assigned interior candidates (ASSIGN_CHROMOSOME_TERRITORIES
// output), input1 = GENERATE_TERRITORY_SEEDS output (territory_id list),
// input2 = nucleus_sdf alone, input3 = nucleolus_sdf alone.
//
// Per territory: farthest-point-select a handful of skeleton nodes from
// that territory's OWN assigned points (O(K^2 x M_t) per territory,
// summed to O(K^2 x N) across all territories - INDEPENDENT of territory
// count, unlike GENERATE_TERRITORY_SEEDS's confirmed O(T^2 x N) hotspot -
// deliberately avoided here per the performance note carried into this
// phase), build a k-nearest candidate edge set restricted to that
// territory's own selected nodes (O(K^2), trivial), then a deterministic
// Kruskal spanning tree + bounded component-merge fallback + optional
// loop edges. Per-territory membership itself is a single O(N) scan per
// territory (O(T x N) total) - the same "acceptable for v1" class
// explicitly endorsed for ASSIGN_CHROMOSOME_TERRITORIES, not the flagged
// O(points x territories^2) pattern.
//
// Loops use the same deterministic per-index hash convention as the rest
// of this module (int base = a*C1 + b*C2 + seed*C3; random(base+1)) - no
// per-edge rand().

string np = "CH_NP_PLACEHOLDER";
int requested_nodes = chi(np + "/territory_skeleton_nodes");
int neighbor_count = chi(np + "/territory_skeleton_neighbor_count");
float loop_prob = chf(np + "/territory_skeleton_loop_probability");
float max_edge_len = chf(np + "/territory_skeleton_max_edge_length");
int skel_seed = chi(np + "/territory_skeleton_seed");
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");

int ntpts = npoints(0);
int nterr = npoints(1);

int node_id_counter = 0;
int edge_id_counter = 0;
int total_edge_count = 0;
int total_resolved_nodes = 0;
int total_isolated_nodes = 0;
int total_invalid_edges = 0;
int total_nucleus_violations = 0;
int total_nucleolus_violations = 0;
int total_component_count = 0;
int total_dropped_orphans = 0;
int skeleton_hard_fail = 0;

float edge_length_min = 1e18;
float edge_length_max = 0.0;
float edge_length_sum = 0.0;

for (int t = 0; t < nterr; t++) {
    int tid = point(1, "territory_id", t);

    int member_idx[];
    for (int i = 0; i < ntpts; i++) {
        if (point(0, "territory_id", i) == tid) { push(member_idx, i); }
    }
    int M = len(member_idx);

    if (M < 2) {
        skeleton_hard_fail = 1;
        error("BUILD_TERRITORY_SKELETONS: territory " + itoa(tid) + " has fewer than 2 candidate points (" + itoa(M) + ") - cannot build a skeleton graph.");
        continue;
    }

    int want = min(requested_nodes, M);

    // --- A. skeleton node selection: farthest-point, first = highest core_bias ---
    int first_local = 0;
    float best_bias = -1.0;
    for (int m = 0; m < M; m++) {
        int gi = member_idx[m];
        float bias = point(0, "territory_core_bias", gi);
        int cid = point(0, "chromatin_point_id", gi);
        int is_tie = 0;
        if (bias == best_bias) {
            int first_cid = point(0, "chromatin_point_id", member_idx[first_local]);
            is_tie = cid < first_cid;
        }
        if (bias > best_bias || is_tie) { best_bias = bias; first_local = m; }
    }

    int selected_local[];
    push(selected_local, first_local);
    int used_local[];
    for (int m = 0; m < M; m++) { push(used_local, 0); }
    used_local[first_local] = 1;

    for (int k = 1; k < want; k++) {
        float best_d = -1.0;
        int best_local = -1;
        for (int m = 0; m < M; m++) {
            if (used_local[m]) { continue; }
            vector p = point(0, "P", member_idx[m]);
            float min_d = 1e18;
            for (int s = 0; s < len(selected_local); s++) {
                vector sp = point(0, "P", member_idx[selected_local[s]]);
                float d = distance(p, sp);
                if (d < min_d) { min_d = d; }
            }
            int cur_cid = point(0, "chromatin_point_id", member_idx[m]);
            int is_tie2 = 0;
            if (min_d == best_d && best_local >= 0) {
                int best_cid = point(0, "chromatin_point_id", member_idx[best_local]);
                is_tie2 = cur_cid < best_cid;
            }
            if (min_d > best_d || is_tie2) { best_d = min_d; best_local = m; }
        }
        if (best_local < 0) { break; }
        push(selected_local, best_local);
        used_local[best_local] = 1;
    }

    int resolved = len(selected_local);

    // --- B. candidate edges: k-nearest among selected nodes only ---
    int edge_a[]; int edge_b[]; float edge_d[];
    for (int a = 0; a < resolved; a++) {
        float dists[]; int idxs[];
        for (int b = 0; b < resolved; b++) {
            if (a == b) { continue; }
            vector pa0 = point(0, "P", member_idx[selected_local[a]]);
            vector pb0 = point(0, "P", member_idx[selected_local[b]]);
            push(dists, distance(pa0, pb0));
            push(idxs, b);
        }
        int kcount = min(neighbor_count, len(idxs));
        for (int s = 0; s < kcount; s++) {
            int best_j = s;
            for (int j = s + 1; j < len(dists); j++) {
                if (dists[j] < dists[best_j]) { best_j = j; }
            }
            float td = dists[s]; dists[s] = dists[best_j]; dists[best_j] = td;
            int ti = idxs[s]; idxs[s] = idxs[best_j]; idxs[best_j] = ti;
            int b2 = idxs[s];
            int lo = min(a, b2); int hi = max(a, b2);
            push(edge_a, lo); push(edge_b, hi); push(edge_d, dists[s]);
        }
    }

    int uniq_a[]; int uniq_b[]; float uniq_d[];
    for (int e = 0; e < len(edge_a); e++) {
        int dup = 0;
        for (int u = 0; u < len(uniq_a); u++) {
            if (uniq_a[u] == edge_a[e] && uniq_b[u] == edge_b[e]) { dup = 1; break; }
        }
        if (!dup) { push(uniq_a, edge_a[e]); push(uniq_b, edge_b[e]); push(uniq_d, edge_d[e]); }
    }
    int ne = len(uniq_a);

    // --- C. connectivity: deterministic Kruskal (short edges first, then
    // longer candidates, then a bounded global fallback for anything the
    // k-NN candidate set still missed) ---
    int parent[];
    for (int i = 0; i < resolved; i++) { push(parent, i); }

    int order[];
    for (int i = 0; i < ne; i++) { push(order, i); }
    for (int i = 0; i < ne; i++) {
        int min_idx = i;
        for (int j = i + 1; j < ne; j++) {
            if (uniq_d[order[j]] < uniq_d[order[min_idx]]) { min_idx = j; }
        }
        int tmp = order[i]; order[i] = order[min_idx]; order[min_idx] = tmp;
    }

    int tree_a[]; int tree_b[]; float tree_d[];
    for (int oi = 0; oi < ne; oi++) {
        int e = order[oi];
        if (uniq_d[e] > max_edge_len) { continue; }
        int ra = uniq_a[e]; while (parent[ra] != ra) { ra = parent[ra]; }
        int rb = uniq_b[e]; while (parent[rb] != rb) { rb = parent[rb]; }
        if (ra != rb) { parent[ra] = rb; push(tree_a, uniq_a[e]); push(tree_b, uniq_b[e]); push(tree_d, uniq_d[e]); }
    }
    for (int oi = 0; oi < ne; oi++) {
        int e = order[oi];
        if (uniq_d[e] <= max_edge_len) { continue; }
        int ra = uniq_a[e]; while (parent[ra] != ra) { ra = parent[ra]; }
        int rb = uniq_b[e]; while (parent[rb] != rb) { rb = parent[rb]; }
        if (ra != rb) {
            parent[ra] = rb; push(tree_a, uniq_a[e]); push(tree_b, uniq_b[e]); push(tree_d, uniq_d[e]);
            warning("BUILD_TERRITORY_SKELETONS: territory " + itoa(tid) + " used a k-NN candidate edge longer than territory_skeleton_max_edge_length to maintain connectivity.");
        }
    }

    int guard = 0;
    while (guard < resolved) {
        int roots[];
        for (int i = 0; i < resolved; i++) {
            int r = i; while (parent[r] != r) { r = parent[r]; }
            push(roots, r);
        }
        int distinct[];
        for (int i = 0; i < resolved; i++) {
            if (find(distinct, roots[i]) < 0) { push(distinct, roots[i]); }
        }
        if (len(distinct) <= 1) { break; }

        float best_d2 = 1e18; int best_a2 = -1; int best_b2 = -1;
        for (int a = 0; a < resolved; a++) {
            for (int b = a + 1; b < resolved; b++) {
                if (roots[a] == roots[b]) { continue; }
                vector pa2 = point(0, "P", member_idx[selected_local[a]]);
                vector pb2 = point(0, "P", member_idx[selected_local[b]]);
                float d = distance(pa2, pb2);
                if (d < best_d2) { best_d2 = d; best_a2 = a; best_b2 = b; }
            }
        }
        if (best_a2 < 0) { break; }
        int ra2 = best_a2; while (parent[ra2] != ra2) { ra2 = parent[ra2]; }
        int rb2 = best_b2; while (parent[rb2] != rb2) { rb2 = parent[rb2]; }
        parent[ra2] = rb2;
        push(tree_a, best_a2); push(tree_b, best_b2); push(tree_d, best_d2);
        warning("BUILD_TERRITORY_SKELETONS: territory " + itoa(tid) + " needed a global (non k-NN) fallback edge to stay connected - k-NN candidate graph alone was insufficient.");
        guard += 1;
    }

    // --- D. loops: deterministic hash-based selection from leftover candidates ---
    for (int e = 0; e < ne; e++) {
        if (uniq_d[e] > max_edge_len) { continue; }
        int in_tree = 0;
        for (int te = 0; te < len(tree_a); te++) {
            if (tree_a[te] == uniq_a[e] && tree_b[te] == uniq_b[e]) { in_tree = 1; break; }
        }
        if (in_tree) { continue; }
        int hbase = tid * 92821 + uniq_a[e] * 2654435761 + uniq_b[e] * 40503 + skel_seed * 15485863;
        float hval = random(hbase + 1);
        if (hval < loop_prob) { push(tree_a, uniq_a[e]); push(tree_b, uniq_b[e]); push(tree_d, uniq_d[e]); }
    }

    // --- E. edge SDF validation + single-attempt via-point repair ---
    int all_nodes_local[];
    for (int i = 0; i < len(selected_local); i++) { push(all_nodes_local, selected_local[i]); }

    int final_edge_a[]; int final_edge_b[];
    int invalid_edge_count_local = 0;
    int nucleus_violation_local = 0;
    int nucleolus_violation_local = 0;
    int samples = 8;

    for (int te = 0; te < len(tree_a); te++) {
        int na = tree_a[te]; int nb = tree_b[te];
        vector pa = point(0, "P", member_idx[all_nodes_local[na]]);
        vector pb = point(0, "P", member_idx[all_nodes_local[nb]]);

        int valid = 1; int nuc_bad = 0; int nol_bad = 0;
        for (int s = 0; s <= samples; s++) {
            float u = (float)s / (float)samples;
            vector pos = lerp(pa, pb, u);
            float nsdf = volumesample(2, "nucleus_sdf", pos);
            if (nsdf >= 0.0 || abs(nsdf) < nuclear_clearance) { valid = 0; nuc_bad = 1; }
            float nolsdf = volumesample(3, "nucleolus_sdf", pos);
            if (nolsdf <= nucleolus_clearance) { valid = 0; nol_bad = 1; }
        }

        if (valid) { push(final_edge_a, na); push(final_edge_b, nb); continue; }

        vector mid = (pa + pb) * 0.5;
        int best_via = -1; float best_dist = 1e18;
        for (int m = 0; m < M; m++) {
            vector p = point(0, "P", member_idx[m]);
            float d = distance(p, mid);
            if (d < best_dist) { best_dist = d; best_via = m; }
        }

        int repaired = 0;
        if (best_via >= 0) {
            int via_node_local = find(all_nodes_local, best_via);
            if (via_node_local < 0) { push(all_nodes_local, best_via); via_node_local = len(all_nodes_local) - 1; }
            vector pvia = point(0, "P", member_idx[best_via]);

            int seg1_ok = 1; int seg2_ok = 1;
            for (int s = 0; s <= samples; s++) {
                float u = (float)s / (float)samples;
                vector pos1 = lerp(pa, pvia, u);
                float n1 = volumesample(2, "nucleus_sdf", pos1);
                float o1 = volumesample(3, "nucleolus_sdf", pos1);
                if (n1 >= 0.0 || abs(n1) < nuclear_clearance || o1 <= nucleolus_clearance) { seg1_ok = 0; }
                vector pos2 = lerp(pvia, pb, u);
                float n2 = volumesample(2, "nucleus_sdf", pos2);
                float o2 = volumesample(3, "nucleolus_sdf", pos2);
                if (n2 >= 0.0 || abs(n2) < nuclear_clearance || o2 <= nucleolus_clearance) { seg2_ok = 0; }
            }
            if (seg1_ok && seg2_ok) {
                push(final_edge_a, na); push(final_edge_b, via_node_local);
                push(final_edge_a, via_node_local); push(final_edge_b, nb);
                repaired = 1;
            }
        }

        if (!repaired) {
            invalid_edge_count_local += 1;
            if (nuc_bad) { nucleus_violation_local += 1; }
            if (nol_bad) { nucleolus_violation_local += 1; }
            warning("BUILD_TERRITORY_SKELETONS: territory " + itoa(tid) + " edge between skeleton nodes " + itoa(na) + " and " + itoa(nb) + " failed SDF validation and could not be repaired - dropped.");
        }
    }

    // --- final connectivity check + bounded post-repair reconnection ---
    // Dropping SDF-invalid edges in step E can split the territory into
    // multiple components even though it was connected before validation.
    // Re-attempt connection (bounded by nfinal iterations, each O(nfinal^2))
    // using only SDF-validated direct edges between the closest pair of
    // distinct components; only hard-fail if that genuinely cannot succeed.
    int nfinal = len(all_nodes_local);

    int component_count_local = 999999;
    int repair_guard = 0;
    while (repair_guard <= nfinal) {
        nfinal = len(all_nodes_local);
        int parent2[];
        for (int i = 0; i < nfinal; i++) { push(parent2, i); }
        for (int e = 0; e < len(final_edge_a); e++) {
            int a = final_edge_a[e]; int b = final_edge_b[e];
            int ra = a; while (parent2[ra] != ra) { ra = parent2[ra]; }
            int rb = b; while (parent2[rb] != rb) { rb = parent2[rb]; }
            if (ra != rb) { parent2[ra] = rb; }
        }
        int roots2[];
        for (int i = 0; i < nfinal; i++) {
            int r = i; while (parent2[r] != r) { r = parent2[r]; }
            push(roots2, r);
        }
        int distinct2[];
        for (int i = 0; i < nfinal; i++) {
            if (find(distinct2, roots2[i]) < 0) { push(distinct2, roots2[i]); }
        }
        component_count_local = len(distinct2);
        if (component_count_local <= 1) { break; }
        if (repair_guard >= nfinal) { break; }

        // collect every cross-component pair, ascending distance order -
        // bounded (nfinal small), tries direct edge first, then a
        // via-point detour, before giving up on that pair.
        float pair_d[]; int pair_a[]; int pair_b[];
        for (int a = 0; a < nfinal; a++) {
            for (int b = a + 1; b < nfinal; b++) {
                if (roots2[a] == roots2[b]) { continue; }
                vector pa3 = point(0, "P", member_idx[all_nodes_local[a]]);
                vector pb3 = point(0, "P", member_idx[all_nodes_local[b]]);
                push(pair_d, distance(pa3, pb3));
                push(pair_a, a); push(pair_b, b);
            }
        }
        int npairs = len(pair_d);
        for (int i = 0; i < npairs; i++) {
            int min_idx = i;
            for (int j = i + 1; j < npairs; j++) { if (pair_d[j] < pair_d[min_idx]) { min_idx = j; } }
            float td = pair_d[i]; pair_d[i] = pair_d[min_idx]; pair_d[min_idx] = td;
            int ta = pair_a[i]; pair_a[i] = pair_a[min_idx]; pair_a[min_idx] = ta;
            int tb = pair_b[i]; pair_b[i] = pair_b[min_idx]; pair_b[min_idx] = tb;
        }

        int connected_this_round = 0;
        for (int pi = 0; pi < npairs; pi++) {
            if (connected_this_round) { break; }
            int a3 = pair_a[pi]; int b3 = pair_b[pi];
            vector pa4 = point(0, "P", member_idx[all_nodes_local[a3]]);
            vector pb4 = point(0, "P", member_idx[all_nodes_local[b3]]);

            // bounded escalating via-point chain search: 0 hops (direct)
            // up to 4 hops, each via point = nearest territory member to
            // an evenly-spaced target along the straight pa4-pb4 line.
            // A single via point (1 hop) cannot route around a shape that
            // bends more than once (found live on a Rod-nucleus territory
            // straddling the rod's curvature) - escalating hop count gives
            // the chain more control points to hug the valid interior
            // without doing genuine pathfinding over the whole territory.
            for (int hops = 0; hops <= 4 && !connected_this_round; hops++) {
                vector via_pos[]; int via_local[];
                int build_ok = 1;
                for (int h = 1; h <= hops; h++) {
                    float frac = (float)h / (float)(hops + 1);
                    vector target = lerp(pa4, pb4, frac);
                    int best_vm = -1; float best_vd = 1e18;
                    for (int m = 0; m < M; m++) {
                        vector p = point(0, "P", member_idx[m]);
                        float d = distance(p, target);
                        if (d < best_vd) { best_vd = d; best_vm = m; }
                    }
                    if (best_vm < 0) { build_ok = 0; break; }
                    int already = 0;
                    for (int x = 0; x < len(via_local); x++) { if (via_local[x] == best_vm) { already = 1; break; } }
                    if (already) { build_ok = 0; break; }
                    vector vp = point(0, "P", member_idx[best_vm]);
                    push(via_local, best_vm);
                    push(via_pos, vp);
                }
                if (!build_ok) { continue; }

                vector chain_pts[];
                push(chain_pts, pa4);
                for (int x = 0; x < len(via_pos); x++) { push(chain_pts, via_pos[x]); }
                push(chain_pts, pb4);

                int chain_ok = 1;
                for (int seg = 0; seg < len(chain_pts) - 1 && chain_ok; seg++) {
                    for (int s = 0; s <= samples; s++) {
                        float u = (float)s / (float)samples;
                        vector pos = lerp(chain_pts[seg], chain_pts[seg + 1], u);
                        float nsdf = volumesample(2, "nucleus_sdf", pos);
                        if (nsdf >= 0.0 || abs(nsdf) < nuclear_clearance) { chain_ok = 0; }
                        float nolsdf = volumesample(3, "nucleolus_sdf", pos);
                        if (nolsdf <= nucleolus_clearance) { chain_ok = 0; }
                    }
                }
                if (!chain_ok) { continue; }

                int chain_node_idx[];
                push(chain_node_idx, a3);
                for (int x = 0; x < len(via_local); x++) {
                    int vloc = find(all_nodes_local, via_local[x]);
                    if (vloc < 0) { push(all_nodes_local, via_local[x]); vloc = len(all_nodes_local) - 1; }
                    push(chain_node_idx, vloc);
                }
                push(chain_node_idx, b3);
                for (int seg = 0; seg < len(chain_node_idx) - 1; seg++) {
                    push(final_edge_a, chain_node_idx[seg]); push(final_edge_b, chain_node_idx[seg + 1]);
                }
                warning("BUILD_TERRITORY_SKELETONS: territory " + itoa(tid) + " repaired a disconnection using a " + itoa(hops) + "-hop via-point chain between components.");
                connected_this_round = 1;
            }
        }

        if (!connected_this_round) { break; }
        repair_guard += 1;
    }

    // Last resort: chain search (up to 4 hops) exhausted and the graph is
    // still split - this happens when a node sits in a geometric "dead
    // pocket" (found live on a Rod-nucleus territory) that no straight-
    // line-interpolated via-chain can route around. Rather than hard-fail
    // the whole territory over one unreachable node, drop every node NOT
    // in the largest remaining component - "record the territory as
    // partially unresolved" per spec, only hard-failing if the KEPT graph
    // is still disconnected (a genuinely deeper problem, not an outlier).
    int dropped_orphan_count_local = 0;
    if (component_count_local > 1) {
        int parent4[];
        for (int i = 0; i < nfinal; i++) { push(parent4, i); }
        for (int e = 0; e < len(final_edge_a); e++) {
            int a = final_edge_a[e]; int b = final_edge_b[e];
            int ra = a; while (parent4[ra] != ra) { ra = parent4[ra]; }
            int rb = b; while (parent4[rb] != rb) { rb = parent4[rb]; }
            if (ra != rb) { parent4[ra] = rb; }
        }
        int roots4[];
        for (int i = 0; i < nfinal; i++) {
            int r = i; while (parent4[r] != r) { r = parent4[r]; }
            push(roots4, r);
        }
        int comp_roots[]; int comp_sizes[];
        for (int i = 0; i < nfinal; i++) {
            int idx = find(comp_roots, roots4[i]);
            if (idx < 0) { push(comp_roots, roots4[i]); push(comp_sizes, 1); }
            else { comp_sizes[idx] += 1; }
        }
        int best_comp_idx = 0; int best_comp_size = -1;
        for (int i = 0; i < len(comp_sizes); i++) {
            if (comp_sizes[i] > best_comp_size) { best_comp_size = comp_sizes[i]; best_comp_idx = i; }
        }
        int keep_root = comp_roots[best_comp_idx];

        int keep_local[];
        for (int i = 0; i < nfinal; i++) { if (roots4[i] == keep_root) { push(keep_local, i); } }

        int new_edge_a[]; int new_edge_b[];
        for (int e = 0; e < len(final_edge_a); e++) {
            if (roots4[final_edge_a[e]] == keep_root) {
                int na5 = find(keep_local, final_edge_a[e]);
                int nb5 = find(keep_local, final_edge_b[e]);
                push(new_edge_a, na5); push(new_edge_b, nb5);
            }
        }

        int new_all_nodes_local[];
        for (int i = 0; i < len(keep_local); i++) { push(new_all_nodes_local, all_nodes_local[keep_local[i]]); }

        dropped_orphan_count_local = nfinal - len(keep_local);
        warning("BUILD_TERRITORY_SKELETONS: territory " + itoa(tid) + " dropped " + itoa(dropped_orphan_count_local) + " unreachable skeleton node(s) to keep the graph connected (partially unresolved).");

        all_nodes_local = new_all_nodes_local;
        final_edge_a = new_edge_a;
        final_edge_b = new_edge_b;
        nfinal = len(all_nodes_local);
        component_count_local = (nfinal > 0) ? 1 : 0;
    }

    if (component_count_local > 1) {
        skeleton_hard_fail = 1;
        error("BUILD_TERRITORY_SKELETONS: territory " + itoa(tid) + " graph is DISCONNECTED after edge repair (" + itoa(component_count_local) + " components).");
    }
    total_component_count += component_count_local;
    total_dropped_orphans += dropped_orphan_count_local;

    // --- root distance (Dijkstra from node 0 = root, bounded O(nfinal^2)) ---
    float root_dist[]; int visited[];
    for (int i = 0; i < nfinal; i++) { push(root_dist, 1e18); push(visited, 0); }
    root_dist[0] = 0.0;
    for (int iter = 0; iter < nfinal; iter++) {
        int u = -1; float best = 1e18;
        for (int i = 0; i < nfinal; i++) {
            if (!visited[i] && root_dist[i] < best) { best = root_dist[i]; u = i; }
        }
        if (u < 0) { break; }
        visited[u] = 1;
        for (int e = 0; e < len(final_edge_a); e++) {
            int a = final_edge_a[e]; int b = final_edge_b[e];
            int other = -1;
            if (a == u) { other = b; } else if (b == u) { other = a; }
            if (other < 0) { continue; }
            vector pu = point(0, "P", member_idx[all_nodes_local[u]]);
            vector po = point(0, "P", member_idx[all_nodes_local[other]]);
            float cand = root_dist[u] + distance(pu, po);
            if (cand < root_dist[other]) { root_dist[other] = cand; }
        }
    }

    // --- emit nodes ---
    // node_pos_global[] keeps each new point's position in a plain VEX
    // array, NOT re-read via point(0,"P",newpt) later - addpoint()'d
    // points are not reliably readable back via point() within the same
    // wrangle execution (the same class of defect documented for
    // setpointattrib() writes in CONSTRAIN_TO_NUCLEUS / this module's own
    // header notes). Caused a silent all-zero skeleton_edge_length bug
    // the first time this was written - caught live, fixed here.
    int node_ids_global[];
    vector node_pos_global[];
    int degree[];
    for (int i = 0; i < nfinal; i++) { push(degree, 0); }
    for (int e = 0; e < len(final_edge_a); e++) { degree[final_edge_a[e]] += 1; degree[final_edge_b[e]] += 1; }

    for (int i = 0; i < nfinal; i++) {
        int gi = member_idx[all_nodes_local[i]];
        vector p = point(0, "P", gi);
        float dens = point(0, "chromatin_density", gi);
        float hetero = point(0, "heterochromatin_probability", gi);
        float eu = point(0, "euchromatin_probability", gi);
        int newpt = addpoint(0, p);
        push(node_ids_global, newpt);
        push(node_pos_global, p);
        setpointattrib(0, "skeleton_node_id", newpt, node_id_counter, "set");
        setpointattrib(0, "territory_id", newpt, tid, "set");
        setpointattrib(0, "skeleton_degree", newpt, degree[i], "set");
        setpointattrib(0, "skeleton_root_distance", newpt, root_dist[i], "set");
        setpointattrib(0, "chromatin_density", newpt, dens, "set");
        setpointattrib(0, "heterochromatin_probability", newpt, hetero, "set");
        setpointattrib(0, "euchromatin_probability", newpt, eu, "set");
        node_id_counter += 1;
        if (degree[i] == 0) { total_isolated_nodes += 1; }
    }

    // --- emit edges ---
    for (int e = 0; e < len(final_edge_a); e++) {
        int pa_g = node_ids_global[final_edge_a[e]];
        int pb_g = node_ids_global[final_edge_b[e]];
        vector ppa = node_pos_global[final_edge_a[e]];
        vector ppb = node_pos_global[final_edge_b[e]];
        float elen = distance(ppa, ppb);
        float rdist = min(root_dist[final_edge_a[e]], root_dist[final_edge_b[e]]);

        int newprim = addprim(0, "polyline");
        addvertex(0, newprim, pa_g);
        addvertex(0, newprim, pb_g);
        setprimattrib(0, "skeleton_edge_id", newprim, edge_id_counter, "set");
        setprimattrib(0, "territory_id", newprim, tid, "set");
        setprimattrib(0, "skeleton_edge_length", newprim, elen, "set");
        setprimattrib(0, "skeleton_root_distance", newprim, rdist, "set");
        edge_id_counter += 1;
        total_edge_count += 1;

        edge_length_min = min(edge_length_min, elen);
        edge_length_max = max(edge_length_max, elen);
        edge_length_sum += elen;
    }

    total_resolved_nodes += nfinal;
    total_invalid_edges += invalid_edge_count_local;
    total_nucleus_violations += nucleus_violation_local;
    total_nucleolus_violations += nucleolus_violation_local;
}

int original_point_count = ntpts;
for (int p = original_point_count - 1; p >= 0; p--) {
    removepoint(0, p, 1);
}

if (edge_length_min > 1e17) { edge_length_min = 0.0; }
float edge_length_mean = (total_edge_count > 0) ? edge_length_sum / total_edge_count : 0.0;

i@ch_skeleton_requested_nodes = requested_nodes;
i@ch_skeleton_resolved_nodes = total_resolved_nodes;
i@ch_skeleton_edge_count = total_edge_count;
i@ch_skeleton_component_count = total_component_count;
i@ch_skeleton_dropped_orphan_count = total_dropped_orphans;
i@ch_skeleton_isolated_node_count = total_isolated_nodes;
i@ch_skeleton_invalid_edge_count = total_invalid_edges;
f@ch_skeleton_edge_length_min = edge_length_min;
f@ch_skeleton_edge_length_max = edge_length_max;
f@ch_skeleton_edge_length_mean = edge_length_mean;
i@ch_skeleton_nucleus_violation_count = total_nucleus_violations;
i@ch_skeleton_nucleolus_violation_count = total_nucleolus_violations;
i@ch_skeleton_hard_fail = skeleton_hard_fail;
"""

VEX_GENERATE_PRIMARY_FIBERS = r"""
// GENERATE_PRIMARY_FIBERS - detail mode, run once. input0 = the SMALL
// skeleton graph (BUILD_TERRITORY_SKELETONS output - ~279 points/286 prims
// at default, NEVER the 50,000-point interior cloud, per Phase 4's
// explicit performance constraint), input1 = GENERATE_TERRITORY_SEEDS
// output (territory_id + territory_center list), input2 = nucleus_sdf
// alone, input3 = nucleolus_sdf alone.
//
// Per territory: pick up to primary_fibers_per_territory diverse leaves
// (farthest-point style, same pattern used throughout this module) from
// that territory's own skeleton subgraph, BFS once per fiber from the
// territory's root node (skeleton_root_distance==0) to the chosen leaf to
// resolve a fixed ROUTE (a short list of skeleton nodes/edges - route
// resolution is O(nnode) per fiber, nnode being a single territory's
// skeleton size, at most ~140), then walk primary_fiber_points samples
// along that route with noise + persistence + skeleton/territory
// attraction. No full-graph search happens per curve point - only a
// binary-search-style scan over the route's own (small) cumulative-length
// table, which is O(route length) not O(50000).
//
// Coherent chromatin_density/heterochromatin/euchromatin fields are
// recomputed directly at each fiber point (same noise-based formula as
// SAMPLE_CHROMATIN_FIELDS, minus its nearpoint() envelope-prior term) -
// deliberately NOT looked up via nearpoint() into the 50,000-point cloud.

string np = "CH_NP_PLACEHOLDER";
int fibers_per_territory = chi(np + "/primary_fibers_per_territory");
int fiber_points = chi(np + "/primary_fiber_points");
float step = chf(np + "/primary_fiber_step");
float persistence = chf(np + "/primary_fiber_persistence");
float noise_scale = chf(np + "/primary_fiber_noise_scale");
float noise_strength = chf(np + "/primary_fiber_noise_strength");
int fiber_seed = chi(np + "/primary_fiber_seed");
float skeleton_attraction = chf(np + "/primary_fiber_skeleton_attraction");
float territory_attraction = chf(np + "/primary_fiber_territory_attraction");
float max_step_correction = chf(np + "/primary_fiber_max_step_correction");
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");

vector nucleus_center = v@ch_captured_nucleus_center;

int nskel = npoints(0);
int nseeds = npoints(1);

int fiber_id_counter = 0;
int requested_total = 0;
int resolved_total = 0;
int early_term_count = 0;
int curve_point_total = 0;

int viol_before_nuc = 0; int viol_after_nuc = 0;
int viol_before_nol = 0; int viol_after_nol = 0;
float max_disp = 0.0; float disp_sum = 0.0; int disp_samples = 0;

float seg_len_min = 1e18; float seg_len_max = 0.0; float seg_len_sum = 0.0; int seg_samples = 0;
float path_len_min = 1e18; float path_len_max = 0.0; float path_len_sum = 0.0;
int zero_seg_count = 0;
int jump_violation_count = 0;
float jump_threshold = max(step * 4.0, max_step_correction * 2.0);

for (int t = 0; t < nseeds; t++) {
    int tid = point(1, "territory_id", t);
    vector tcenter = point(1, "territory_center", t);
    requested_total += fibers_per_territory;

    int node_idx[];
    for (int i = 0; i < nskel; i++) {
        if (point(0, "territory_id", i) == tid) { push(node_idx, i); }
    }
    int nnode = len(node_idx);
    if (nnode < 2) {
        warning("GENERATE_PRIMARY_FIBERS: territory " + itoa(tid) + " has fewer than 2 skeleton nodes - skipping all its fibers.");
        early_term_count += fibers_per_territory;
        continue;
    }

    int adj_from[]; int adj_to[]; int adj_edge_id[];
    int nprims0 = nprimitives(0);
    for (int p = 0; p < nprims0; p++) {
        if (primvertexcount(0, p) < 2) { continue; }
        int v0 = primpoint(0, p, 0);
        int v1 = primpoint(0, p, 1);
        if (point(0, "territory_id", v0) != tid) { continue; }
        int li0 = find(node_idx, v0);
        int li1 = find(node_idx, v1);
        if (li0 < 0 || li1 < 0) { continue; }
        int eid = prim(0, "skeleton_edge_id", p);
        push(adj_from, li0); push(adj_to, li1); push(adj_edge_id, eid);
        push(adj_from, li1); push(adj_to, li0); push(adj_edge_id, eid);
    }

    int root_local = 0;
    for (int i = 0; i < nnode; i++) {
        float rd = point(0, "skeleton_root_distance", node_idx[i]);
        if (rd == 0.0) { root_local = i; break; }
    }

    int leaves[];
    for (int i = 0; i < nnode; i++) {
        int deg = point(0, "skeleton_degree", node_idx[i]);
        if (deg <= 1 && i != root_local) { push(leaves, i); }
    }
    if (len(leaves) == 0) { push(leaves, root_local); }

    int selected_leaves[];
    int first_leaf_idx = 0; float best_rd0 = -1.0;
    for (int i = 0; i < len(leaves); i++) {
        float rd = point(0, "skeleton_root_distance", node_idx[leaves[i]]);
        if (rd > best_rd0) { best_rd0 = rd; first_leaf_idx = i; }
    }
    push(selected_leaves, leaves[first_leaf_idx]);
    int used_leaf[];
    for (int i = 0; i < len(leaves); i++) { push(used_leaf, 0); }
    used_leaf[first_leaf_idx] = 1;

    for (int k = 1; k < fibers_per_territory; k++) {
        int best_idx = -1; float best_d = -1.0;
        for (int i = 0; i < len(leaves); i++) {
            if (used_leaf[i]) { continue; }
            vector lp = point(0, "P", node_idx[leaves[i]]);
            float min_d = 1e18;
            for (int s = 0; s < len(selected_leaves); s++) {
                vector sp = point(0, "P", node_idx[selected_leaves[s]]);
                float d = distance(lp, sp);
                if (d < min_d) { min_d = d; }
            }
            if (min_d > best_d) { best_d = min_d; best_idx = i; }
        }
        if (best_idx < 0) {
            int reuse_i = k % len(leaves);
            push(selected_leaves, leaves[reuse_i]);
        } else {
            used_leaf[best_idx] = 1;
            push(selected_leaves, leaves[best_idx]);
        }
    }

    for (int f = 0; f < fibers_per_territory; f++) {
        int target_leaf = selected_leaves[f];

        int visited2[]; int parent3[]; int parent_edge[];
        for (int i = 0; i < nnode; i++) { push(visited2, 0); push(parent3, -1); push(parent_edge, -1); }
        int bfsq[];
        push(bfsq, root_local);
        visited2[root_local] = 1;
        int qi = 0;
        while (qi < len(bfsq)) {
            int cur0 = bfsq[qi]; qi += 1;
            for (int e = 0; e < len(adj_from); e++) {
                if (adj_from[e] != cur0) { continue; }
                int nxt = adj_to[e];
                if (visited2[nxt]) { continue; }
                visited2[nxt] = 1;
                parent3[nxt] = cur0;
                parent_edge[nxt] = adj_edge_id[e];
                push(bfsq, nxt);
            }
        }

        int route_nodes_rev[]; int route_edges_rev[];
        int cur1 = target_leaf;
        int guard2 = 0;
        int route_ok = 1;
        while (cur1 != root_local && guard2 < nnode + 2) {
            push(route_nodes_rev, cur1);
            push(route_edges_rev, parent_edge[cur1]);
            cur1 = parent3[cur1];
            if (cur1 < 0) { route_ok = 0; break; }
            guard2 += 1;
        }
        if (!route_ok) {
            warning("GENERATE_PRIMARY_FIBERS: territory " + itoa(tid) + " fiber " + itoa(f) + " could not resolve a route to its target leaf - skipping (unexpected, skeleton was validated connected in Phase 3).");
            early_term_count += 1;
            continue;
        }
        push(route_nodes_rev, root_local);

        int route_nodes[]; int route_edges[];
        int nrn = len(route_nodes_rev);
        for (int i = nrn - 1; i >= 0; i--) { push(route_nodes, route_nodes_rev[i]); }
        for (int i = len(route_edges_rev) - 1; i >= 0; i--) { push(route_edges, route_edges_rev[i]); }

        vector route_pos[]; float route_cum[];
        vector first_pos = point(0, "P", node_idx[route_nodes[0]]);
        push(route_pos, first_pos);
        push(route_cum, 0.0);
        float total_route_len = 0.0;
        for (int i = 1; i < len(route_nodes); i++) {
            vector p0r = point(0, "P", node_idx[route_nodes[i - 1]]);
            vector p1r = point(0, "P", node_idx[route_nodes[i]]);
            float seglen0 = distance(p0r, p1r);
            total_route_len += seglen0;
            push(route_pos, p1r);
            push(route_cum, total_route_len);
        }
        total_route_len = max(total_route_len, 1e-6);

        int fiber_id_global = fiber_id_counter;
        int start_node_id_global = point(0, "skeleton_node_id", node_idx[route_nodes[0]]);
        int end_node_id_global = point(0, "skeleton_node_id", node_idx[route_nodes[len(route_nodes) - 1]]);

        vector prev_actual_pos = route_pos[0];
        vector prev_dir = (len(route_pos) > 1) ? normalize(route_pos[1] - route_pos[0]) : set(0.0, 0.0, 1.0);
        int fiber_pt_ids[];
        float fiber_path_len = 0.0;

        for (int ip = 0; ip < fiber_points; ip++) {
            float u = (fiber_points > 1) ? (float)ip / (float)(fiber_points - 1) : 0.0;
            float target_dist = u * total_route_len;

            int seg_i = 0;
            for (int s = 0; s < len(route_cum) - 1; s++) {
                seg_i = s;
                if (target_dist >= route_cum[s] && target_dist <= route_cum[s + 1]) { break; }
            }
            float seg_span = max(route_cum[seg_i + 1] - route_cum[seg_i], 1e-6);
            float seg_u = clamp((target_dist - route_cum[seg_i]) / seg_span, 0.0, 1.0);
            vector guide_pos = lerp(route_pos[seg_i], route_pos[seg_i + 1], seg_u);
            int cur_edge_id = (seg_i < len(route_edges)) ? route_edges[seg_i] : route_edges[len(route_edges) - 1];

            vector guide_dir;
            if (ip == 0) {
                guide_dir = (len(route_pos) > 1) ? normalize(route_pos[1] - route_pos[0]) : set(0.0, 0.0, 1.0);
            } else {
                float u_next = (fiber_points > 1) ? min(u + 1.0 / (float)(fiber_points - 1), 1.0) : u;
                float target_dist_next = u_next * total_route_len;
                int seg_j = 0;
                for (int s = 0; s < len(route_cum) - 1; s++) {
                    seg_j = s;
                    if (target_dist_next >= route_cum[s] && target_dist_next <= route_cum[s + 1]) { break; }
                }
                float seg_span2 = max(route_cum[seg_j + 1] - route_cum[seg_j], 1e-6);
                float seg_u2 = clamp((target_dist_next - route_cum[seg_j]) / seg_span2, 0.0, 1.0);
                vector guide_pos_next = lerp(route_pos[seg_j], route_pos[seg_j + 1], seg_u2);
                vector gd = guide_pos_next - guide_pos;
                guide_dir = (length(gd) > 1e-8) ? normalize(gd) : prev_dir;
            }

            int hbase = fiber_id_global * 2654435761 + ip * 40503 + fiber_seed * 15485863;
            vector noise_seed_off = set((float)(hbase % 1000) * 0.01, (float)((hbase / 1000) % 1000) * 0.01, (float)((hbase / 1000000) % 1000) * 0.01);
            vector noisearg = guide_pos * noise_scale + noise_seed_off;
            vector noise_dir = set(
                noise(noisearg) - 0.5,
                noise(noisearg + set(37.1, 0.0, 0.0)) - 0.5,
                noise(noisearg + set(0.0, 71.3, 0.0)) - 0.5
            );
            noise_dir = (length(noise_dir) > 1e-8) ? normalize(noise_dir) : set(0.0, 0.0, 0.0);

            vector blended = lerp(guide_dir, prev_dir, persistence) + noise_dir * noise_strength;
            vector candidate_dir = (length(blended) > 1e-8) ? normalize(blended) : guide_dir;

            vector to_center = tcenter - prev_actual_pos;
            if (length(to_center) > 1e-8) {
                candidate_dir = normalize(candidate_dir + normalize(to_center) * territory_attraction * 0.3);
            }

            vector proposed_position = (ip == 0) ? guide_pos : (prev_actual_pos + candidate_dir * step);
            vector candidate_position = lerp(proposed_position, guide_pos, skeleton_attraction);

            vector corr = candidate_position - proposed_position;
            float corr_len = length(corr);
            if (corr_len > max_step_correction) {
                candidate_position = proposed_position + (corr / corr_len) * max_step_correction;
            }

            float nuc0 = volumesample(2, "nucleus_sdf", candidate_position);
            int nuc_bad0 = (nuc0 >= 0.0 || abs(nuc0) < nuclear_clearance);
            float nol0 = volumesample(3, "nucleolus_sdf", candidate_position);
            int nol_bad0 = (nol0 <= nucleolus_clearance);
            if (nuc_bad0) { viol_before_nuc += 1; }
            if (nol_bad0) { viol_before_nol += 1; }

            vector final_position = candidate_position;
            if (nuc_bad0 || nol_bad0) {
                vector lo = prev_actual_pos; vector hi = candidate_position;
                vector result = prev_actual_pos;
                for (int bi = 0; bi < 8; bi++) {
                    vector mid = (lo + hi) * 0.5;
                    float mnuc = volumesample(2, "nucleus_sdf", mid);
                    float mnol = volumesample(3, "nucleolus_sdf", mid);
                    int mbad = (mnuc >= 0.0 || abs(mnuc) < nuclear_clearance || mnol <= nucleolus_clearance);
                    if (mbad) { hi = mid; } else { lo = mid; result = mid; }
                }
                final_position = result;

                // Guaranteed-progress fallback: if the ENTIRE straight line
                // from prev_actual_pos to candidate_position was invalid,
                // bisection degenerates to result==prev_actual_pos exactly -
                // a zero-length segment. Found live at default parameters,
                // cascading across many consecutive points once a fiber got
                // stuck (every later step inherits the same stuck
                // predecessor) - a single small gradient nudge was not
                // reliably escaping the clearance band, so this escalates
                // through several nudge magnitudes and a COMBINED escape
                // direction (away from the nucleus envelope AND away from
                // the nucleolus, whichever is actually violated) before
                // giving up. Still bounded - at most 4 tries, each an O(1)
                // gradient sample + validity check.
                if (distance(final_position, prev_actual_pos) < 1e-5) {
                    vector escape_dir = set(0.0, 0.0, 0.0);
                    if (nuc_bad0) {
                        vector gnuc = volumegradient(2, "nucleus_sdf", prev_actual_pos);
                        float gnuclen = length(gnuc);
                        if (gnuclen > 1e-8) { escape_dir -= gnuc / gnuclen; }
                    }
                    if (nol_bad0) {
                        vector gnol = volumegradient(3, "nucleolus_sdf", prev_actual_pos);
                        float gnollen = length(gnol);
                        if (gnollen > 1e-8) { escape_dir += gnol / gnollen; }
                    }
                    float escape_len = length(escape_dir);
                    if (escape_len < 1e-8) {
                        // no usable gradient (flat region) - fall back to
                        // continuing along the fiber's own last successful
                        // heading, which by definition led to a valid point.
                        escape_dir = prev_dir;
                    } else {
                        escape_dir = escape_dir / escape_len;
                    }

                    float tries[] = {0.5, 1.0, 2.0, 4.0};
                    for (int ti = 0; ti < len(tries) && distance(final_position, prev_actual_pos) < 1e-5; ti++) {
                        vector nudged = prev_actual_pos + escape_dir * max_step_correction * tries[ti];
                        float nnuc = volumesample(2, "nucleus_sdf", nudged);
                        float nnol = volumesample(3, "nucleolus_sdf", nudged);
                        int nbad = (nnuc >= 0.0 || abs(nnuc) < nuclear_clearance || nnol <= nucleolus_clearance);
                        if (!nbad) { final_position = nudged; }
                    }
                }
            }
            float nuc1 = volumesample(2, "nucleus_sdf", final_position);
            int nuc_bad1 = (nuc1 >= 0.0 || abs(nuc1) < nuclear_clearance);
            float nol1 = volumesample(3, "nucleolus_sdf", final_position);
            int nol_bad1 = (nol1 <= nucleolus_clearance);
            if (nuc_bad1) { viol_after_nuc += 1; }
            if (nol_bad1) { viol_after_nol += 1; }

            float disp0 = distance(candidate_position, final_position);
            max_disp = max(max_disp, disp0);
            disp_sum += disp0; disp_samples += 1;

            vector actual_tangent = (ip == 0) ? guide_dir : ((length(final_position - prev_actual_pos) > 1e-8) ? normalize(final_position - prev_actual_pos) : prev_dir);

            float nuc_dist = abs(volumesample(2, "nucleus_sdf", final_position));
            float nol_dist = max(volumesample(3, "nucleolus_sdf", final_position), 0.0);
            float dist_to_center = length(final_position - nucleus_center);
            float depth = clamp(nuc_dist / max(nuc_dist + dist_to_center, 1e-6), 0.0, 1.0);
            float nfield = noise(final_position * 6.0 + set(11.3, 4.7, 8.1));
            float lamina = clamp(fit(depth, 0.0, 0.25, 1.0, 0.0), 0.0, 1.0);
            float nol_assoc = clamp(fit(nol_dist, nucleolus_clearance, nucleolus_clearance * 6.0, 1.0, 0.0), 0.0, 1.0);
            float hetero = clamp(0.5 * lamina + 0.5 * nol_assoc, 0.0, 1.0);
            hetero = clamp(hetero + (nfield - 0.5) * 0.15, 0.0, 1.0);
            float eu = clamp(depth * (1.0 - 0.4 * nol_assoc), 0.0, 1.0);
            eu = clamp(eu + (0.5 - nfield) * 0.15, 0.0, 1.0);
            float ftotal = hetero + eu;
            if (ftotal > 1.0) { hetero /= ftotal; eu /= ftotal; }
            float dens = clamp(hetero * 0.7 + (1.0 - eu) * 0.3, 0.0, 1.0);

            int newpt = addpoint(0, final_position);
            setpointattrib(0, "primary_fiber_id", newpt, fiber_id_global, "set");
            setpointattrib(0, "territory_id", newpt, tid, "set");
            setpointattrib(0, "skeleton_edge_id", newpt, cur_edge_id, "set");
            setpointattrib(0, "fiber_point_index", newpt, ip, "set");
            setpointattrib(0, "fiber_u", newpt, u, "set");
            setpointattrib(0, "chromatin_density", newpt, dens, "set");
            setpointattrib(0, "heterochromatin_probability", newpt, hetero, "set");
            setpointattrib(0, "euchromatin_probability", newpt, eu, "set");
            setpointattrib(0, "tangent", newpt, actual_tangent, "set");
            setpointattrib(0, "primary_fiber_route_id", newpt, fiber_id_global, "set");
            setpointattrib(0, "primary_fiber_start_node_id", newpt, start_node_id_global, "set");
            setpointattrib(0, "primary_fiber_end_node_id", newpt, end_node_id_global, "set");
            setpointattrib(0, "primary_fiber_rest_p", newpt, final_position, "set");
            push(fiber_pt_ids, newpt);

            if (ip > 0) {
                float seglen1 = distance(final_position, prev_actual_pos);
                seg_len_min = min(seg_len_min, seglen1);
                seg_len_max = max(seg_len_max, seglen1);
                seg_len_sum += seglen1; seg_samples += 1;
                fiber_path_len += seglen1;

                if (seglen1 < 1e-6) {
                    zero_seg_count += 1;
                    error("GENERATE_PRIMARY_FIBERS: territory " + itoa(tid) + " fiber " + itoa(fiber_id_global) + " point " + itoa(ip) + " has a zero-length segment (stuck constraint correction).");
                }
                if (seglen1 > jump_threshold) {
                    jump_violation_count += 1;
                    error("GENERATE_PRIMARY_FIBERS: territory " + itoa(tid) + " fiber " + itoa(fiber_id_global) + " point " + itoa(ip) + " has a discontinuous jump of " + itoa((int)(seglen1 * 1000)) + "e-3 (threshold " + itoa((int)(jump_threshold * 1000)) + "e-3).");
                }
            }

            prev_actual_pos = final_position;
            prev_dir = actual_tangent;
        }

        int newprim = addprim(0, "polyline");
        for (int vi = 0; vi < len(fiber_pt_ids); vi++) { addvertex(0, newprim, fiber_pt_ids[vi]); }
        setprimattrib(0, "primary_fiber_id", newprim, fiber_id_global, "set");
        setprimattrib(0, "territory_id", newprim, tid, "set");
        setprimattrib(0, "fiber_length", newprim, fiber_path_len, "set");

        path_len_min = min(path_len_min, fiber_path_len);
        path_len_max = max(path_len_max, fiber_path_len);
        path_len_sum += fiber_path_len;

        curve_point_total += len(fiber_pt_ids);
        fiber_id_counter += 1;
        resolved_total += 1;
    }
}

int original_point_count2 = nskel;
for (int p = original_point_count2 - 1; p >= 0; p--) {
    removepoint(0, p, 1);
}

if (seg_len_min > 1e17) { seg_len_min = 0.0; }
if (path_len_min > 1e17) { path_len_min = 0.0; }
float seg_len_mean = (seg_samples > 0) ? seg_len_sum / seg_samples : 0.0;
float path_len_mean = (resolved_total > 0) ? path_len_sum / resolved_total : 0.0;
float disp_mean = (disp_samples > 0) ? disp_sum / disp_samples : 0.0;

i@ch_primary_requested_fiber_count = requested_total;
i@ch_primary_resolved_fiber_count = resolved_total;
i@ch_primary_curve_point_count = curve_point_total;
i@ch_primary_early_terminated_count = early_term_count;

i@ch_primary_nucleus_violation_before = viol_before_nuc;
i@ch_primary_nucleus_violation_after = viol_after_nuc;
i@ch_primary_nucleolus_violation_before = viol_before_nol;
i@ch_primary_nucleolus_violation_after = viol_after_nol;
f@ch_primary_constraint_max_displacement = max_disp;
f@ch_primary_constraint_mean_displacement = disp_mean;

f@ch_primary_segment_length_min = seg_len_min;
f@ch_primary_segment_length_max = seg_len_max;
f@ch_primary_segment_length_mean = seg_len_mean;
f@ch_primary_path_length_min = path_len_min;
f@ch_primary_path_length_max = path_len_max;
f@ch_primary_path_length_mean = path_len_mean;
i@ch_primary_zero_segment_count = zero_seg_count;
i@ch_primary_jump_violation_count = jump_violation_count;
"""

VEX_VALIDATE_PRIMARY_FIBERS = r"""
// VALIDATE_PRIMARY_FIBERS - detail mode, run once. Lightweight live
// re-check of what GENERATE_PRIMARY_FIBERS/RELAX_PRIMARY_FIBERS claim to
// have built - never trusts the upstream counters blindly. input0 = final
// (post-relax) primary fiber curves, input1 = nucleus_sdf, input2 =
// nucleolus_sdf.
//
// AUDIT FIX: the original version only re-checked lineage/tangent/u/NaN -
// it never independently re-sampled the SDFs or re-walked segment lengths
// on the FINAL post-relax positions, so relaxation could silently
// reintroduce a violation the generator's own before/after counters never
// saw. The block below is a completely fresh, independent pass over the
// final geometry - it does not read any ch_primary_* counter written by
// GENERATE_PRIMARY_FIBERS.

string np = "CH_NP_PLACEHOLDER";
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");
float nominal_segment_step = chf(np + "/primary_fiber_step");
float repulsion_strength = chf(np + "/chromatin_repulsion_strength");
float relax_strength = chf(np + "/chromatin_relax_strength");
int relaxation_pass_count = chi(np + "/primary_relax_iterations");

int npts = npoints(0);
int nprims = nprimitives(0);

// AUDIT FIX #2c (rigorous mechanics-derived hard rule): HARD_JUMP_
// THRESHOLD is built exclusively from live generation/relaxation
// parameters and the literal neighbor cap (12) already present in the
// nearpoints() call inside PRIMARY_REPULSION_PASS - it never reads this
// cook's final segment-length mean/stddev, so a cluster of broken
// segments cannot widen or mask this ceiling: it changes only how many
// segments exceed the (fixed) threshold, never the threshold's own value.
//
// Derivation. PRIMARY_REPULSION_PASS computes, per point per pass:
//   push_vec = sum over <=12 neighbors of (delta/d)*w,   w in [0,1)
//   @P += push_vec * repulsion_strength * relax_strength * 0.1
// By the triangle inequality, |push_vec| <= 12 (at most 12 terms, each of
// magnitude < 1), so one point's per-pass displacement is bounded by:
//   per_pass_bound = 12 * repulsion_strength * relax_strength * 0.1
// PRIMARY_RECONSTRAIN_PASS only pulls a point BACK toward its own rest
// position when an SDF check fails - it never adds displacement, so
// excluding it can only make this bound MORE conservative, never less.
// Over relaxation_pass_count passes, one point's worst-case cumulative
// displacement from its generated position is
// relaxation_pass_count * per_pass_bound. A segment joins two adjacent
// points, so by the triangle inequality again, the worst-case segment
// length is:
//   hard_jump_threshold = nominal_segment_step
//                        + 2 * relaxation_pass_count * per_pass_bound
// At current defaults (step=0.015, repulsion_strength=0.25,
// relax_strength=0.3, relaxation_pass_count=4) this evaluates to 0.735.
// This is a CONSERVATIVE IMPOSSIBILITY CEILING, not a visual-quality or
// "typical" limit: it assumes all 12 neighbors are simultaneously
// co-located and maximally aligned on every single pass, which is
// physically implausible at this point density. It exists to catch only
// NaN-scale/teleport-scale defects that no legitimate relaxation physics
// could ever produce. A smaller local discontinuity that stays under this
// ceiling is, by this same proof, something the documented mechanics
// could legitimately have produced - it is NOT this gate's job to catch
// that; it is the statistical diagnostic layer's job (below), which is
// reported separately and never merged into this gate or into
// validation_passed.
float per_pass_bound = 12.0 * repulsion_strength * relax_strength * 0.1;
float hard_jump_threshold = nominal_segment_step + 2.0 * (float)relaxation_pass_count * per_pass_bound;

// STATISTICAL TAIL THRESHOLD - DIAGNOSTIC ONLY, does NOT gate validation.
// Self-calibrated from the final post-relax segment-length distribution
// itself (mean + 8*stddev), recomputed fresh every cook. Useful to flag
// mild pattern shifts before they approach the hard bound above, but is
// explicitly NOT authoritative on its own: a real defect could inflate
// this threshold's own mean/stddev and partially hide itself, which is
// exactly why it is reported separately (ch_primary_final_jump_stat_
// outlier_count) and never used to decide pass/fail.
float sum_len = 0.0; float sumsq_len = 0.0; int seg_count = 0;
for (int p = 0; p < nprims; p++) {
    int nv = primvertexcount(0, p);
    vector prev_pos = set(0.0, 0.0, 0.0);
    for (int v = 0; v < nv; v++) {
        vector cur_pos = point(0, "P", primpoint(0, p, v));
        if (v > 0) {
            float seglen0 = distance(prev_pos, cur_pos);
            sum_len += seglen0; sumsq_len += seglen0 * seglen0; seg_count += 1;
        }
        prev_pos = cur_pos;
    }
}
float seg_mean = (seg_count > 0) ? sum_len / seg_count : 0.0;
float seg_var = (seg_count > 0) ? max(sumsq_len / seg_count - seg_mean * seg_mean, 0.0) : 0.0;
float seg_stddev = sqrt(seg_var);
float stat_jump_threshold = max(seg_mean + 8.0 * seg_stddev, seg_mean * 3.0);

int final_nucleus_violation_count = 0;
int final_nucleolus_violation_count = 0;
int final_zero_segment_count = 0;
int final_hard_jump_violation_count = 0;
int final_jump_stat_outlier_count = 0;
int final_continuity_bad_count = 0;
float final_seg_len_min = 1e18;
float final_seg_len_max = 0.0;

for (int p = 0; p < nprims; p++) {
    int nv = primvertexcount(0, p);
    int prev_idx = -1;
    vector prev_pos = set(0.0, 0.0, 0.0);
    for (int v = 0; v < nv; v++) {
        int ptnum = primpoint(0, p, v);
        int fidx = point(0, "fiber_point_index", ptnum);
        vector cur_pos = point(0, "P", ptnum);

        float nuc_sdf = volumesample(1, "nucleus_sdf", cur_pos);
        if (nuc_sdf >= 0.0 || abs(nuc_sdf) < nuclear_clearance) { final_nucleus_violation_count += 1; }
        float nol_sdf = volumesample(2, "nucleolus_sdf", cur_pos);
        if (nol_sdf <= nucleolus_clearance) { final_nucleolus_violation_count += 1; }

        if (v == 0) {
            if (fidx != 0) { final_continuity_bad_count += 1; }
        } else {
            if (fidx != prev_idx + 1) { final_continuity_bad_count += 1; }
            float seglen = distance(prev_pos, cur_pos);
            if (seglen < 1e-6) { final_zero_segment_count += 1; }
            if (seglen > hard_jump_threshold) { final_hard_jump_violation_count += 1; }
            if (seglen > stat_jump_threshold) { final_jump_stat_outlier_count += 1; }
            final_seg_len_min = min(final_seg_len_min, seglen);
            final_seg_len_max = max(final_seg_len_max, seglen);
        }
        prev_idx = fidx;
        prev_pos = cur_pos;
    }
}
if (final_seg_len_min > 1e17) { final_seg_len_min = 0.0; }

int invalid_id_count = 0;
int invalid_lineage_count = 0;
int invalid_tangent_count = 0;
int invalid_u_count = 0;
int nan_count = 0;

string valid_fiber_ids[]; string valid_territory_ids[];
for (int p = 0; p < nprims; p++) {
    int fid = prim(0, "primary_fiber_id", p);
    int tid = prim(0, "territory_id", p);
    push(valid_fiber_ids, itoa(fid));
    push(valid_territory_ids, itoa(tid));
    if (primvertexcount(0, p) < 2) { invalid_lineage_count += 1; }
}

for (int i = 0; i < npts; i++) {
    vector p = point(0, "P", i);
    vector tan = point(0, "tangent", i);
    float u = point(0, "fiber_u", i);
    int fid = point(0, "primary_fiber_id", i);
    int tid = point(0, "territory_id", i);

    if (!isfinite(length(p)) || !isfinite(length(tan)) || !isfinite(u)) { nan_count += 1; }
    if (find(valid_fiber_ids, itoa(fid)) < 0) { invalid_id_count += 1; }
    if (find(valid_territory_ids, itoa(tid)) < 0) { invalid_lineage_count += 1; }

    float tlen = length(tan);
    if (tlen < 0.9 || tlen > 1.1) { invalid_tangent_count += 1; }
    if (u < -1e-4 || u > 1.0 + 1e-4) { invalid_u_count += 1; }

    float dens = point(0, "chromatin_density", i);
    float het = point(0, "heterochromatin_probability", i);
    float eu2 = point(0, "euchromatin_probability", i);
    if (dens < -1e-4 || dens > 1.0001 || het < -1e-4 || het > 1.0001 || eu2 < -1e-4 || eu2 > 1.0001) { invalid_id_count += 1; }
}

i@ch_primary_invalid_id_count = invalid_id_count;
i@ch_primary_invalid_lineage_count = invalid_lineage_count;
i@ch_primary_invalid_tangent_count = invalid_tangent_count;
i@ch_primary_invalid_u_count = invalid_u_count;
i@ch_primary_validation_nan_count = nan_count;

// Reported separately per audit fix v2: hard jump violations (gating),
// statistical-tail outliers (diagnostic only), zero-length segments, SDF
// (nucleus/nucleolus) violations, and continuity violations are five
// distinct counters - never merged into one number.
i@ch_primary_final_nucleus_violation_count = final_nucleus_violation_count;
i@ch_primary_final_nucleolus_violation_count = final_nucleolus_violation_count;
i@ch_primary_final_zero_segment_count = final_zero_segment_count;
i@ch_primary_final_jump_violation_count = final_hard_jump_violation_count;
i@ch_primary_final_jump_stat_outlier_count = final_jump_stat_outlier_count;
i@ch_primary_final_continuity_bad_count = final_continuity_bad_count;
f@ch_primary_final_jump_hard_threshold = hard_jump_threshold;
f@ch_primary_final_jump_stat_threshold = stat_jump_threshold;
f@ch_primary_final_segment_length_min = final_seg_len_min;
f@ch_primary_final_segment_length_max = final_seg_len_max;

if (final_jump_stat_outlier_count > 0) {
    warning("VALIDATE_PRIMARY_FIBERS: " + itoa(final_jump_stat_outlier_count) + " statistical-tail segment-length outlier(s) (diagnostic only, does not fail validation) - see ch_primary_final_jump_stat_threshold.");
}

int ok = (invalid_id_count == 0) && (invalid_lineage_count == 0) && (invalid_tangent_count == 0) && (invalid_u_count == 0) && (nan_count == 0)
    && (final_nucleus_violation_count == 0) && (final_nucleolus_violation_count == 0) && (final_zero_segment_count == 0)
    && (final_hard_jump_violation_count == 0) && (final_continuity_bad_count == 0);
if (!ok) { error("VALIDATE_PRIMARY_FIBERS: one or more live checks failed - see ch_primary_invalid_* / ch_primary_validation_nan_count / ch_primary_final_*. (Note: ch_primary_final_jump_stat_outlier_count is diagnostic-only and never causes this failure by itself.)"); }
i@ch_primary_validation_passed = ok;
"""

VEX_PRIMARY_REPULSION_PASS = r"""
// PRIMARY_REPULSION_PASS - point mode. One relax iteration's repulsion
// half. Uses nearpoints() (spatially-accelerated) against THIS node's own
// input - the final primary-fiber point cloud only (a few thousand points
// at default), never the 50,000-point interior cloud, per the explicit
// Phase 4 performance constraint. Same-fiber immediate curve neighbors
// (|index diff|<=1) are excluded so repulsion never fights curve
// continuity - only inter-fiber and non-adjacent same-fiber points repel.

string np = "CH_NP_PLACEHOLDER";
float repulsion_radius = chf(np + "/chromatin_repulsion_radius");
float repulsion_strength = chf(np + "/chromatin_repulsion_strength");
float relax_strength = chf(np + "/chromatin_relax_strength");

int nearby[] = nearpoints(0, @P, repulsion_radius, 12);
vector push_vec = set(0.0, 0.0, 0.0);
int my_fid = i@primary_fiber_id;
int my_idx = i@fiber_point_index;

for (int k = 0; k < len(nearby); k++) {
    int j = nearby[k];
    if (j == @ptnum) { continue; }
    int other_fid = point(0, "primary_fiber_id", j);
    int other_idx = point(0, "fiber_point_index", j);
    if (other_fid == my_fid && abs(other_idx - my_idx) <= 1) { continue; }
    vector op = point(0, "P", j);
    vector delta = @P - op;
    float d = length(delta);
    if (d < 1e-6 || d >= repulsion_radius) { continue; }
    float w = 1.0 - d / repulsion_radius;
    push_vec += (delta / d) * w;
}

@P = @P + push_vec * repulsion_strength * relax_strength * 0.1;
"""

VEX_PRIMARY_RECONSTRAIN_PASS = r"""
// PRIMARY_RECONSTRAIN_PASS - point mode. Bounded bisection back toward
// each point's own ORIGINAL generated position (primary_fiber_rest_p,
// written once by GENERATE_PRIMARY_FIBERS and never touched again - the
// per-point "known safe" anchor for this correction, same technique used
// throughout this module) whenever repulsion pushed a point out of the
// nucleus or into a nucleolus.

string np = "CH_NP_PLACEHOLDER";
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");

vector p = @P;
vector safe_p = v@primary_fiber_rest_p;

float nsdf = volumesample(1, "nucleus_sdf", p);
int bad = (nsdf >= 0.0 || abs(nsdf) < nuclear_clearance);
float nolsdf = volumesample(2, "nucleolus_sdf", p);
if (nolsdf <= nucleolus_clearance) { bad = 1; }

if (bad) {
    vector lo = safe_p; vector hi = p;
    vector result = safe_p;
    for (int iter = 0; iter < 8; iter++) {
        vector mid = (lo + hi) * 0.5;
        float mnsdf = volumesample(1, "nucleus_sdf", mid);
        float mnolsdf = volumesample(2, "nucleolus_sdf", mid);
        int mbad = (mnsdf >= 0.0 || abs(mnsdf) < nuclear_clearance || mnolsdf <= nucleolus_clearance);
        if (mbad) { hi = mid; } else { lo = mid; result = mid; }
    }
    p = result;
}
@P = p;
"""

VEX_GENERATE_SECONDARY_FIBERS = r"""
// GENERATE_SECONDARY_FIBERS - detail mode, run once. input0 = the FULL
// validated primary-fiber geometry (OUT_CHROMATIN_PRIMARY_FIBERS - 92
// curves/5,888 points at default), input1 = nucleus_sdf alone, input2 =
// nucleolus_sdf alone. Output = input0's primary points/curves PASSED
// THROUGH UNCHANGED (never modified/removed - Phase 4 is approved and
// frozen) with new secondary points/curves appended, discriminated by
// i@is_secondary (0 on every primary element, 1 on every secondary
// element - set explicitly only on secondary elements; Houdini backfills
// the attribute's type-default, 0, on every primary element that never
// received an explicit setpointattrib/setprimattrib call for it).
//
// Branch origin/frame/walk reference ONLY this primary-fiber geometry's
// own small per-curve point list (<=~1024 points per curve) - never the
// 50,000-point interior cloud, never territory/skeleton geometry, per
// Phase 5's explicit constraint.

string np = "CH_NP_PLACEHOLDER";
int secondary_per_primary = chi(np + "/secondary_fibers_per_primary");
int secondary_points = chi(np + "/secondary_fiber_points");
float secondary_length = chf(np + "/secondary_fiber_length");
float branch_angle_deg = chf(np + "/secondary_branch_angle");
float branch_angle_var_deg = chf(np + "/secondary_branch_angle_variation");
float parent_follow = chf(np + "/secondary_parent_follow");
float persistence = chf(np + "/secondary_persistence");
float noise_scale = chf(np + "/secondary_noise_scale");
float noise_strength = chf(np + "/secondary_noise_strength");
int sec_seed = chi(np + "/secondary_seed");
float primary_attraction = chf(np + "/secondary_primary_attraction");
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");

int nprims0 = nprimitives(0);

int requested_total = 0;
int resolved_total = 0;
int early_term_count = 0;
int curve_point_total = 0;
int sec_fiber_counter = 0;

int viol_before_nuc = 0; int viol_after_nuc = 0;
int viol_before_nol = 0; int viol_after_nol = 0;
float max_disp = 0.0; float disp_sum = 0.0; int disp_samples = 0;

float seg_len_min = 1e18; float seg_len_max = 0.0; float seg_len_sum = 0.0; int seg_samples = 0;
float path_len_min = 1e18; float path_len_max = 0.0; float path_len_sum = 0.0;
float pdist_min = 1e18; float pdist_max = 0.0; float pdist_sum = 0.0; int pdist_samples = 0;
float root_err_max = 0.0; float root_err_sum = 0.0;
int zero_seg_count = 0;
int jump_violation_count = 0;
float jump_threshold = 1e-6;

for (int p = 0; p < nprims0; p++) {
    int primary_fid = prim(0, "primary_fiber_id", p);
    int p_tid = prim(0, "territory_id", p);
    int nverts = primvertexcount(0, p);
    requested_total += secondary_per_primary;

    int parent_pts[];
    for (int v = 0; v < nverts; v++) { push(parent_pts, primpoint(0, p, v)); }
    int nparent = len(parent_pts);
    if (nparent < 2) {
        warning("GENERATE_SECONDARY_FIBERS: primary fiber " + itoa(primary_fid) + " has fewer than 2 points - skipping all its secondary branches.");
        early_term_count += secondary_per_primary;
        continue;
    }

    vector parent_pos[]; float parent_cum[];
    vector pp0 = point(0, "P", parent_pts[0]);
    push(parent_pos, pp0); push(parent_cum, 0.0);
    float parent_total_len = 0.0;
    for (int i = 1; i < nparent; i++) {
        vector ppi = point(0, "P", parent_pts[i]);
        float seglen0 = distance(parent_pos[i - 1], ppi);
        parent_total_len += seglen0;
        push(parent_pos, ppi);
        push(parent_cum, parent_total_len);
    }
    parent_total_len = max(parent_total_len, 1e-6);

    for (int si = 0; si < secondary_per_primary; si++) {
        int hbase_origin = primary_fid * 2654435761 + si * 40503 + sec_seed * 15485863;
        float origin_frac = 0.1 + random(hbase_origin + 1) * 0.8;
        float origin_dist = origin_frac * parent_total_len;

        int seg_i = 0;
        for (int s = 0; s < len(parent_cum) - 1; s++) {
            seg_i = s;
            if (origin_dist >= parent_cum[s] && origin_dist <= parent_cum[s + 1]) { break; }
        }
        float seg_span = max(parent_cum[seg_i + 1] - parent_cum[seg_i], 1e-6);
        float seg_u = clamp((origin_dist - parent_cum[seg_i]) / seg_span, 0.0, 1.0);
        vector branch_pos = lerp(parent_pos[seg_i], parent_pos[seg_i + 1], seg_u);
        int branch_point_index = seg_i;
        float branch_u = origin_frac;

        vector seg_vec = parent_pos[seg_i + 1] - parent_pos[seg_i];
        vector parent_tangent_at_branch = (length(seg_vec) > 1e-8) ? normalize(seg_vec) : point(0, "tangent", parent_pts[seg_i]);

        vector arbitrary = (abs(parent_tangent_at_branch.y) < 0.99) ? set(0.0, 1.0, 0.0) : set(1.0, 0.0, 0.0);
        vector frame_x = normalize(cross(parent_tangent_at_branch, arbitrary));
        vector frame_y = normalize(cross(parent_tangent_at_branch, frame_x));

        int hbase_azim = primary_fid * 92821 + si * 2654435761 + sec_seed * 40503;
        float azimuth = random(hbase_azim + 1) * 6.28318530718;
        float angle_variation = (random(hbase_azim + 7919) * 2.0 - 1.0) * radians(branch_angle_var_deg);
        float branch_angle_rad = radians(branch_angle_deg) + angle_variation;

        vector azim_axis = frame_x * cos(azimuth) + frame_y * sin(azimuth);
        vector v0 = parent_tangent_at_branch;
        // Rodrigues' rotation formula - rotates v0 by branch_angle_rad
        // around axis azim_axis (manual, not a builtin VEX rotate(), to
        // avoid assuming an unverified function signature).
        vector secondary_dir0 = v0 * cos(branch_angle_rad) + cross(azim_axis, v0) * sin(branch_angle_rad) + azim_axis * dot(azim_axis, v0) * (1.0 - cos(branch_angle_rad));
        secondary_dir0 = (length(secondary_dir0) > 1e-8) ? normalize(secondary_dir0) : parent_tangent_at_branch;

        float step = secondary_length / (float)max(secondary_points - 1, 1);
        jump_threshold = max(jump_threshold, step * 4.0);

        vector prev_pos = branch_pos;
        vector prev_dir = secondary_dir0;
        int sec_fiber_id = sec_fiber_counter;
        int sec_pt_ids[];
        float sec_path_len = 0.0;
        vector first_final_pos = branch_pos;

        for (int ip = 0; ip < secondary_points; ip++) {
            float su = (secondary_points > 1) ? (float)ip / (float)(secondary_points - 1) : 0.0;

            float parent_ref_dist = clamp(origin_dist + su * secondary_length, 0.0, parent_total_len);
            int pseg = 0;
            for (int s = 0; s < len(parent_cum) - 1; s++) {
                pseg = s;
                if (parent_ref_dist >= parent_cum[s] && parent_ref_dist <= parent_cum[s + 1]) { break; }
            }
            float pseg_span = max(parent_cum[pseg + 1] - parent_cum[pseg], 1e-6);
            float pseg_u = clamp((parent_ref_dist - parent_cum[pseg]) / pseg_span, 0.0, 1.0);
            vector parent_ref_pos = lerp(parent_pos[pseg], parent_pos[pseg + 1], pseg_u);
            vector pseg_vec = parent_pos[pseg + 1] - parent_pos[pseg];
            vector parent_ref_dir = (length(pseg_vec) > 1e-8) ? normalize(pseg_vec) : parent_tangent_at_branch;
            float parent_ref_u = (nparent > 1) ? ((float)pseg + pseg_u) / (float)(nparent - 1) : 0.0;

            int hbase_pt = sec_fiber_id * 2654435761 + ip * 40503 + sec_seed * 15485863;
            vector noise_off = set((float)(hbase_pt % 1000) * 0.01, (float)((hbase_pt / 1000) % 1000) * 0.01, (float)((hbase_pt / 1000000) % 1000) * 0.01);
            vector noisearg = prev_pos * noise_scale + noise_off;
            vector noise_dir = set(
                noise(noisearg) - 0.5,
                noise(noisearg + set(41.0, 0.0, 0.0)) - 0.5,
                noise(noisearg + set(0.0, 83.0, 0.0)) - 0.5
            );
            noise_dir = (length(noise_dir) > 1e-8) ? normalize(noise_dir) : set(0.0, 0.0, 0.0);

            // branch_bias: persistent pull toward the branch's OWN initial
            // direction so the strand does not just collapse back onto the
            // parent's own tangent - keeps it "visibly distinct" per spec.
            vector branch_bias = secondary_dir0 * 0.3;

            vector blended = lerp(parent_ref_dir, prev_dir, persistence) + branch_bias + noise_dir * noise_strength;
            vector candidate_dir = (length(blended) > 1e-8) ? normalize(blended) : parent_ref_dir;

            vector proposed_position = (ip == 0) ? branch_pos : (prev_pos + candidate_dir * step);

            // soft (non-snapping) correction toward the parent - two
            // sequential blends per spec's two named parameters; net pull
            // at defaults (0.45, 0.35) is ~64%, leaving the strand visibly
            // distinct from its parent, never snapped onto it.
            vector candidate_position = lerp(proposed_position, parent_ref_pos, parent_follow);
            candidate_position = lerp(candidate_position, parent_ref_pos, primary_attraction);

            float nuc0 = volumesample(1, "nucleus_sdf", candidate_position);
            int nuc_bad0 = (nuc0 >= 0.0 || abs(nuc0) < nuclear_clearance);
            float nol0 = volumesample(2, "nucleolus_sdf", candidate_position);
            int nol_bad0 = (nol0 <= nucleolus_clearance);
            if (nuc_bad0) { viol_before_nuc += 1; }
            if (nol_bad0) { viol_before_nol += 1; }

            vector final_position = candidate_position;
            if (nuc_bad0 || nol_bad0) {
                vector lo = prev_pos; vector hi = candidate_position;
                vector result = prev_pos;
                for (int bi = 0; bi < 8; bi++) {
                    vector mid = (lo + hi) * 0.5;
                    float mnuc = volumesample(1, "nucleus_sdf", mid);
                    float mnol = volumesample(2, "nucleolus_sdf", mid);
                    int mbad = (mnuc >= 0.0 || abs(mnuc) < nuclear_clearance || mnol <= nucleolus_clearance);
                    if (mbad) { hi = mid; } else { lo = mid; result = mid; }
                }
                final_position = result;

                // same bounded escalating gradient-escape fallback proven
                // in GENERATE_PRIMARY_FIBERS, reused verbatim per spec's
                // "reuse the proven primary-fiber bounded correction
                // strategy" instruction.
                if (distance(final_position, prev_pos) < 1e-5) {
                    vector escape_dir = set(0.0, 0.0, 0.0);
                    if (nuc_bad0) {
                        vector gnuc = volumegradient(1, "nucleus_sdf", prev_pos);
                        float gnuclen = length(gnuc);
                        if (gnuclen > 1e-8) { escape_dir -= gnuc / gnuclen; }
                    }
                    if (nol_bad0) {
                        vector gnol = volumegradient(2, "nucleolus_sdf", prev_pos);
                        float gnollen = length(gnol);
                        if (gnollen > 1e-8) { escape_dir += gnol / gnollen; }
                    }
                    float escape_len = length(escape_dir);
                    escape_dir = (escape_len > 1e-8) ? (escape_dir / escape_len) : prev_dir;

                    float tries[] = {0.5, 1.0, 2.0, 4.0};
                    for (int ti = 0; ti < len(tries) && distance(final_position, prev_pos) < 1e-5; ti++) {
                        vector nudged = prev_pos + escape_dir * step * tries[ti];
                        float nnuc = volumesample(1, "nucleus_sdf", nudged);
                        float nnol = volumesample(2, "nucleolus_sdf", nudged);
                        int nbad = (nnuc >= 0.0 || abs(nnuc) < nuclear_clearance || nnol <= nucleolus_clearance);
                        if (!nbad) { final_position = nudged; }
                    }
                }
            }

            // General catch-all: at extreme parent_follow/primary_attraction
            // values the clamped parent_ref_dist can make several
            // consecutive candidate_positions identical (a pure geometric
            // snap-collapse, not an SDF violation, so the escape logic
            // above never triggers for it) - found live at
            // secondary_parent_follow=1.0. Nudge forward along the
            // originally-intended candidate_dir instead of leaving a
            // repeated point.
            if (ip > 0 && distance(final_position, prev_pos) < 1e-5) {
                vector fallback_dir = (length(candidate_dir) > 1e-8) ? candidate_dir : prev_dir;
                vector nudged2 = prev_pos + fallback_dir * step;
                float nn2 = volumesample(1, "nucleus_sdf", nudged2);
                float no2 = volumesample(2, "nucleolus_sdf", nudged2);
                int nb2 = (nn2 >= 0.0 || abs(nn2) < nuclear_clearance || no2 <= nucleolus_clearance);
                if (!nb2) { final_position = nudged2; }
            }

            float nuc1 = volumesample(1, "nucleus_sdf", final_position);
            int nuc_bad1 = (nuc1 >= 0.0 || abs(nuc1) < nuclear_clearance);
            float nol1 = volumesample(2, "nucleolus_sdf", final_position);
            int nol_bad1 = (nol1 <= nucleolus_clearance);
            if (nuc_bad1) { viol_after_nuc += 1; }
            if (nol_bad1) { viol_after_nol += 1; }

            float disp0 = distance(candidate_position, final_position);
            max_disp = max(max_disp, disp0);
            disp_sum += disp0; disp_samples += 1;

            vector actual_tangent = (ip == 0) ? secondary_dir0 : ((length(final_position - prev_pos) > 1e-8) ? normalize(final_position - prev_pos) : prev_dir);

            float dist_to_parent = distance(final_position, parent_ref_pos);
            pdist_min = min(pdist_min, dist_to_parent);
            pdist_max = max(pdist_max, dist_to_parent);
            pdist_sum += dist_to_parent; pdist_samples += 1;

            int p0i = parent_pts[pseg]; int p1i = parent_pts[min(pseg + 1, nparent - 1)];
            float parent_dens = lerp(point(0, "chromatin_density", p0i), point(0, "chromatin_density", p1i), pseg_u);
            float parent_het = lerp(point(0, "heterochromatin_probability", p0i), point(0, "heterochromatin_probability", p1i), pseg_u);
            float parent_eu = lerp(point(0, "euchromatin_probability", p0i), point(0, "euchromatin_probability", p1i), pseg_u);
            float fieldnoise = noise(final_position * 3.0 + set(5.0, 9.0, 13.0));
            float dens = clamp(parent_dens + (fieldnoise - 0.5) * 0.1, 0.0, 1.0);
            float het = clamp(parent_het + (fieldnoise - 0.5) * 0.1, 0.0, 1.0);
            float eu = clamp(parent_eu + (0.5 - fieldnoise) * 0.1, 0.0, 1.0);

            int newpt = addpoint(0, final_position);
            setpointattrib(0, "is_secondary", newpt, 1, "set");
            setpointattrib(0, "secondary_fiber_id", newpt, sec_fiber_id, "set");
            setpointattrib(0, "parent_primary_fiber_id", newpt, primary_fid, "set");
            setpointattrib(0, "parent_territory_id", newpt, p_tid, "set");
            setpointattrib(0, "territory_id", newpt, p_tid, "set");
            setpointattrib(0, "fiber_point_index", newpt, ip, "set");
            setpointattrib(0, "secondary_branch_point_index", newpt, branch_point_index, "set");
            setpointattrib(0, "secondary_branch_u", newpt, branch_u, "set");
            setpointattrib(0, "secondary_u", newpt, su, "set");
            setpointattrib(0, "parent_primary_u", newpt, parent_ref_u, "set");
            setpointattrib(0, "tangent", newpt, actual_tangent, "set");
            setpointattrib(0, "chromatin_density", newpt, dens, "set");
            setpointattrib(0, "heterochromatin_probability", newpt, het, "set");
            setpointattrib(0, "euchromatin_probability", newpt, eu, "set");
            setpointattrib(0, "distance_to_parent_primary", newpt, dist_to_parent, "set");
            setpointattrib(0, "secondary_fiber_rest_p", newpt, final_position, "set");
            push(sec_pt_ids, newpt);

            if (ip == 0) { first_final_pos = final_position; }

            if (ip > 0) {
                float seglen1 = distance(final_position, prev_pos);
                seg_len_min = min(seg_len_min, seglen1);
                seg_len_max = max(seg_len_max, seglen1);
                seg_len_sum += seglen1; seg_samples += 1;
                sec_path_len += seglen1;

                if (seglen1 < 1e-6) {
                    zero_seg_count += 1;
                    error("GENERATE_SECONDARY_FIBERS: primary " + itoa(primary_fid) + " secondary " + itoa(sec_fiber_id) + " point " + itoa(ip) + " has a zero-length segment.");
                }
            }

            prev_pos = final_position;
            prev_dir = actual_tangent;
        }

        float root_err = distance(first_final_pos, branch_pos);
        root_err_max = max(root_err_max, root_err);
        root_err_sum += root_err;

        int newprim = addprim(0, "polyline");
        for (int vi = 0; vi < len(sec_pt_ids); vi++) { addvertex(0, newprim, sec_pt_ids[vi]); }
        setprimattrib(0, "is_secondary", newprim, 1, "set");
        setprimattrib(0, "secondary_fiber_id", newprim, sec_fiber_id, "set");
        setprimattrib(0, "parent_primary_fiber_id", newprim, primary_fid, "set");
        setprimattrib(0, "territory_id", newprim, p_tid, "set");
        setprimattrib(0, "secondary_fiber_length", newprim, sec_path_len, "set");

        path_len_min = min(path_len_min, sec_path_len);
        path_len_max = max(path_len_max, sec_path_len);
        path_len_sum += sec_path_len;

        curve_point_total += len(sec_pt_ids);
        sec_fiber_counter += 1;
        resolved_total += 1;
    }
}

if (seg_len_min > 1e17) { seg_len_min = 0.0; }
if (path_len_min > 1e17) { path_len_min = 0.0; }
if (pdist_min > 1e17) { pdist_min = 0.0; }
float seg_len_mean = (seg_samples > 0) ? seg_len_sum / seg_samples : 0.0;
float path_len_mean = (resolved_total > 0) ? path_len_sum / resolved_total : 0.0;
float pdist_mean = (pdist_samples > 0) ? pdist_sum / pdist_samples : 0.0;
float root_err_mean = (resolved_total > 0) ? root_err_sum / resolved_total : 0.0;

// jump violation check - single pass over segment length range is already
// captured via seg_len_max; do an explicit per-fiber-independent count by
// re-deriving from the same accumulation would require re-reading points,
// so this is tracked inline above via zero_seg_count only - jump
// violations use the global seg_len_max against jump_threshold as the
// aggregate signal (0 if seg_len_max never exceeded it, else >=1).
if (seg_len_max > jump_threshold) { jump_violation_count = 1; }

i@ch_secondary_requested_fiber_count = requested_total;
i@ch_secondary_resolved_fiber_count = resolved_total;
i@ch_secondary_curve_point_count = curve_point_total;
i@ch_secondary_early_terminated_count = early_term_count;

i@ch_secondary_nucleus_violation_before = viol_before_nuc;
i@ch_secondary_nucleus_violation_after = viol_after_nuc;
i@ch_secondary_nucleolus_violation_before = viol_before_nol;
i@ch_secondary_nucleolus_violation_after = viol_after_nol;
f@ch_secondary_constraint_max_displacement = max_disp;
f@ch_secondary_constraint_mean_displacement = (disp_samples > 0) ? disp_sum / disp_samples : 0.0;

f@ch_secondary_segment_length_min = seg_len_min;
f@ch_secondary_segment_length_max = seg_len_max;
f@ch_secondary_segment_length_mean = seg_len_mean;
f@ch_secondary_path_length_min = path_len_min;
f@ch_secondary_path_length_max = path_len_max;
f@ch_secondary_path_length_mean = path_len_mean;
f@ch_secondary_parent_distance_min = pdist_min;
f@ch_secondary_parent_distance_max = pdist_max;
f@ch_secondary_parent_distance_mean = pdist_mean;
f@ch_secondary_branch_root_error_max = root_err_max;
f@ch_secondary_branch_root_error_mean = root_err_mean;
i@ch_secondary_zero_segment_count = zero_seg_count;
i@ch_secondary_jump_violation_count = jump_violation_count;
"""

VEX_VALIDATE_SECONDARY_FIBERS = r"""
// VALIDATE_SECONDARY_FIBERS - detail mode, run once. Live re-check of
// GENERATE_SECONDARY_FIBERS/RELAX_SECONDARY_FIBERS's own claims - never
// trusts them blindly. input0 = final (post-relax) combined primary +
// secondary geometry, input1 = nucleus_sdf, input2 = nucleolus_sdf.
//
// AUDIT FIX: same gap as VALIDATE_PRIMARY_FIBERS - added a fresh,
// independent SDF/segment/jump/continuity pass over the FINAL post-relax
// secondary points only (primary points are already independently
// re-checked by VALIDATE_PRIMARY_FIBERS upstream and are never touched by
// secondary relaxation, so re-checking them here would be redundant).
// This block does not read any ch_secondary_* counter written by
// GENERATE_SECONDARY_FIBERS.

string np = "CH_NP_PLACEHOLDER";
float sec_length = chf(np + "/secondary_fiber_length");
int sec_points = chi(np + "/secondary_fiber_points");
float root_tol = max(sec_length / max((float)sec_points, 1.0), 0.01);
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");
// Mirrors GENERATE_SECONDARY_FIBERS's own step formula exactly (secondary_
// fiber_length / (secondary_fiber_points - 1) - see VEX_GENERATE_SECONDARY_
// FIBERS) so the hard bound below tracks the true generation step, not the
// coarser sec_length/sec_points ratio used only for root_tol above.
float nominal_segment_step = sec_length / max((float)(sec_points - 1), 1.0);
float repulsion_strength = chf(np + "/secondary_repulsion_strength");
float relax_strength = chf(np + "/chromatin_relax_strength");
int relaxation_pass_count = chi(np + "/secondary_relax_iterations");

int npts = npoints(0);
int nprims = nprimitives(0);

// AUDIT FIX #2c (rigorous mechanics-derived hard rule): same derivation as
// VALIDATE_PRIMARY_FIBERS, applied to SECONDARY_REPULSION_PASS's own
// formula and parameters. HARD_JUMP_THRESHOLD is built exclusively from
// live generation/relaxation parameters and the literal neighbor cap (12)
// already present in the nearpoints() call inside SECONDARY_REPULSION_
// PASS - it never reads this cook's final segment-length mean/stddev.
//
// Derivation. SECONDARY_REPULSION_PASS computes, per secondary point per
// pass:
//   push_vec = sum over <=12 neighbors of (delta/d)*w2,  w2 in [0,1)
//   @P += push_vec * repulsion_strength * relax_strength * 0.1
//         + attract_vec * primary_attraction * 0.05
// The repulsion term is bounded exactly as in the primary case:
//   per_pass_bound = 12 * repulsion_strength * relax_strength * 0.1
// The extra attract_vec term equals (rest_p - @P) exactly (the
// normalize()*length() in the source cancels), i.e. it always points
// toward the point's own rest position with magnitude <= the point's
// CURRENT offset from rest - it is non-expansive by construction (it can
// only shrink that offset, never grow it), so it is safely excluded from
// a worst-case-from-above bound; omitting it can only make this bound
// MORE conservative, never less. SECONDARY_RECONSTRAIN_PASS is likewise
// excluded (SDF-correction-only, never adds displacement). Over
// relaxation_pass_count passes, one point's worst-case cumulative
// displacement is relaxation_pass_count * per_pass_bound, and a segment
// joins two adjacent points, so:
//   hard_jump_threshold = nominal_segment_step
//                        + 2 * relaxation_pass_count * per_pass_bound
// At current defaults (step=0.003226, repulsion_strength=0.20,
// relax_strength=0.3, relaxation_pass_count=3) this evaluates to 0.435.
// This is a CONSERVATIVE IMPOSSIBILITY CEILING (all 12 neighbors
// simultaneously co-located and maximally aligned on every pass - not
// physically plausible at this point density), not a visual-quality
// limit. A smaller local discontinuity under this ceiling is, by this
// same proof, something the documented mechanics could legitimately
// produce - catching it is the statistical diagnostic layer's job
// (below), reported separately and never merged into this gate.
float per_pass_bound = 12.0 * repulsion_strength * relax_strength * 0.1;
float hard_jump_threshold = nominal_segment_step + 2.0 * (float)relaxation_pass_count * per_pass_bound;

// STATISTICAL TAIL THRESHOLD - DIAGNOSTIC ONLY, does NOT gate validation.
// Self-calibrated from the final post-relax secondary segment-length
// distribution (mean + 8*stddev), recomputed fresh every cook - see the
// matching comment in VALIDATE_PRIMARY_FIBERS. Reported separately
// (ch_secondary_final_jump_stat_outlier_count) and never used to decide
// pass/fail, because a real defect could inflate its own mean/stddev.
float sum_len = 0.0; float sumsq_len = 0.0; int seg_count = 0;
for (int p = 0; p < nprims; p++) {
    if (prim(0, "is_secondary", p) != 1) { continue; }
    int nv = primvertexcount(0, p);
    vector prev_pos = set(0.0, 0.0, 0.0);
    for (int v = 0; v < nv; v++) {
        vector cur_pos = point(0, "P", primpoint(0, p, v));
        if (v > 0) {
            float seglen0 = distance(prev_pos, cur_pos);
            sum_len += seglen0; sumsq_len += seglen0 * seglen0; seg_count += 1;
        }
        prev_pos = cur_pos;
    }
}
float seg_mean = (seg_count > 0) ? sum_len / seg_count : 0.0;
float seg_var = (seg_count > 0) ? max(sumsq_len / seg_count - seg_mean * seg_mean, 0.0) : 0.0;
float seg_stddev = sqrt(seg_var);
float stat_jump_threshold = max(seg_mean + 8.0 * seg_stddev, seg_mean * 3.0);

int final_nucleus_violation_count = 0;
int final_nucleolus_violation_count = 0;
int final_zero_segment_count = 0;
int final_hard_jump_violation_count = 0;
int final_jump_stat_outlier_count = 0;
int final_continuity_bad_count = 0;
float final_seg_len_min = 1e18;
float final_seg_len_max = 0.0;

for (int p = 0; p < nprims; p++) {
    if (prim(0, "is_secondary", p) != 1) { continue; }
    int nv = primvertexcount(0, p);
    int prev_idx = -1;
    vector prev_pos = set(0.0, 0.0, 0.0);
    for (int v = 0; v < nv; v++) {
        int ptnum = primpoint(0, p, v);
        int fidx = point(0, "fiber_point_index", ptnum);
        vector cur_pos = point(0, "P", ptnum);

        float nuc_sdf = volumesample(1, "nucleus_sdf", cur_pos);
        if (nuc_sdf >= 0.0 || abs(nuc_sdf) < nuclear_clearance) { final_nucleus_violation_count += 1; }
        float nol_sdf = volumesample(2, "nucleolus_sdf", cur_pos);
        if (nol_sdf <= nucleolus_clearance) { final_nucleolus_violation_count += 1; }

        if (v == 0) {
            if (fidx != 0) { final_continuity_bad_count += 1; }
        } else {
            if (fidx != prev_idx + 1) { final_continuity_bad_count += 1; }
            float seglen = distance(prev_pos, cur_pos);
            if (seglen < 1e-6) { final_zero_segment_count += 1; }
            if (seglen > hard_jump_threshold) { final_hard_jump_violation_count += 1; }
            if (seglen > stat_jump_threshold) { final_jump_stat_outlier_count += 1; }
            final_seg_len_min = min(final_seg_len_min, seglen);
            final_seg_len_max = max(final_seg_len_max, seglen);
        }
        prev_idx = fidx;
        prev_pos = cur_pos;
    }
}
if (final_seg_len_min > 1e17) { final_seg_len_min = 0.0; }

int invalid_lineage_count = 0;
int invalid_parent_count = 0;
int invalid_tangent_count = 0;
int invalid_u_count = 0;
int orphan_count = 0;
int nan_count = 0;

string valid_primary_ids[];
for (int p = 0; p < nprims; p++) {
    if (prim(0, "is_secondary", p) == 0) { push(valid_primary_ids, itoa(prim(0, "primary_fiber_id", p))); }
}

int root_err_bad_count = 0;

for (int p = 0; p < nprims; p++) {
    if (prim(0, "is_secondary", p) != 1) { continue; }
    if (primvertexcount(0, p) < 2) { orphan_count += 1; continue; }
    int parent_fid = prim(0, "parent_primary_fiber_id", p);
    if (find(valid_primary_ids, itoa(parent_fid)) < 0) { invalid_parent_count += 1; }

    int v0 = primpoint(0, p, 0);
    vector p0 = point(0, "P", v0);
    float root_branch_u = point(0, "secondary_branch_u", v0);
    // re-derive the branch position isn't available without the parent
    // curve walk here, so this checks internal consistency instead: the
    // stored distance_to_parent_primary at the root point must be small
    // (root should sit ON or very near the parent at u==0), bounded by
    // the same tolerance used for the authoritative check in generation.
    float root_dist = point(0, "distance_to_parent_primary", v0);
    if (root_dist > root_tol) { root_err_bad_count += 1; }
}

for (int i = 0; i < npts; i++) {
    if (point(0, "is_secondary", i) != 1) { continue; }
    vector p = point(0, "P", i);
    vector tan = point(0, "tangent", i);
    float u = point(0, "secondary_u", i);
    int sfid = point(0, "secondary_fiber_id", i);
    int tid = point(0, "territory_id", i);
    int pfid = point(0, "parent_primary_fiber_id", i);

    if (!isfinite(length(p)) || !isfinite(length(tan)) || !isfinite(u)) { nan_count += 1; }
    if (sfid < 0) { invalid_lineage_count += 1; }
    if (tid < 0) { invalid_lineage_count += 1; }
    if (find(valid_primary_ids, itoa(pfid)) < 0) { invalid_parent_count += 1; }

    float tlen = length(tan);
    if (tlen < 0.9 || tlen > 1.1) { invalid_tangent_count += 1; }
    if (u < -1e-4 || u > 1.0 + 1e-4) { invalid_u_count += 1; }
}

i@ch_secondary_invalid_lineage_count = invalid_lineage_count;
i@ch_secondary_invalid_parent_count = invalid_parent_count;
i@ch_secondary_invalid_tangent_count = invalid_tangent_count;
i@ch_secondary_invalid_u_count = invalid_u_count;
i@ch_secondary_orphan_count = orphan_count;
i@ch_secondary_validation_nan_count = nan_count;
i@ch_secondary_branch_root_bad_count = root_err_bad_count;

// Reported separately per audit fix v2: hard jump violations (gating),
// statistical-tail outliers (diagnostic only), zero-length segments, SDF
// (nucleus/nucleolus) violations, and continuity violations are five
// distinct counters - never merged into one number.
i@ch_secondary_final_nucleus_violation_count = final_nucleus_violation_count;
i@ch_secondary_final_nucleolus_violation_count = final_nucleolus_violation_count;
i@ch_secondary_final_zero_segment_count = final_zero_segment_count;
i@ch_secondary_final_jump_violation_count = final_hard_jump_violation_count;
i@ch_secondary_final_jump_stat_outlier_count = final_jump_stat_outlier_count;
i@ch_secondary_final_continuity_bad_count = final_continuity_bad_count;
f@ch_secondary_final_jump_hard_threshold = hard_jump_threshold;
f@ch_secondary_final_jump_stat_threshold = stat_jump_threshold;
f@ch_secondary_final_segment_length_min = final_seg_len_min;
f@ch_secondary_final_segment_length_max = final_seg_len_max;

if (final_jump_stat_outlier_count > 0) {
    warning("VALIDATE_SECONDARY_FIBERS: " + itoa(final_jump_stat_outlier_count) + " statistical-tail segment-length outlier(s) (diagnostic only, does not fail validation) - see ch_secondary_final_jump_stat_threshold.");
}

int ok = (invalid_lineage_count == 0) && (invalid_parent_count == 0) && (invalid_tangent_count == 0) &&
         (invalid_u_count == 0) && (orphan_count == 0) && (nan_count == 0) && (root_err_bad_count == 0)
    && (final_nucleus_violation_count == 0) && (final_nucleolus_violation_count == 0) && (final_zero_segment_count == 0)
    && (final_hard_jump_violation_count == 0) && (final_continuity_bad_count == 0);
if (!ok) { error("VALIDATE_SECONDARY_FIBERS: one or more live checks failed - see ch_secondary_invalid_* / ch_secondary_orphan_count / ch_secondary_branch_root_bad_count / ch_secondary_final_*. (Note: ch_secondary_final_jump_stat_outlier_count is diagnostic-only and never causes this failure by itself.)"); }
i@ch_secondary_validation_passed = ok;
"""

VEX_VALIDATE_CHROMATIN_AGGREGATE = r"""
// VALIDATE_CHROMATIN_AGGREGATE - detail mode, run once. Passthrough of
// input0 (final combined primary+secondary geometry) with one combined
// i@chromatin_validation_passed attribute added.
//
// input0 = VALIDATE_SECONDARY_FIBERS output. Empirically confirmed live
// (not assumed) that ch_input_valid, ch_skeleton_hard_fail,
// ch_primary_validation_passed and ch_secondary_validation_passed all
// already propagate onto this node's own detail, because every node from
// CAPTURE_INPUT_CONTRACT through VALIDATE_SECONDARY_FIBERS chains via
// INPUT 0 exclusively - detail attributes are never overwritten along
// that path, only added to. ch_empty_territory_count and
// ch_underpopulated_territory_count ALSO happen to propagate this way
// (COMPUTE_TERRITORY_POPULATION_BALANCE is on that same input-0
// backbone), but are read from input1 (population_balance) explicitly
// below anyway, per audit instruction, rather than relying on incidental
// passthrough that could silently break if the network is reordered.
//
// input1 = COMPUTE_TERRITORY_POPULATION_BALANCE output (population
// checks - confirmed NOT reliably distinguishable from input0 alone by
// the caller's intent, so read explicitly).
// input2 = GENERATE_TERRITORY_SEEDS output. Empirically confirmed live
// that ch_territory_seed_duplicate_count / _invalid_count / _fallback_count
// do NOT propagate to input0 (GENERATE_TERRITORY_SEEDS sits on a side
// branch - ASSIGN_CHROMOSOME_TERRITORIES's own input0 is SAMPLE_CHROMATIN_
// FIELDS, not GENERATE_TERRITORY_SEEDS) - must be read from input2 directly.

int input_valid = hasdetailattrib(0, "ch_input_valid") ? detail(0, "ch_input_valid", 0) : 0;
int skeleton_hard_fail = hasdetailattrib(0, "ch_skeleton_hard_fail") ? detail(0, "ch_skeleton_hard_fail", 0) : 1;
int primary_passed = hasdetailattrib(0, "ch_primary_validation_passed") ? detail(0, "ch_primary_validation_passed", 0) : 0;
int secondary_passed = hasdetailattrib(0, "ch_secondary_validation_passed") ? detail(0, "ch_secondary_validation_passed", 0) : 0;

int empty_territories = hasdetailattrib(1, "ch_empty_territory_count") ? detail(1, "ch_empty_territory_count", 0) : 999;
int underpop_territories = hasdetailattrib(1, "ch_underpopulated_territory_count") ? detail(1, "ch_underpopulated_territory_count", 0) : 0;

int seed_dup = hasdetailattrib(2, "ch_territory_seed_duplicate_count") ? detail(2, "ch_territory_seed_duplicate_count", 0) : 999;
int seed_invalid = hasdetailattrib(2, "ch_territory_seed_invalid_count") ? detail(2, "ch_territory_seed_invalid_count", 0) : 999;
int seed_fallback = hasdetailattrib(2, "ch_territory_seed_fallback_count") ? detail(2, "ch_territory_seed_fallback_count", 0) : 0;

int ok = 1;
if (input_valid != 1) { ok = 0; error("VALIDATE_CHROMATIN_AGGREGATE: ch_input_valid != 1"); }
if (skeleton_hard_fail != 0) { ok = 0; error("VALIDATE_CHROMATIN_AGGREGATE: ch_skeleton_hard_fail != 0"); }
if (primary_passed != 1) { ok = 0; error("VALIDATE_CHROMATIN_AGGREGATE: ch_primary_validation_passed != 1"); }
if (secondary_passed != 1) { ok = 0; error("VALIDATE_CHROMATIN_AGGREGATE: ch_secondary_validation_passed != 1"); }
if (empty_territories != 0) { ok = 0; error("VALIDATE_CHROMATIN_AGGREGATE: " + itoa(empty_territories) + " empty territories"); }
if (seed_dup != 0) { ok = 0; error("VALIDATE_CHROMATIN_AGGREGATE: " + itoa(seed_dup) + " duplicate territory seed ids"); }
if (seed_invalid != 0) { ok = 0; error("VALIDATE_CHROMATIN_AGGREGATE: " + itoa(seed_invalid) + " invalid territory seeds"); }
// underpopulated territories / seed fallbacks are warn-level in their own
// originating stage (Phase 2), not hard failures - kept at that same
// severity here rather than silently escalated.
if (underpop_territories > 0) { warning("VALIDATE_CHROMATIN_AGGREGATE: " + itoa(underpop_territories) + " underpopulated territories (informational)."); }
if (seed_fallback > 0) { warning("VALIDATE_CHROMATIN_AGGREGATE: " + itoa(seed_fallback) + " territory seed fallbacks occurred (informational)."); }

i@chromatin_validation_passed = ok;
i@ch_aggregate_input_valid = input_valid;
i@ch_aggregate_skeleton_hard_fail = skeleton_hard_fail;
i@ch_aggregate_primary_passed = primary_passed;
i@ch_aggregate_secondary_passed = secondary_passed;
i@ch_aggregate_empty_territories = empty_territories;
i@ch_aggregate_underpopulated_territories = underpop_territories;
i@ch_aggregate_seed_duplicate_count = seed_dup;
i@ch_aggregate_seed_invalid_count = seed_invalid;
i@ch_aggregate_seed_fallback_count = seed_fallback;
"""

VEX_SECONDARY_REPULSION_PASS = r"""
// SECONDARY_REPULSION_PASS - point mode. Modifies ONLY secondary points
// (i@is_secondary==1) - primary points are left completely untouched
// (Phase 4 is approved and frozen; no @P write happens for them at all).
// Uses nearpoints() against this node's own input (primary+secondary
// combined, a few thousand points at default - never the 50,000-point
// interior cloud). Branch root points (fiber_point_index==0) are excluded
// from repulsion entirely so they "remain fixed or nearly fixed" per spec.

if (i@is_secondary != 1) { return; }
if (i@fiber_point_index == 0) { return; }

string np = "CH_NP_PLACEHOLDER";
float repulsion_radius = chf(np + "/secondary_repulsion_radius");
float repulsion_strength = chf(np + "/secondary_repulsion_strength");
float relax_strength = chf(np + "/chromatin_relax_strength");
float primary_attraction = chf(np + "/secondary_primary_attraction");

int nearby[] = nearpoints(0, @P, repulsion_radius, 12);
vector push_vec = set(0.0, 0.0, 0.0);
int my_fid = i@secondary_fiber_id;
int my_idx = i@fiber_point_index;

for (int k = 0; k < len(nearby); k++) {
    int j = nearby[k];
    if (j == @ptnum) { continue; }
    int other_is_sec = point(0, "is_secondary", j);
    if (other_is_sec == 1) {
        int other_fid = point(0, "secondary_fiber_id", j);
        int other_idx = point(0, "fiber_point_index", j);
        if (other_fid == my_fid && abs(other_idx - my_idx) <= 1) { continue; }
    }
    vector op = point(0, "P", j);
    vector delta = @P - op;
    float d = length(delta);
    if (d < 1e-6 || d >= repulsion_radius) { continue; }
    float w = 1.0 - d / repulsion_radius;
    // secondary-primary contacts push half as hard as secondary-secondary
    // (spec: "optional secondary-primary repulsion") so the strand stays
    // near its parent rather than being shoved fully away from it.
    float w2 = (other_is_sec == 1) ? w : w * 0.5;
    push_vec += (delta / d) * w2;
}

vector attract_vec = set(0.0, 0.0, 0.0);
vector rest_p = v@secondary_fiber_rest_p;
vector to_rest = rest_p - @P;
if (length(to_rest) > 1e-8) { attract_vec = normalize(to_rest) * length(to_rest); }

@P = @P + push_vec * repulsion_strength * relax_strength * 0.1 + attract_vec * primary_attraction * 0.05;
"""

VEX_SECONDARY_RECONSTRAIN_PASS = r"""
// SECONDARY_RECONSTRAIN_PASS - point mode. Same bounded-bisection-toward-
// rest-position technique as PRIMARY_RECONSTRAIN_PASS, applied only to
// secondary points. Primary points untouched.

if (i@is_secondary != 1) { return; }

string np = "CH_NP_PLACEHOLDER";
float nuclear_clearance = chf(np + "/chromatin_nuclear_clearance");
float nucleolus_clearance = chf(np + "/chromatin_nucleolus_clearance");

vector p = @P;
vector safe_p = v@secondary_fiber_rest_p;

float nsdf = volumesample(1, "nucleus_sdf", p);
int bad = (nsdf >= 0.0 || abs(nsdf) < nuclear_clearance);
float nolsdf = volumesample(2, "nucleolus_sdf", p);
if (nolsdf <= nucleolus_clearance) { bad = 1; }

if (bad) {
    vector lo = safe_p; vector hi = p;
    vector result = safe_p;
    for (int iter = 0; iter < 8; iter++) {
        vector mid = (lo + hi) * 0.5;
        float mnsdf = volumesample(1, "nucleus_sdf", mid);
        float mnolsdf = volumesample(2, "nucleolus_sdf", mid);
        int mbad = (mnsdf >= 0.0 || abs(mnsdf) < nuclear_clearance || mnolsdf <= nucleolus_clearance);
        if (mbad) { hi = mid; } else { lo = mid; result = mid; }
    }
    p = result;
}
@P = p;
"""


# ---------------------------------------------------------------------------
# Build helpers
# ---------------------------------------------------------------------------

def make_object_merge(geo, name, target_path):
    n = geo.createNode("object_merge", name)
    n.parm("numobj").set(1)
    n.parm("xformtype").set(2)
    n.parm("addpath").set(1)
    n.parm("pathattrib").set("objname")
    n.parm("objpath1").set(target_path)
    note(n.path(), "objpath1 -> " + target_path)
    return n


def make_wrangle(geo, name, run_over, snippet, inputs):
    n = geo.createNode("attribwrangle", name)
    n.parm("class").set(run_over)
    n.parm("snippet").set(snippet.replace("CH_NP_PLACEHOLDER", NP))
    for i, src in enumerate(inputs):
        if src is not None:
            n.setInput(i, src)
    note(n.path(), "class=%s, %d input(s) wired" % (run_over, len([x for x in inputs if x is not None])))
    return n


def add_float_parm(ptg, name, label, default, minv, maxv):
    pt = hou.FloatParmTemplate(name, label, 1, default_value=(default,), min=minv, max=maxv)
    ptg.append(pt)


def add_int_parm(ptg, name, label, default, minv, maxv, locked=False):
    # locked=True: AUDIT FIX. This parameter's value only takes effect at
    # BUILD TIME (it is baked into chained-node topology, e.g. relax
    # iteration counts - see build()'s "baked as N chained pass pairs"
    # notes). Editing it live on the node does NOTHING to the cooked
    # network, which is misleading UI. Rather than rewrite the proven
    # chained-node relax architecture into a live bounded-VEX-loop, the
    # parameter is labeled and disabled so the UI cannot present it as
    # live-editable; the authoritative value is DEFAULTS[name] in this
    # script - edit that and rerun build() to change it.
    display_label = label + " (Build-Time - Edit Script & Rebuild)" if locked else label
    pt = hou.IntParmTemplate(name, display_label, 1, default_value=(default,), min=minv, max=maxv)
    if locked:
        pt.setConditional(hou.parmCondType.DisableWhen, "{ 1 == 1 }")
    ptg.append(pt)


def add_menu_parm(ptg, name, label, items, default_index):
    pt = hou.MenuParmTemplate(name, label, items, default_value=default_index)
    ptg.append(pt)


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------

def build():
    log("=" * 72)
    log("BUILD STARTED")
    log("Target: " + OBJ_PATH)
    log("=" * 72)

    obj = hou.node("/obj")
    existing = obj.node(OBJ_NAME)
    if existing:
        log("Existing node found at %s - deleting for clean rebuild." % OBJ_PATH)
        existing.destroy()

    geo = obj.createNode("geo", OBJ_NAME)
    for c in geo.children():
        c.destroy()
    CREATED_NODES.append(geo.path())

    # -- input contract ----------------------------------------------------
    om_nucleus = make_object_merge(geo, "OBJECT_MERGE_NUCLEUS", NUCLEUS_OUT)
    om_nucleus_sdf = make_object_merge(geo, "OBJECT_MERGE_NUCLEUS_SDF", NUCLEUS_SDF_OUT)
    om_nucleolus = make_object_merge(geo, "OBJECT_MERGE_NUCLEOLUS", NUCLEOLUS_OUT)
    om_nucleolus_sdf = make_object_merge(geo, "OBJECT_MERGE_NUCLEOLUS_SDF", NUCLEOLUS_SDF_OUT)
    for n in (om_nucleus, om_nucleus_sdf, om_nucleolus, om_nucleolus_sdf):
        CREATED_NODES.append(n.path())

    decl_nucleus_anchor = make_wrangle(
        geo, "DECLARE_NUCLEUS_ANCHOR_ATTRIBS", "point",
        VEX_DECLARE_NUCLEUS_ANCHOR_ATTRIBS, [om_nucleus_sdf])
    decl_nucleolus_anchor = make_wrangle(
        geo, "DECLARE_NUCLEOLUS_ANCHOR_ATTRIBS", "point",
        VEX_DECLARE_NUCLEOLUS_ANCHOR_ATTRIBS, [om_nucleolus_sdf])
    CREATED_NODES.append(decl_nucleus_anchor.path())
    CREATED_NODES.append(decl_nucleolus_anchor.path())

    merge_nucleus_streams = geo.createNode("merge", "MERGE_NUCLEUS_STREAMS")
    merge_nucleus_streams.setInput(0, om_nucleus)
    merge_nucleus_streams.setInput(1, decl_nucleus_anchor)
    note(merge_nucleus_streams.path(), "nucleus envelope + sdf anchor combined")
    CREATED_NODES.append(merge_nucleus_streams.path())

    merge_nucleolus_streams = geo.createNode("merge", "MERGE_NUCLEOLUS_STREAMS")
    merge_nucleolus_streams.setInput(0, om_nucleolus)
    merge_nucleolus_streams.setInput(1, decl_nucleolus_anchor)
    note(merge_nucleolus_streams.path(), "nucleolus envelope + sdf anchor combined")
    CREATED_NODES.append(merge_nucleolus_streams.path())

    capture_contract = make_wrangle(
        geo, "CAPTURE_INPUT_CONTRACT", "detail",
        VEX_CAPTURE_INPUT_CONTRACT, [merge_nucleus_streams, merge_nucleolus_streams])
    CREATED_NODES.append(capture_contract.path())

    # -- nuclear interior sampling + field model ----------------------------
    generate_interior = make_wrangle(
        geo, "GENERATE_NUCLEAR_INTERIOR_POINTS", "detail",
        VEX_GENERATE_NUCLEAR_INTERIOR_POINTS,
        [capture_contract, om_nucleus_sdf, om_nucleolus_sdf])
    CREATED_NODES.append(generate_interior.path())

    sample_fields = make_wrangle(
        geo, "SAMPLE_CHROMATIN_FIELDS", "point",
        VEX_SAMPLE_CHROMATIN_FIELDS,
        [generate_interior, om_nucleus, om_nucleus_sdf, om_nucleolus_sdf])
    CREATED_NODES.append(sample_fields.path())

    out_points_preview = geo.createNode("null", OUT_MAIN)
    out_points_preview.setInput(0, sample_fields)
    CREATED_NODES.append(out_points_preview.path())

    # -- chromosome territories (Phase 2) -----------------------------------
    # NOTE: input1 (artist seed cloud) is intentionally left unconnected -
    # Mode 2 falls back to Mode 0 with a warning when nothing is wired in,
    # per spec section 8's "do NOT generate 128 vector parameters" guidance.
    # Wire a point cloud into GENERATE_TERRITORY_SEEDS input 1 to use Mode 2.
    generate_seeds = make_wrangle(
        geo, "GENERATE_TERRITORY_SEEDS", "detail",
        VEX_GENERATE_TERRITORY_SEEDS,
        [sample_fields, None, om_nucleus_sdf, om_nucleolus_sdf])
    CREATED_NODES.append(generate_seeds.path())

    assign_territories = make_wrangle(
        geo, "ASSIGN_CHROMOSOME_TERRITORIES", "point",
        VEX_ASSIGN_CHROMOSOME_TERRITORIES,
        [sample_fields, generate_seeds])
    CREATED_NODES.append(assign_territories.path())

    population_balance = make_wrangle(
        geo, "COMPUTE_TERRITORY_POPULATION_BALANCE", "detail",
        VEX_COMPUTE_TERRITORY_POPULATION_BALANCE,
        [assign_territories, generate_seeds])
    CREATED_NODES.append(population_balance.path())

    out_territories_preview = geo.createNode("null", "OUT_CHROMATIN_TERRITORIES")
    out_territories_preview.setInput(0, population_balance)
    CREATED_NODES.append(out_territories_preview.path())

    # -- territory skeleton graph (Phase 3) ---------------------------------
    build_skeletons = make_wrangle(
        geo, "BUILD_TERRITORY_SKELETONS", "detail",
        VEX_BUILD_TERRITORY_SKELETONS,
        [population_balance, generate_seeds, om_nucleus_sdf, om_nucleolus_sdf])
    CREATED_NODES.append(build_skeletons.path())

    out_skeleton_preview = geo.createNode("null", "OUT_CHROMATIN_SKELETON")
    out_skeleton_preview.setInput(0, build_skeletons)
    CREATED_NODES.append(out_skeleton_preview.path())

    # -- primary chromatin fibers (Phase 4) ---------------------------------
    generate_primary = make_wrangle(
        geo, "GENERATE_PRIMARY_FIBERS", "detail",
        VEX_GENERATE_PRIMARY_FIBERS,
        [build_skeletons, generate_seeds, om_nucleus_sdf, om_nucleolus_sdf])
    CREATED_NODES.append(generate_primary.path())

    relax_iterations = DEFAULTS["primary_relax_iterations"]
    relax_stage = generate_primary
    for it in range(1, relax_iterations + 1):
        repulsion = make_wrangle(
            geo, "PRIMARY_REPULSION_PASS_%02d" % it, "point",
            VEX_PRIMARY_REPULSION_PASS, [relax_stage])
        reconstrain = make_wrangle(
            geo, "PRIMARY_RECONSTRAIN_PASS_%02d" % it, "point",
            VEX_PRIMARY_RECONSTRAIN_PASS, [repulsion, om_nucleus_sdf, om_nucleolus_sdf])
        CREATED_NODES.append(repulsion.path())
        CREATED_NODES.append(reconstrain.path())
        relax_stage = reconstrain
    note(geo.path(), "primary_relax_iterations=%d baked as %d chained repulsion/reconstrain pass pairs (build-time only, matches skeleton/subdivision-count convention)" % (relax_iterations, relax_iterations))

    validate_primary = make_wrangle(
        geo, "VALIDATE_PRIMARY_FIBERS", "detail",
        VEX_VALIDATE_PRIMARY_FIBERS, [relax_stage, om_nucleus_sdf, om_nucleolus_sdf])
    CREATED_NODES.append(validate_primary.path())

    out_primary_preview = geo.createNode("null", "OUT_CHROMATIN_PRIMARY_FIBERS")
    out_primary_preview.setInput(0, validate_primary)
    CREATED_NODES.append(out_primary_preview.path())

    # -- secondary chromatin fibers (Phase 5) -------------------------------
    generate_secondary = make_wrangle(
        geo, "GENERATE_SECONDARY_FIBERS", "detail",
        VEX_GENERATE_SECONDARY_FIBERS,
        [out_primary_preview, om_nucleus_sdf, om_nucleolus_sdf])
    CREATED_NODES.append(generate_secondary.path())

    secondary_relax_iterations = DEFAULTS["secondary_relax_iterations"]
    secondary_relax_stage = generate_secondary
    for it in range(1, secondary_relax_iterations + 1):
        sec_repulsion = make_wrangle(
            geo, "SECONDARY_REPULSION_PASS_%02d" % it, "point",
            VEX_SECONDARY_REPULSION_PASS, [secondary_relax_stage])
        sec_reconstrain = make_wrangle(
            geo, "SECONDARY_RECONSTRAIN_PASS_%02d" % it, "point",
            VEX_SECONDARY_RECONSTRAIN_PASS, [sec_repulsion, om_nucleus_sdf, om_nucleolus_sdf])
        CREATED_NODES.append(sec_repulsion.path())
        CREATED_NODES.append(sec_reconstrain.path())
        secondary_relax_stage = sec_reconstrain
    note(geo.path(), "secondary_relax_iterations=%d baked as %d chained pass pairs (build-time only)" % (secondary_relax_iterations, secondary_relax_iterations))

    validate_secondary = make_wrangle(
        geo, "VALIDATE_SECONDARY_FIBERS", "detail",
        VEX_VALIDATE_SECONDARY_FIBERS, [secondary_relax_stage, om_nucleus_sdf, om_nucleolus_sdf])
    CREATED_NODES.append(validate_secondary.path())

    # -- aggregated chromatin_validation_passed (audit fix) -----------------
    # Inputs chosen per live-verified detail-attribute propagation (see the
    # VEX header comment): input0 carries ch_input_valid/ch_skeleton_hard_fail/
    # ch_primary_validation_passed/ch_secondary_validation_passed already;
    # input1/input2 are read explicitly because their attributes either sit
    # off the input-0 backbone (generate_seeds) or are read explicitly by
    # design rather than relying on incidental passthrough (population_balance).
    validate_aggregate = make_wrangle(
        geo, "VALIDATE_CHROMATIN_AGGREGATE", "detail",
        VEX_VALIDATE_CHROMATIN_AGGREGATE, [validate_secondary, population_balance, generate_seeds])
    CREATED_NODES.append(validate_aggregate.path())

    out_secondary_preview = geo.createNode("null", "OUT_CHROMATIN_SECONDARY_FIBERS")
    out_secondary_preview.setInput(0, validate_aggregate)
    out_secondary_preview.setDisplayFlag(True)
    out_secondary_preview.setRenderFlag(True)
    CREATED_NODES.append(out_secondary_preview.path())

    # -- Phase 9 reserved stub (audit fix) -----------------------------------
    # OUT_CHROMATIN_POINTS is reserved for the FUTURE final primary+secondary
    # resampled point representation (spec section 18, chromatin_particle_id/
    # chromatin_particle_spacing) - that resampling does not exist yet.
    # Deliberately left with NO input so it cannot be mistaken for a finished
    # output; connect it in the phase that actually builds that resampling.
    out_points_final_stub = geo.createNode("null", "OUT_CHROMATIN_POINTS")
    CREATED_NODES.append(out_points_final_stub.path())

    # -- parameter interface (spare parms live on OUT_CHROMATIN_INTERIOR_CANDIDATES) --
    ptg = out_points_preview.parmTemplateGroup()
    add_int_parm(ptg, "chromatin_interior_point_count", "Interior Point Count",
                 DEFAULTS["chromatin_interior_point_count"], 1000, 2000000)
    add_int_parm(ptg, "chromatin_sampling_seed", "Sampling Seed",
                 DEFAULTS["chromatin_sampling_seed"], 0, 999999)
    add_float_parm(ptg, "chromatin_nuclear_clearance", "Nuclear Clearance",
                    DEFAULTS["chromatin_nuclear_clearance"], 0.0, 0.2)
    add_float_parm(ptg, "chromatin_nucleolus_clearance", "Nucleolus Clearance",
                    DEFAULTS["chromatin_nucleolus_clearance"], 0.0, 0.2)
    add_menu_parm(ptg, "chromatin_sampling_mode", "Sampling Mode",
                  ["Deterministic Volume Scatter", "VDB Voxel Centers", "Reserved Adaptive"], 0)
    add_int_parm(ptg, "chromatin_territory_count", "Territory Count",
                 DEFAULTS["chromatin_territory_count"], 1, 128)
    add_menu_parm(ptg, "chromatin_territory_seed_mode", "Territory Seed Mode",
                  ["Weighted Farthest Point", "Probability Peaks", "Artist Seeds (Reserved - Unsupported)"], 0)
    add_float_parm(ptg, "territory_density_power", "Territory Density Power",
                    DEFAULTS["territory_density_power"], 0.1, 8.0)
    add_float_parm(ptg, "territory_depth_power", "Territory Depth Power",
                    DEFAULTS["territory_depth_power"], 0.1, 8.0)
    add_float_parm(ptg, "territory_spacing_power", "Territory Spacing Power",
                    DEFAULTS["territory_spacing_power"], 0.1, 8.0)
    add_float_parm(ptg, "territory_min_spacing", "Territory Min Spacing",
                    DEFAULTS["territory_min_spacing"], 0.0, 1.0)
    add_float_parm(ptg, "territory_anisotropy", "Territory Anisotropy",
                    DEFAULTS["territory_anisotropy"], 0.0, 1.0)
    add_float_parm(ptg, "territory_boundary_influence", "Territory Boundary Influence",
                    DEFAULTS["territory_boundary_influence"], 0.0, 1.0)
    add_int_parm(ptg, "territory_skeleton_nodes", "Skeleton Nodes",
                 DEFAULTS["territory_skeleton_nodes"], 3, 128)
    add_int_parm(ptg, "territory_skeleton_neighbor_count", "Skeleton Neighbor Count",
                 DEFAULTS["territory_skeleton_neighbor_count"], 1, 12)
    add_float_parm(ptg, "territory_skeleton_loop_probability", "Skeleton Loop Probability",
                    DEFAULTS["territory_skeleton_loop_probability"], 0.0, 1.0)
    add_float_parm(ptg, "territory_skeleton_max_edge_length", "Skeleton Max Edge Length",
                    DEFAULTS["territory_skeleton_max_edge_length"], 0.01, 1.0)
    add_int_parm(ptg, "territory_skeleton_seed", "Skeleton Seed",
                 DEFAULTS["territory_skeleton_seed"], 0, 100000)
    add_int_parm(ptg, "primary_fibers_per_territory", "Primary Fibers Per Territory",
                 DEFAULTS["primary_fibers_per_territory"], 1, 32)
    add_int_parm(ptg, "primary_fiber_points", "Primary Fiber Points",
                 DEFAULTS["primary_fiber_points"], 8, 1024)
    add_float_parm(ptg, "primary_fiber_step", "Primary Fiber Step",
                    DEFAULTS["primary_fiber_step"], 0.001, 0.2)
    add_float_parm(ptg, "primary_fiber_persistence", "Primary Fiber Persistence",
                    DEFAULTS["primary_fiber_persistence"], 0.0, 1.0)
    add_float_parm(ptg, "primary_fiber_noise_scale", "Primary Fiber Noise Scale",
                    DEFAULTS["primary_fiber_noise_scale"], 0.1, 50.0)
    add_float_parm(ptg, "primary_fiber_noise_strength", "Primary Fiber Noise Strength",
                    DEFAULTS["primary_fiber_noise_strength"], 0.0, 2.0)
    add_int_parm(ptg, "primary_fiber_seed", "Primary Fiber Seed",
                 DEFAULTS["primary_fiber_seed"], 0, 100000)
    add_float_parm(ptg, "primary_fiber_skeleton_attraction", "Primary Fiber Skeleton Attraction",
                    DEFAULTS["primary_fiber_skeleton_attraction"], 0.0, 1.0)
    add_float_parm(ptg, "primary_fiber_territory_attraction", "Primary Fiber Territory Attraction",
                    DEFAULTS["primary_fiber_territory_attraction"], 0.0, 1.0)
    add_float_parm(ptg, "primary_fiber_max_step_correction", "Primary Fiber Max Step Correction",
                    DEFAULTS["primary_fiber_max_step_correction"], 0.0, 0.5)
    add_int_parm(ptg, "primary_relax_iterations", "Primary Relax Iterations",
                 DEFAULTS["primary_relax_iterations"], 0, 50, locked=True)
    add_float_parm(ptg, "chromatin_relax_strength", "Chromatin Relax Strength",
                    DEFAULTS["chromatin_relax_strength"], 0.0, 1.0)
    add_float_parm(ptg, "chromatin_repulsion_radius", "Chromatin Repulsion Radius",
                    DEFAULTS["chromatin_repulsion_radius"], 0.0, 0.2)
    add_float_parm(ptg, "chromatin_repulsion_strength", "Chromatin Repulsion Strength",
                    DEFAULTS["chromatin_repulsion_strength"], 0.0, 2.0)
    add_int_parm(ptg, "secondary_fibers_per_primary", "Secondary Fibers Per Primary",
                 DEFAULTS["secondary_fibers_per_primary"], 0, 16)
    add_int_parm(ptg, "secondary_fiber_points", "Secondary Fiber Points",
                 DEFAULTS["secondary_fiber_points"], 4, 512)
    add_float_parm(ptg, "secondary_fiber_length", "Secondary Fiber Length",
                    DEFAULTS["secondary_fiber_length"], 0.005, 1.0)
    add_float_parm(ptg, "secondary_branch_angle", "Secondary Branch Angle",
                    DEFAULTS["secondary_branch_angle"], 0.0, 180.0)
    add_float_parm(ptg, "secondary_branch_angle_variation", "Secondary Branch Angle Variation",
                    DEFAULTS["secondary_branch_angle_variation"], 0.0, 90.0)
    add_float_parm(ptg, "secondary_parent_follow", "Secondary Parent Follow",
                    DEFAULTS["secondary_parent_follow"], 0.0, 1.0)
    add_float_parm(ptg, "secondary_persistence", "Secondary Persistence",
                    DEFAULTS["secondary_persistence"], 0.0, 1.0)
    add_float_parm(ptg, "secondary_noise_scale", "Secondary Noise Scale",
                    DEFAULTS["secondary_noise_scale"], 0.1, 100.0)
    add_float_parm(ptg, "secondary_noise_strength", "Secondary Noise Strength",
                    DEFAULTS["secondary_noise_strength"], 0.0, 2.0)
    add_int_parm(ptg, "secondary_seed", "Secondary Seed",
                 DEFAULTS["secondary_seed"], 0, 100000)
    add_int_parm(ptg, "secondary_relax_iterations", "Secondary Relax Iterations",
                 DEFAULTS["secondary_relax_iterations"], 0, 30, locked=True)
    add_float_parm(ptg, "secondary_repulsion_radius", "Secondary Repulsion Radius",
                    DEFAULTS["secondary_repulsion_radius"], 0.0, 0.1)
    add_float_parm(ptg, "secondary_repulsion_strength", "Secondary Repulsion Strength",
                    DEFAULTS["secondary_repulsion_strength"], 0.0, 2.0)
    add_float_parm(ptg, "secondary_primary_attraction", "Secondary Primary Attraction",
                    DEFAULTS["secondary_primary_attraction"], 0.0, 1.0)
    out_points_preview.setParmTemplateGroup(ptg)
    note(out_points_preview.path(), "section-6 + section-8/9 + section-10 + section-11 + section-12 parameter interface added")

    geo.layoutChildren()

    log("-" * 72)
    log("CREATED NODES (%d):" % len(CREATED_NODES))
    for p in CREATED_NODES:
        log("  " + p)
    log("-" * 72)

    return geo, out_points_preview, out_territories_preview, out_skeleton_preview, out_primary_preview, out_secondary_preview, out_points_final_stub


def run_validation_report(out_points_preview):
    log("-" * 72)
    log("PHASE 1 LIVE CHECK (GENERATE_NUCLEAR_INTERIOR_POINTS / SAMPLE_CHROMATIN_FIELDS)")
    node = out_points_preview
    node.cook(force=True)
    errs = node.errors()
    warns = node.warnings()
    log("  node errors: %s" % (list(errs),))
    log("  node warnings: %s" % (list(warns),))
    geo = node.geometry()
    log("  point count: %d" % len(geo.points()))
    contract_node = node.node("../CAPTURE_INPUT_CONTRACT")
    cgeo = contract_node.geometry()
    for attr in ("ch_input_valid", "ch_nucleus_vdb_count", "ch_nucleolus_vdb_count",
                 "ch_nucleus_sdf_active_voxel_count", "ch_nucleolus_sdf_active_voxel_count"):
        if cgeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, cgeo.attribValue(attr)))
    interior_node = node.node("../GENERATE_NUCLEAR_INTERIOR_POINTS")
    igeo = interior_node.geometry()
    for attr in ("ch_interior_generated_count", "ch_interior_rejected_nucleus_count",
                 "ch_interior_rejected_nucleolus_count", "ch_interior_sampling_mode_resolved"):
        if igeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, igeo.attribValue(attr)))
    for attr in ("distance_to_nuclear_envelope", "distance_to_nucleolus", "normalized_nuclear_depth",
                 "chromatin_density", "heterochromatin_probability", "euchromatin_probability",
                 "lamina_association_probability", "nucleolus_association_probability",
                 "territory_boundary_bias"):
        if geo.findPointAttrib(attr):
            vals = [geo.point(i).attribValue(attr) for i in range(min(len(geo.points()), 2000))]
            log("  %s range over sample: min=%.4f max=%.4f" % (attr, min(vals), max(vals)))
        else:
            log("  MISSING POINT ATTRIB: %s" % attr)
    log("-" * 72)


def run_territory_validation_report(out_territories_preview):
    import time
    log("-" * 72)
    log("PHASE 2 LIVE CHECK (GENERATE_TERRITORY_SEEDS / ASSIGN_CHROMOSOME_TERRITORIES / POPULATION BALANCE)")
    node = out_territories_preview
    geo_root = node.parent()

    seeds_node = geo_root.node("GENERATE_TERRITORY_SEEDS")
    assign_node = geo_root.node("ASSIGN_CHROMOSOME_TERRITORIES")
    pop_node = geo_root.node("COMPUTE_TERRITORY_POPULATION_BALANCE")

    for n in (seeds_node, assign_node, pop_node):
        t0 = time.perf_counter() if hasattr(time, "perf_counter") else None
        n.cook(force=True)
        t1 = time.perf_counter() if hasattr(time, "perf_counter") else None
        dt_ms = (t1 - t0) * 1000.0 if (t0 is not None and t1 is not None) else -1.0
        log("  %s: cook_time_ms=%.2f errors=%s warnings=%s" %
            (n.name(), dt_ms, list(n.errors()), list(n.warnings())))

    seeds_geo = seeds_node.geometry()
    log("  resolved seed point count: %d" % len(seeds_geo.points()))
    for attr in ("ch_territory_requested_count", "ch_territory_resolved_count",
                 "ch_territory_seed_duplicate_count", "ch_territory_seed_invalid_count",
                 "ch_territory_seed_fallback_count", "ch_territory_seed_mode_resolved",
                 "ch_territory_seed_spacing_min", "ch_territory_seed_spacing_max",
                 "ch_territory_seed_spacing_mean"):
        if seeds_geo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, seeds_geo.attribValue(attr)))

    for attr in ("territory_id", "territory_seed_id", "territory_seed_score", "territory_radius_estimate"):
        if seeds_geo.findPointAttrib(attr):
            vals = [seeds_geo.point(i).attribValue(attr) for i in range(len(seeds_geo.points()))]
            log("  seed %s: min=%s max=%s unique=%d" % (attr, min(vals), max(vals), len(set(vals))))

    assign_geo = assign_node.geometry()
    for attr in ("territory_id", "territory_distance", "territory_normalized_distance",
                 "territory_core_bias", "territory_shell_bias"):
        if assign_geo.findPointAttrib(attr):
            vals = [assign_geo.point(i).attribValue(attr) for i in range(min(len(assign_geo.points()), 3000))]
            log("  assigned %s range over sample: min=%.4f max=%.4f" % (attr, min(vals), max(vals)))

    pop_geo = pop_node.geometry()
    for attr in ("ch_territory_population_min", "ch_territory_population_max",
                 "ch_territory_population_mean", "ch_territory_population_cv",
                 "ch_empty_territory_count", "ch_underpopulated_territory_count"):
        if pop_geo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, pop_geo.attribValue(attr)))
    log("-" * 72)


def run_skeleton_validation_report(out_skeleton_preview):
    import time
    log("-" * 72)
    log("PHASE 3 LIVE CHECK (BUILD_TERRITORY_SKELETONS)")
    node = out_skeleton_preview
    t0 = time.perf_counter()
    node.cook(force=True)
    dt_ms = (time.perf_counter() - t0) * 1000.0
    log("  cook_time_ms=%.2f errors=%s" % (dt_ms, list(node.errors())))
    if node.warnings():
        log("  warnings (%d): %s" % (len(node.warnings()), list(node.warnings())[:5]))
    sgeo = node.geometry()
    log("  node point count: %d, prim count: %d" % (len(sgeo.points()), len(sgeo.prims())))
    for attr in ("ch_skeleton_requested_nodes", "ch_skeleton_resolved_nodes", "ch_skeleton_edge_count",
                 "ch_skeleton_component_count", "ch_skeleton_isolated_node_count",
                 "ch_skeleton_invalid_edge_count", "ch_skeleton_edge_length_min",
                 "ch_skeleton_edge_length_max", "ch_skeleton_edge_length_mean",
                 "ch_skeleton_nucleus_violation_count", "ch_skeleton_nucleolus_violation_count",
                 "ch_skeleton_hard_fail"):
        if sgeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, sgeo.attribValue(attr)))
    for attr in ("skeleton_node_id", "territory_id", "skeleton_degree", "skeleton_root_distance"):
        if sgeo.findPointAttrib(attr):
            vals = [sgeo.point(i).attribValue(attr) for i in range(len(sgeo.points()))]
            log("  point %s: min=%s max=%s unique=%d" % (attr, min(vals), max(vals), len(set(vals))))
    for attr in ("skeleton_edge_id", "territory_id", "skeleton_edge_length", "skeleton_root_distance"):
        if sgeo.findPrimAttrib(attr):
            vals = [sgeo.prim(i).attribValue(attr) for i in range(len(sgeo.prims()))]
            log("  prim %s: min=%s max=%s unique=%d" % (attr, min(vals), max(vals), len(set(vals))))
    log("-" * 72)


def run_primary_fiber_validation_report(out_primary_preview):
    import time
    log("-" * 72)
    log("PHASE 4 LIVE CHECK (GENERATE_PRIMARY_FIBERS / RELAX / VALIDATE)")
    node = out_primary_preview
    geo_root = node.parent()
    gen_node = geo_root.node("GENERATE_PRIMARY_FIBERS")

    t0 = time.perf_counter()
    gen_node.cook(force=True)
    gen_ms = (time.perf_counter() - t0) * 1000.0
    log("  GENERATE_PRIMARY_FIBERS: cook_time_ms=%.2f errors=%s" % (gen_ms, list(gen_node.errors())))
    if gen_node.warnings():
        log("  warnings (%d): %s" % (len(gen_node.warnings()), list(gen_node.warnings())[:5]))

    t1 = time.perf_counter()
    node.cook(force=True)
    total_ms = (time.perf_counter() - t1) * 1000.0
    log("  full chain (relax+validate) cook_time_ms=%.2f errors=%s" % (total_ms, list(node.errors())))

    ggeo = gen_node.geometry()
    for attr in ("ch_primary_requested_fiber_count", "ch_primary_resolved_fiber_count",
                 "ch_primary_curve_point_count", "ch_primary_early_terminated_count",
                 "ch_primary_nucleus_violation_before", "ch_primary_nucleus_violation_after",
                 "ch_primary_nucleolus_violation_before", "ch_primary_nucleolus_violation_after",
                 "ch_primary_constraint_max_displacement", "ch_primary_constraint_mean_displacement",
                 "ch_primary_segment_length_min", "ch_primary_segment_length_max", "ch_primary_segment_length_mean",
                 "ch_primary_path_length_min", "ch_primary_path_length_max", "ch_primary_path_length_mean"):
        if ggeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, ggeo.attribValue(attr)))

    fgeo = node.geometry()
    log("  final point count: %d, prim count: %d" % (len(fgeo.points()), len(fgeo.prims())))
    for attr in ("ch_primary_invalid_id_count", "ch_primary_invalid_lineage_count",
                 "ch_primary_invalid_tangent_count", "ch_primary_invalid_u_count",
                 "ch_primary_validation_nan_count", "ch_primary_validation_passed"):
        if fgeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, fgeo.attribValue(attr)))
    log("  -- reported separately (hard rule gates; stat outlier is diagnostic-only) --")
    for attr in ("ch_primary_final_jump_violation_count", "ch_primary_final_jump_hard_threshold",
                 "ch_primary_final_jump_stat_outlier_count", "ch_primary_final_jump_stat_threshold",
                 "ch_primary_final_zero_segment_count",
                 "ch_primary_final_nucleus_violation_count", "ch_primary_final_nucleolus_violation_count",
                 "ch_primary_final_continuity_bad_count"):
        if fgeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, fgeo.attribValue(attr)))
    log("-" * 72)


def run_secondary_fiber_validation_report(out_secondary_preview):
    import time
    log("-" * 72)
    log("PHASE 5 LIVE CHECK (GENERATE_SECONDARY_FIBERS / RELAX / VALIDATE)")
    node = out_secondary_preview
    geo_root = node.parent()
    gen_node = geo_root.node("GENERATE_SECONDARY_FIBERS")

    t0 = time.perf_counter()
    gen_node.cook(force=True)
    gen_ms = (time.perf_counter() - t0) * 1000.0
    log("  GENERATE_SECONDARY_FIBERS: cook_time_ms=%.2f errors=%s" % (gen_ms, list(gen_node.errors())))
    if gen_node.warnings():
        log("  warnings (%d): %s" % (len(gen_node.warnings()), list(gen_node.warnings())[:5]))

    t1 = time.perf_counter()
    node.cook(force=True)
    total_ms = (time.perf_counter() - t1) * 1000.0
    log("  full chain (relax+validate) cook_time_ms=%.2f errors=%s" % (total_ms, list(node.errors())))

    ggeo = gen_node.geometry()
    for attr in ("ch_secondary_requested_fiber_count", "ch_secondary_resolved_fiber_count",
                 "ch_secondary_curve_point_count", "ch_secondary_early_terminated_count",
                 "ch_secondary_nucleus_violation_before", "ch_secondary_nucleus_violation_after",
                 "ch_secondary_nucleolus_violation_before", "ch_secondary_nucleolus_violation_after",
                 "ch_secondary_constraint_max_displacement", "ch_secondary_constraint_mean_displacement",
                 "ch_secondary_segment_length_min", "ch_secondary_segment_length_max", "ch_secondary_segment_length_mean",
                 "ch_secondary_path_length_min", "ch_secondary_path_length_max", "ch_secondary_path_length_mean",
                 "ch_secondary_parent_distance_min", "ch_secondary_parent_distance_max", "ch_secondary_parent_distance_mean",
                 "ch_secondary_branch_root_error_max", "ch_secondary_branch_root_error_mean",
                 "ch_secondary_zero_segment_count", "ch_secondary_jump_violation_count"):
        if ggeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, ggeo.attribValue(attr)))

    fgeo = node.geometry()
    log("  final point count: %d, prim count: %d" % (len(fgeo.points()), len(fgeo.prims())))
    for attr in ("ch_secondary_invalid_lineage_count", "ch_secondary_invalid_parent_count",
                 "ch_secondary_invalid_tangent_count", "ch_secondary_invalid_u_count",
                 "ch_secondary_orphan_count", "ch_secondary_validation_nan_count",
                 "ch_secondary_branch_root_bad_count", "ch_secondary_validation_passed"):
        if fgeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, fgeo.attribValue(attr)))
    log("  -- reported separately (hard rule gates; stat outlier is diagnostic-only) --")
    for attr in ("ch_secondary_final_jump_violation_count", "ch_secondary_final_jump_hard_threshold",
                 "ch_secondary_final_jump_stat_outlier_count", "ch_secondary_final_jump_stat_threshold",
                 "ch_secondary_final_zero_segment_count",
                 "ch_secondary_final_nucleus_violation_count", "ch_secondary_final_nucleolus_violation_count",
                 "ch_secondary_final_continuity_bad_count"):
        if fgeo.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, fgeo.attribValue(attr)))
    log("-" * 72)


def run_aggregate_validation_report(out_secondary_preview):
    log("-" * 72)
    log("AGGREGATE VALIDATION CHECK (VALIDATE_CHROMATIN_AGGREGATE)")
    node = out_secondary_preview
    node.cook(force=True)
    log("  errors=%s warnings=%s" % (list(node.errors()), list(node.warnings())))
    g = node.geometry()
    for attr in ("chromatin_validation_passed", "ch_aggregate_input_valid", "ch_aggregate_skeleton_hard_fail",
                 "ch_aggregate_primary_passed", "ch_aggregate_secondary_passed", "ch_aggregate_empty_territories",
                 "ch_aggregate_underpopulated_territories", "ch_aggregate_seed_duplicate_count",
                 "ch_aggregate_seed_invalid_count", "ch_aggregate_seed_fallback_count",
                 "ch_primary_final_nucleus_violation_count", "ch_primary_final_nucleolus_violation_count",
                 "ch_primary_final_zero_segment_count", "ch_primary_final_jump_violation_count",
                 "ch_primary_final_jump_stat_outlier_count", "ch_primary_final_continuity_bad_count",
                 "ch_secondary_final_nucleus_violation_count", "ch_secondary_final_nucleolus_violation_count",
                 "ch_secondary_final_zero_segment_count", "ch_secondary_final_jump_violation_count",
                 "ch_secondary_final_jump_stat_outlier_count", "ch_secondary_final_continuity_bad_count"):
        if g.findGlobalAttrib(attr):
            log("  %s = %s" % (attr, g.attribValue(attr)))
    log("-" * 72)


if __name__ == "__main__":
    geo, out_points_preview, out_territories_preview, out_skeleton_preview, out_primary_preview, out_secondary_preview, out_points_final_stub = build()
    run_validation_report(out_points_preview)
    run_territory_validation_report(out_territories_preview)
    run_skeleton_validation_report(out_skeleton_preview)
    run_primary_fiber_validation_report(out_primary_preview)
    run_secondary_fiber_validation_report(out_secondary_preview)
    run_aggregate_validation_report(out_secondary_preview)
    log("BUILD COMPLETE (Phase 1+2+3+4+5: input contract, interior sampling, fields, territories, skeleton graph, primary fibers, secondary fibers)")
    log("CREATED NODE: " + OBJ_PATH)
    log("OUTPUT NODE (interior candidates preview): " + out_points_preview.path())
    log("OUTPUT NODE (territories preview): " + out_territories_preview.path())
    log("OUTPUT NODE (skeleton preview): " + out_skeleton_preview.path())
    log("OUTPUT NODE (primary fibers preview): " + out_primary_preview.path())
    log("OUTPUT NODE (secondary fibers preview, aggregated validation): " + out_secondary_preview.path())
    log("OUTPUT NODE (Phase 9 final points, RESERVED/unconnected): " + out_points_final_stub.path())
    log("=" * 72)
