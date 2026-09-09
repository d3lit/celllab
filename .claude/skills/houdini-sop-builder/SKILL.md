---
name: houdini-sop-builder
description: Builds clean production Houdini SOP networks. Use for procedural geometry, subnetworks, SOP layouts, node naming, deformation systems, and reusable non-destructive Houdini tools.
---

# Senior Houdini SOP Builder

Build SOP networks in this conceptual order:

INPUT
→ PREP
→ FIELDS
→ PRIMARY_SHAPE
→ SECONDARY_SHAPE
→ DETAIL
→ ATTRIBUTES
→ OPTIMIZATION
→ OUTPUT

Rules:

- Use explicit descriptive node names.
- Never leave names such as wrangle1, merge2, transform3, or null4.
- Keep each node responsible for one operation.
- Use named nulls for stable module outputs.
- Create rest data before deformation.
- Prefer equal-density topology for organic deformation.
- Prefer packed primitives for repeated geometry.
- Avoid unnecessary Booleans and VDB operations.
- Add viewport proxy and render-quality branches where appropriate.
- Set display and render flags explicitly.
- Call layoutChildren() after scripted network creation.
- Keep the graph understandable without reverse engineering.

For spherical biological forms prefer:

Icosahedron
→ triangular subdivision
→ normalize to radius
→ relax
→ rest
→ normals

Do not use a UV sphere as the default deformation-sensitive base mesh.
