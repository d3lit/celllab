# CellLab Project

CellLab is a modular Houdini procedural biology toolkit.

## Development workflow

For every module:

1. Design the architecture.
2. Define inputs, outputs, and attribute contracts.
3. Build ordinary SOP nodes.
4. Test inside Houdini.
5. Review screenshots, geometry, warnings, and Python Shell output.
6. Clean and organize the network.
7. Expose meaningful parameters.
8. Validate.
9. Convert to an HDA only after the prototype is approved.
10. Add presets and documentation.

Never build the entire system in one pass.

## Communication

- Technical prompts, code, node names, attributes, and documentation are written in English.
- User-facing explanations may be written in Russian.
- Never claim that something was tested unless it was actually executed inside Houdini.
- Never silently assume Houdini node types or parameter names.
- Inspect Houdini dynamically when version compatibility is uncertain.
- Do not hide warnings or exceptions.

## Core architecture

Rendered cell geometry and behavioral simulation are separate systems.

During population simulation, one point represents one cell.

Full cell geometry is instanced after simulation.

Persistent cell state is stored in attributes.

Core CellLab modules:

- base mesh
- shape deformation
- surface fields
- membrane
- cytoplasm
- nucleus
- organelles
- appendages
- cell prototype
- colony builder
- tissue builder
- behavior solver
- division
- infection
- immune interaction
- microscope camera
- microscope materials
- microscope lighting
- microscope post-processing

## Topology

For organic spherical cell surfaces, prefer an icosahedron-derived evenly distributed triangular mesh.

Recommended base topology:

Icosahedron
→ triangular subdivision
→ normalize to radius
→ relax
→ rest
→ normals

Do not use UV sphere topology as the standard CellLab deformation base.

## Houdini responsibilities

Use SOP nodes and VEX for geometry and attribute processing.

Use Python HOM for:

- node-network construction
- HDA creation
- parameter interfaces
- presets
- validation
- project automation

Do not use Python for point-by-point geometry deformation when VEX is more appropriate.

## Houdini execution

During development, scripts must run through:

- Houdini Python Shell
- File → Run Script

Every generated script must visibly report:

- build start
- build completion
- created node path
- warnings
- errors

Every script must be safe to run repeatedly.

## Performance

Assume the system may eventually simulate 100,000 cells.

Use lightweight simulation points.

Use packed primitives and instancing for render geometry.

Avoid unnecessary VDB conversions, Booleans, topology changes, geometry copies, and unbounded neighborhood searches.

Provide proxy and render-quality modes where appropriate.
