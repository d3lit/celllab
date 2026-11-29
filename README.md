# CellLab — procedural biology toolkit for Houdini

Modular Houdini system that builds a biological cell layer by layer: base mesh, shape deformation,
surface fields, membrane, cytoplasm, nucleus, nucleolus and chromatin. Built by
[Den Litvin](https://intheles.studio/den-litvin) at [LES.MEDIA](https://intheles.studio).

| | | |
|---|---|---|
| ![Exploded](docs/screenshots/exploded.png) | ![Chromatin territories](docs/screenshots/chromatin_territories.png) | ![Nucleus envelope](docs/screenshots/nucleus_envelope.png) |
| ![Cytoplasm organelles](docs/screenshots/cytoplasm_interior_organelles.png) | ![Nucleolus SDF](docs/screenshots/nucleolus_sdf.png) | ![Membrane tension](docs/screenshots/properties_tension.png) |

## Architecture

- **Geometry and behaviour are separate systems.** During population simulation one point is one cell;
  full cell geometry is instanced after simulation. Persistent cell state lives in attributes.
- **Topology:** an icosahedron-derived, evenly distributed triangular base (subdivide → normalize → relax),
  not a UV sphere, so deformation stays even.
- **SOPs and VEX** for geometry and attribute processing; **Python (HOM)** builds node networks and HDAs.
- **Signed distance fields** for nucleus and nucleolus placement and avoidance; chromatin is grown as a
  hierarchical skeleton (territories → primary → secondary fibres) and relaxed.

## Modules

| Module | Status |
|---|---|
| Base mesh, shape deformer, surface fields | done |
| Membrane (thickness, tension, flexibility, domains) | done |
| Cytoplasm (density, viscosity, interior organelles) | done |
| Nucleus, nucleolus | done |
| Chromatin | in progress |
| Organelles, colony / tissue builder, division, behaviour solver, microscope camera & look | planned |

## Workflow

Every module goes through the same gates: architecture → attribute contract → plain SOP prototype →
test in Houdini → screenshot and log review → cleanup → exposed parameters → validation →
HDA conversion only after approval. Checkpoint scenes for each stage are in `scripts/`;
`scripts/build_*.py` rebuild the networks from code.

## Repository

```
scripts/        Python builders + checkpoint .hip scenes per module
docs/           screenshots for every module and field
.claude/skills  agent skills used during development (architect, SOP builder, VEX, validator)
v1.hip          main scene
```

## Contact

Custom Houdini tools and procedural systems for studios: [intheles.studio/houdini](https://intheles.studio/houdini)
