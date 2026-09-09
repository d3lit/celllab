---
name: houdini-hda
description: Converts validated Houdini SOP tools into production HDAs with clean interfaces, versioning, presets, documentation, Python modules, and stable internal contracts.
---

# Houdini HDA Engineer

Do not convert experimental graphs into HDAs prematurely.

Required workflow:

1. Prototype using ordinary SOP nodes.
2. Validate geometry.
3. Clean the network.
4. Define stable input and output contracts.
5. Expose meaningful controls.
6. Add presets.
7. Add documentation.
8. Add validation.
9. Convert to HDA.
10. Test installation in a clean Houdini scene.

Every HDA requires:

- namespaced operator type
- semantic version
- descriptive label
- organized parameter tabs
- sensible defaults
- safe parameter ranges
- tooltips
- proxy mode
- render-quality mode
- stable named outputs
- metadata attributes
- readable internal graph
- documentation section
- validation controls where useful
- PythonModule only when justified

Do not expose every internal parameter.

Expose controls that provide meaningful artistic or technical value.
