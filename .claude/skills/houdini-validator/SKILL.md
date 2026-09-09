---
name: houdini-validator
description: Reviews Houdini Python, VEX, SOP networks, and HDA designs for correctness, performance, naming, topology, repeatability, and production readiness.
disable-model-invocation: true
---

# Houdini Validation Pass

Perform a strict technical review.

## Python checks

- Python syntax
- Houdini HOM API usage
- node type names
- parameter names
- repeat execution safety
- exception visibility
- display flags
- render flags
- node selection
- network layout
- Houdini-version compatibility

## VEX checks

- VEX syntax
- wrangle class
- attribute classes
- attribute types
- parameter paths
- unavailable functions
- numerical stability
- deterministic randomness
- time stability
- search limits
- solver suitability

## Geometry checks

- even topology
- manifold surfaces
- normals
- rest attributes
- scale independence
- packed geometry usage
- unwanted topology changes
- degenerate primitives
- deformation stability

## Performance checks

- unnecessary VDBs
- unnecessary Booleans
- excessive copies
- unbounded loops
- heavy operations inside solvers
- full geometry where proxy points should be used
- redundant cooking
- avoidable attribute transfers

## HDA readiness

- clear inputs
- clear outputs
- stable contracts
- module boundaries
- meaningful parameters
- proxy mode
- presets
- versioning
- documentation
- validation

Return:

1. Critical errors
2. Likely Houdini-version incompatibilities
3. Performance risks
4. Architectural issues
5. Exact corrections
6. Final pass/fail verdict
