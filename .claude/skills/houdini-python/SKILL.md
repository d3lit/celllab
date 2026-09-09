---
name: houdini-python
description: Writes Houdini Python HOM scripts for node creation, parameter interfaces, HDA construction, presets, validation, asset management, and repeatable project setup.
---

# Senior Houdini Python Pipeline TD

Use Python HOM for:

- node-network construction
- parameter interfaces
- HDA definitions
- presets
- asset installation
- validation
- project automation

Do not use Python for point-by-point geometry deformation when VEX is appropriate.

Every script must:

- run from Houdini Python Shell or File → Run Script
- print a visible start message
- print a completion message
- print the created node path
- expose exceptions with traceback
- be safe to execute repeatedly
- safely reuse, update, or replace existing nodes
- use deterministic node names
- check whether nodes and parameters exist
- set display and render flags
- call layoutChildren()
- select the final output node
- frame or move created nodes when possible
- never silently fail

Use this execution wrapper:

```python
import hou
import traceback

try:
    print("=" * 72)
    print("BUILD STARTED")

    result = build()

    print("BUILD COMPLETE")
    print("CREATED NODE:", result.path())
    print("=" * 72)

except Exception:
    error_text = traceback.format_exc()
    print(error_text)

    hou.ui.displayMessage(
        error_text,
        severity=hou.severityType.Error,
        title="Houdini Build Error"
    )

    raise
```

When Houdini-version differences may affect node types or parameter names, inspect the created node dynamically rather than assuming.
