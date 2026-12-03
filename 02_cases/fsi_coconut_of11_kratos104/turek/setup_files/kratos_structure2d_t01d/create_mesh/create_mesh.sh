#!/bin/bash
# Generates flag.mdpa for 0.1D thickness (h=0.01m) Turek flag.
# Uses gmsh + gmsh_to_mdpa if available, otherwise falls back to Python transformation.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUTPUT="../flag.mdpa"

if command -v gmsh &>/dev/null && command -v gmsh_to_mdpa &>/dev/null; then
    echo "Using gmsh + gmsh_to_mdpa..."
    gmsh flag_mesh.geo -1 -2 -format msh2 -o flag_mesh.msh
    gmsh_to_mdpa flag_mesh.msh mesh_parameters.json
    cp flag_mesh.mdpa "$OUTPUT"
else
    echo "gmsh_to_mdpa not found. Falling back to Python coordinate transform..."
    python3 "$SCRIPT_DIR/transform_mdpa.py" \
        "$(realpath "$SCRIPT_DIR/../../kratos_structure2d/flag.mdpa")" \
        "$OUTPUT"
fi

echo "Done: $OUTPUT"
