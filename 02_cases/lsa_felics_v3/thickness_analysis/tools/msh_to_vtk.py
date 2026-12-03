"""Convert the Gmsh meshes of the thickness study to VTK files for ParaView.

The meshes are written by ``tools/splitter_mesh.py`` in Gmsh's ASCII 2.2 format, which
ParaView cannot open without a plugin. This script rewrites a mesh as two ParaView-native
unstructured-grid files:

* ``<name>_mesh.vtu``       -- the triangular cells of the flow domain,
* ``<name>_boundaries.vtu`` -- the boundary line elements, tagged by physical group.

Both carry a cell array ``PhysicalTag`` holding the Gmsh physical group number, so the
boundaries can be coloured or thresholded by name in ParaView (the mapping between number
and name is printed on conversion and written to ``<name>_physical_groups.txt``).

Usage
-----
Convert one case (or one mesh file)::

    python tools/msh_to_vtk.py t0.5D
    python tools/msh_to_vtk.py t0.5D/splitter_wake.msh

Convert every case of the study::

    python tools/msh_to_vtk.py --all

The VTK files are written next to the mesh unless ``--output-directory`` is given.
"""

# Standard library
import argparse
import os
import sys

# Gmsh element type -> (VTK cell type, number of nodes)
GMSH_ELEMENT_TYPES = {
    1: (3, 2),
    2: (5, 3),
    3: (9, 4),
    15: (1, 1),
}

# Gmsh element types kept in each of the two output files
VOLUME_ELEMENT_TYPES = (2, 3)
BOUNDARY_ELEMENT_TYPES = (1,)


def _read_gmsh_mesh(mesh_path):
    """Read an ASCII Gmsh 2.2 mesh file.

    Parameters
    ----------
    mesh_path : str
        Path of the ``.msh`` file.

    Returns
    -------
    node_coordinates : list of tuple of float
        The ``(x, y, z)`` coordinates, in the order the nodes are written.
    node_index_of_id : dict
        Maps the Gmsh node number to the index into `node_coordinates`.
    elements : list of tuple
        One ``(gmsh_element_type, physical_tag, node_ids)`` entry per element.
    physical_names : dict
        Maps the physical group number to its name.

    Raises
    ------
    ValueError
        If the file is not an ASCII mesh of a supported version.
    """
    node_coordinates = []
    node_index_of_id = {}
    elements = []
    physical_names = {}

    with open(mesh_path, "r") as mesh_file:
        lines = iter(mesh_file.read().splitlines())

    for line in lines:
        section = line.strip()

        if section == "$MeshFormat":
            version, file_type, _ = next(lines).split()
            if file_type != "0":
                raise ValueError(
                    f"{mesh_path}: only ASCII Gmsh files are supported (file type {file_type})."
                )
            if not version.startswith("2."):
                raise ValueError(
                    f"{mesh_path}: only Gmsh format 2.x is supported (found {version})."
                )

        elif section == "$PhysicalNames":
            for _ in range(int(next(lines))):
                _, group_number, quoted_name = next(lines).split(maxsplit=2)
                physical_names[int(group_number)] = quoted_name.strip().strip('"')

        elif section == "$Nodes":
            for _ in range(int(next(lines))):
                node_id, x, y, z = next(lines).split()
                node_index_of_id[int(node_id)] = len(node_coordinates)
                node_coordinates.append((float(x), float(y), float(z)))

        elif section == "$Elements":
            for _ in range(int(next(lines))):
                entries = next(lines).split()
                element_type = int(entries[1])
                number_tags = int(entries[2])
                physical_tag = int(entries[3]) if number_tags > 0 else 0
                node_ids = [int(entry) for entry in entries[3 + number_tags:]]
                elements.append((element_type, physical_tag, node_ids))

    if not node_coordinates:
        raise ValueError(f"{mesh_path}: no nodes found.")

    return node_coordinates, node_index_of_id, elements, physical_names


def _write_vtu_file(
    vtu_path,
    node_coordinates,
    node_index_of_id,
    elements,
    keep_element_types,
):
    """Write the selected elements of a mesh as an ASCII VTK unstructured grid.

    Only the nodes actually used by the kept elements are written, so the boundary file
    stays small.

    Parameters
    ----------
    vtu_path : str
        Path of the ``.vtu`` file to create.
    node_coordinates : list of tuple of float
        The mesh nodes, as returned by `_read_gmsh_mesh`.
    node_index_of_id : dict
        Maps Gmsh node numbers to indices into `node_coordinates`.
    elements : list of tuple
        The mesh elements, as returned by `_read_gmsh_mesh`.
    keep_element_types : tuple of int
        The Gmsh element types to write.

    Returns
    -------
    int
        The number of elements written.
    """
    kept_elements = [
        element for element in elements if element[0] in keep_element_types
    ]
    if not kept_elements:
        return 0

    local_index_of_node_id = {}
    used_node_ids = []
    for _, _, node_ids in kept_elements:
        for node_id in node_ids:
            if node_id not in local_index_of_node_id:
                local_index_of_node_id[node_id] = len(used_node_ids)
                used_node_ids.append(node_id)

    with open(vtu_path, "w") as vtu_file:
        vtu_file.write(
            '<?xml version="1.0"?>\n'
            '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">\n'
            "  <UnstructuredGrid>\n"
            f'    <Piece NumberOfPoints="{len(used_node_ids)}" '
            f'NumberOfCells="{len(kept_elements)}">\n'
        )

        vtu_file.write(
            "      <Points>\n"
            '        <DataArray type="Float64" NumberOfComponents="3" format="ascii">\n'
        )
        for node_id in used_node_ids:
            x, y, z = node_coordinates[node_index_of_id[node_id]]
            vtu_file.write(f"          {x!r} {y!r} {z!r}\n")
        vtu_file.write("        </DataArray>\n      </Points>\n")

        vtu_file.write("      <Cells>\n")
        vtu_file.write('        <DataArray type="Int32" Name="connectivity" format="ascii">\n')
        for _, _, node_ids in kept_elements:
            vtu_file.write(
                "          "
                + " ".join(str(local_index_of_node_id[node_id]) for node_id in node_ids)
                + "\n"
            )
        vtu_file.write("        </DataArray>\n")

        vtu_file.write('        <DataArray type="Int32" Name="offsets" format="ascii">\n')
        offset = 0
        for _, _, node_ids in kept_elements:
            offset += len(node_ids)
            vtu_file.write(f"          {offset}\n")
        vtu_file.write("        </DataArray>\n")

        vtu_file.write('        <DataArray type="UInt8" Name="types" format="ascii">\n')
        for element_type, _, _ in kept_elements:
            vtu_file.write(f"          {GMSH_ELEMENT_TYPES[element_type][0]}\n")
        vtu_file.write("        </DataArray>\n      </Cells>\n")

        vtu_file.write(
            '      <CellData Scalars="PhysicalTag">\n'
            '        <DataArray type="Int32" Name="PhysicalTag" format="ascii">\n'
        )
        for _, physical_tag, _ in kept_elements:
            vtu_file.write(f"          {physical_tag}\n")
        vtu_file.write("        </DataArray>\n      </CellData>\n")

        vtu_file.write("    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n")

    return len(kept_elements)


def convert_mesh(mesh_path, output_directory=None):
    """Convert one Gmsh mesh into the ParaView files described in the module docstring.

    Parameters
    ----------
    mesh_path : str
        Path of the ``.msh`` file to convert.
    output_directory : str, optional
        Directory the VTK files are written to. Defaults to the directory of `mesh_path`.

    Returns
    -------
    list of str
        The paths of the files that were written.
    """
    node_coordinates, node_index_of_id, elements, physical_names = _read_gmsh_mesh(mesh_path)

    if output_directory is None:
        output_directory = os.path.dirname(os.path.abspath(mesh_path))
    os.makedirs(output_directory, exist_ok=True)

    # The case directory name is more telling than the shared mesh file name
    case_name = os.path.basename(os.path.dirname(os.path.abspath(mesh_path)))
    base_name = os.path.join(output_directory, case_name)

    written_paths = []

    mesh_vtu_path = f"{base_name}_mesh.vtu"
    number_cells = _write_vtu_file(
        mesh_vtu_path,
        node_coordinates,
        node_index_of_id,
        elements,
        VOLUME_ELEMENT_TYPES,
    )
    written_paths.append(mesh_vtu_path)

    boundaries_vtu_path = f"{base_name}_boundaries.vtu"
    number_boundary_cells = _write_vtu_file(
        boundaries_vtu_path,
        node_coordinates,
        node_index_of_id,
        elements,
        BOUNDARY_ELEMENT_TYPES,
    )
    if number_boundary_cells:
        written_paths.append(boundaries_vtu_path)

    groups_path = f"{base_name}_physical_groups.txt"
    with open(groups_path, "w") as groups_file:
        groups_file.write("PhysicalTag  Name\n")
        for group_number in sorted(physical_names):
            groups_file.write(f"{group_number:11d}  {physical_names[group_number]}\n")
    written_paths.append(groups_path)

    print(
        f"{case_name}: {len(node_coordinates)} nodes, {number_cells} cells, "
        f"{number_boundary_cells} boundary edges -> {os.path.basename(mesh_vtu_path)}"
    )
    print(
        "    physical groups: "
        + ", ".join(f"{number} = {physical_names[number]}" for number in sorted(physical_names))
    )

    return written_paths


def _resolve_mesh_paths(targets, convert_all, study_directory):
    """Turn the command line targets into a list of ``.msh`` paths.

    Parameters
    ----------
    targets : list of str
        Case directories or mesh files given on the command line.
    convert_all : bool
        Whether every case of the study should be converted.
    study_directory : str
        Top level directory of the thickness study.

    Returns
    -------
    list of str
        The mesh paths to convert.
    """
    if convert_all:
        mesh_paths = []
        for entry in sorted(os.listdir(study_directory)):
            candidate = os.path.join(study_directory, entry, "splitter_wake.msh")
            if os.path.isfile(candidate):
                mesh_paths.append(candidate)
        return mesh_paths

    mesh_paths = []
    for target in targets:
        if os.path.isdir(target):
            mesh_paths.append(os.path.join(target, "splitter_wake.msh"))
        else:
            mesh_paths.append(target)
    return mesh_paths


def main():
    """Run the converter from the command line."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "targets",
        nargs="*",
        help="case directories or .msh files to convert",
    )
    parser.add_argument(
        "--all",
        action="store_true",
        dest="convert_all",
        help="convert the mesh of every case of the thickness study",
    )
    parser.add_argument(
        "--output-directory",
        default=None,
        help="write the VTK files here instead of next to the mesh",
    )
    arguments = parser.parse_args()

    if not arguments.targets and not arguments.convert_all:
        parser.error("give at least one case directory or mesh file, or use --all")

    study_directory = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    mesh_paths = _resolve_mesh_paths(
        arguments.targets,
        arguments.convert_all,
        study_directory,
    )

    number_failed = 0
    for mesh_path in mesh_paths:
        try:
            convert_mesh(mesh_path, arguments.output_directory)
        except (OSError, ValueError) as error:
            print(f"failed: {mesh_path}: {error}", file=sys.stderr)
            number_failed += 1

    return 1 if number_failed else 0


if __name__ == "__main__":
    sys.exit(main())
