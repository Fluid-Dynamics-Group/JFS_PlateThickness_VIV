"""Offscreen mesh previews for the 0.2D_rampU mesh-convergence levels.

Run with:  pvbatch render_meshes.py
Writes preview_<level>_domain.png and preview_<level>_zoom.png next to this file.
"""
import os

from paraview.simple import *  # noqa: F403

paraview.simple._DisableFirstRenderCameraReset()

HERE = os.path.dirname(os.path.abspath(__file__))
LEVELS = ['L1_base', 'L2_refined', 'L3_double_refined']

# (name, centre x, centre y, parallel scale) -- z-normal views of the 2D mesh.
# parallel scale is the half-height in metres; at 1800x1000 the half-width is 1.8x that.
VIEWS = [
    ('domain', 0.5, 0.2, 2.0),      # whole domain, x[-3,4] y[-0.8,1.2]
    ('nearfield', 0.35, 0.2, 0.55),  # cylinder, flag and near wake
    ('zoom', 0.28, 0.2, 0.16),      # cylinder + flag root
]


def render(level):
    case = os.path.join(HERE, 'setup_files', f'openfoam2d_{level}', 'a.foam')
    src = OpenFOAMReader(registrationName=level, FileName=case)
    src.MeshRegions = ['internalMesh']
    src.CellArrays = []
    src.UpdatePipeline()

    view = CreateView('RenderView')
    view.ViewSize = [1800, 1000]
    view.OrientationAxesVisibility = 0
    view.CameraParallelProjection = 1
    view.CameraPosition = [0.0, 0.0, 1.0]
    view.CameraViewUp = [0.0, 1.0, 0.0]
    view.Background = [1.0, 1.0, 1.0]
    view.UseColorPaletteForBackground = 0

    disp = Show(src, view)
    disp.Representation = 'Surface With Edges'
    disp.AmbientColor = [0.0, 0.0, 0.0]
    disp.DiffuseColor = [0.85, 0.89, 0.94]
    disp.EdgeColor = [0.1, 0.1, 0.1]
    disp.LineWidth = 0.4
    disp.ColorArrayName = ['POINTS', '']  # solid colour, no field mapping

    for name, cx, cy, scale in VIEWS:
        view.CameraFocalPoint = [cx, cy, 0.0]
        view.CameraPosition = [cx, cy, 1.0]
        view.CameraParallelScale = scale
        out = os.path.join(HERE, f'preview_{level}_{name}.png')
        SaveScreenshot(out, view, ImageResolution=view.ViewSize)
        print('wrote', out)

    Delete(disp)
    Delete(view)
    Delete(src)


for lvl in LEVELS:
    render(lvl)
