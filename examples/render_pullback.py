#!/usr/bin/env python
"""Show the source mesh and the target elements coloured by their pullback.

Reads mesh.vtk and targets_<degree>.vtk, as written by visualize_pullback.
Needs the VTK Python package (pip install vtk).

    python render_pullback.py [directory] [--degree 0|1|2|3] [--png file]

Without --degree the four degrees are shown side by side. Without --png an
interactive window is opened (drag to rotate, scroll to zoom).
"""
import argparse
import os
import sys

import vtkmodules.vtkRenderingFreeType  # noqa: F401  (text)
import vtkmodules.vtkRenderingOpenGL2  # noqa: F401
from vtkmodules.vtkCommonCore import vtkLookupTable
from vtkmodules.vtkFiltersCore import vtkExtractEdges, vtkTubeFilter
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkIOImage import vtkPNGWriter
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from vtkmodules.vtkInteractionStyle import vtkInteractorStyleTrackballCamera
from vtkmodules.vtkRenderingAnnotation import vtkScalarBarActor
from vtkmodules.vtkRenderingCore import (vtkActor, vtkColorTransferFunction, vtkDataSetMapper,
                                         vtkPolyDataMapper, vtkRenderer, vtkRenderWindow,
                                         vtkRenderWindowInteractor, vtkTextActor,
                                         vtkWindowToImageFilter)

TITLES = ["0-form: value at points", "1-form: integral along segments",
          "2-form: flux through triangles", "3-form: integral over tetrahedra"]
INK = (0.10, 0.10, 0.10)
# diverging: blue for negative, gray at zero, red for positive
STOPS = [(-1.0, "#0e3d7e"), (-0.5, "#338ced"), (0.0, "#d9d9d9"), (0.5, "#dc3c3d"),
         (1.0, "#7f1d1e")]


def rgb(colour):
    return tuple(int(colour[i:i + 2], 16) / 255 for i in (1, 3, 5))


def read(filename):
    if not os.path.exists(filename):
        sys.exit(f"{filename} not found, run visualize_pullback first")
    reader = vtkUnstructuredGridReader()
    reader.SetFileName(filename)
    reader.Update()
    return reader.GetOutput()


def colour_table(largest):
    """a symmetric range, so that zero is always gray"""
    ctf = vtkColorTransferFunction()
    ctf.SetColorSpaceToLab()
    for x, colour in STOPS:
        ctf.AddRGBPoint(x * largest, *rgb(colour))
    table = vtkLookupTable()
    table.SetNumberOfTableValues(256)
    table.SetRange(-largest, largest)
    for i in range(256):
        table.SetTableValue(i, *ctf.GetColor(largest * (2 * i / 255 - 1)), 1.0)
    return table


def mesh_actor(mesh):
    edges = vtkExtractEdges()
    edges.SetInputData(mesh)
    mapper = vtkPolyDataMapper()
    mapper.SetInputConnection(edges.GetOutputPort())
    actor = vtkActor()
    actor.SetMapper(mapper)
    actor.GetProperty().SetColor(0.45, 0.45, 0.45)
    actor.GetProperty().SetOpacity(0.35)
    actor.GetProperty().SetLighting(False)
    return actor


def target_actor(targets, degree, table, size):
    if degree == 1:
        surface = vtkDataSetSurfaceFilter()
        surface.SetInputData(targets)
        tubes = vtkTubeFilter()
        tubes.SetInputConnection(surface.GetOutputPort())
        tubes.SetRadius(0.008 * size)
        tubes.SetNumberOfSides(12)
        tubes.CappingOn()
        mapper = vtkPolyDataMapper()
        mapper.SetInputConnection(tubes.GetOutputPort())
    else:
        mapper = vtkDataSetMapper()
        mapper.SetInputData(targets)
    mapper.SetScalarModeToUseCellData()
    mapper.SetLookupTable(table)
    mapper.UseLookupTableScalarRangeOn()
    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    if degree == 0:
        prop.SetPointSize(11)
        prop.RenderPointsAsSpheresOn()
    if degree >= 2:
        prop.EdgeVisibilityOn()
        prop.SetEdgeColor(*INK)
        prop.SetLineWidth(1)
    # little shading, so that colours can be compared with the colour bar
    prop.SetAmbient(0.75)
    prop.SetDiffuse(0.25)
    return actor


def text(string, x, y, size):
    actor = vtkTextActor()
    actor.SetInput(string)
    actor.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
    actor.SetPosition(x, y)
    actor.GetTextProperty().SetFontSize(size)
    actor.GetTextProperty().SetColor(*INK)
    return actor


def scalar_bar(table):
    bar = vtkScalarBarActor()
    bar.SetLookupTable(table)
    bar.SetNumberOfLabels(5)
    bar.SetLabelFormat("%.2g")
    bar.UnconstrainedFontSizeOn()
    bar.SetPosition(0.86, 0.18)
    bar.SetWidth(0.12)
    bar.SetHeight(0.6)
    label = bar.GetLabelTextProperty()
    label.SetColor(*INK)
    label.SetFontSize(14)
    label.ItalicOff()
    label.BoldOff()
    label.ShadowOff()
    return bar


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory", nargs="?", default=".")
    parser.add_argument("--degree", type=int, choices=range(4))
    parser.add_argument("--png", help="write an image instead of opening a window")
    args = parser.parse_args()

    degrees = [args.degree] if args.degree is not None else [0, 1, 2, 3]
    mesh = read(os.path.join(args.directory, "mesh.vtk"))
    size = mesh.GetLength()  # diagonal of the bounding box

    window = vtkRenderWindow()
    window.SetSize(*((1400, 1100) if len(degrees) > 1 else (1000, 800)))
    window.SetWindowName("mintz pullback")
    camera = None
    for i, degree in enumerate(degrees):
        targets = read(os.path.join(args.directory, f"targets_{degree}.vtk"))
        values = targets.GetCellData().GetArray("pullback")
        targets.GetCellData().SetActiveScalars("pullback")
        low, high = values.GetRange()
        table = colour_table(max(abs(low), abs(high)) or 1.0)

        renderer = vtkRenderer()
        renderer.SetBackground(1, 1, 1)
        if len(degrees) > 1:
            column, row = i % 2, 1 - i // 2
            renderer.SetViewport(column / 2, row / 2, (column + 1) / 2, (row + 1) / 2)
        renderer.AddActor(mesh_actor(mesh))
        renderer.AddActor(target_actor(targets, degree, table, size))
        renderer.AddViewProp(scalar_bar(table))
        renderer.AddViewProp(text(TITLES[degree], 0.02, 0.94, 18))
        window.AddRenderer(renderer)

        if camera is None:  # one camera, so that all views rotate together
            camera = renderer.GetActiveCamera()
            x, y, z = mesh.GetCenter()
            camera.SetFocalPoint(x, y, z)
            camera.SetPosition(x + 1.4 * size, y - 1.9 * size, z + 1.1 * size)
            camera.SetViewUp(0, 0, 1)
            renderer.ResetCamera()
            camera.Zoom(0.92)
        else:
            renderer.SetActiveCamera(camera)
        renderer.ResetCameraClippingRange()

    if args.png:
        window.SetOffScreenRendering(1)
        window.Render()
        image = vtkWindowToImageFilter()
        image.SetInput(window)
        writer = vtkPNGWriter()
        writer.SetFileName(args.png)
        writer.SetInputConnection(image.GetOutputPort())
        writer.Write()
        print("wrote", args.png)
    else:
        interactor = vtkRenderWindowInteractor()
        interactor.SetRenderWindow(window)
        interactor.SetInteractorStyle(vtkInteractorStyleTrackballCamera())
        window.Render()
        interactor.Start()


if __name__ == "__main__":
    main()
