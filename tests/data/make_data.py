# Writes the reference files of this directory (2 x 1 x 1 cells on
# [0,2]x[0,1]x[0,1]) with VTK. Usage: python make_data.py <output directory>
import sys
from vtkmodules.vtkCommonCore import vtkPoints, vtkDoubleArray, VTK_DOUBLE, VTK_FLOAT
from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid, VTK_HEXAHEDRON, VTK_VOXEL, VTK_TETRA
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridWriter
from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridWriter

out = sys.argv[1]

def grid(cellType, precision):
    pts = vtkPoints()
    pts.SetDataType(precision)
    for k in range(2):
        for j in range(2):
            for i in range(3):
                pts.InsertNextPoint(i, j, k)
    g = vtkUnstructuredGrid()
    g.SetPoints(pts)
    for i in range(2):
        a, b, c, d = i, i + 1, i + 4, i + 3
        ids = [a, b, c, d, a + 6, b + 6, c + 6, d + 6]
        if cellType == VTK_VOXEL:
            ids = [a, b, d, c, a + 6, b + 6, d + 6, c + 6]
        if cellType == VTK_TETRA:
            ids = [a, b, d, a + 6]
        g.InsertNextCell(cellType, len(ids), ids)
    # point data, which the reader must skip
    data = vtkDoubleArray()
    data.SetName("x")
    for n in range(pts.GetNumberOfPoints()):
        data.InsertNextValue(pts.GetPoint(n)[0])
    g.GetPointData().SetScalars(data)
    return g

def write(name, g, version, binary):
    w = vtkUnstructuredGridWriter()
    w.SetFileName(f"{out}/{name}.vtk")
    w.SetInputData(g)
    w.SetFileVersion(version)
    w.SetFileTypeToBinary() if binary else w.SetFileTypeToASCII()
    assert w.Write() == 1

for version in (42, 51):
    for binary in (False, True):
        name = f"hex_v{version}_{'binary' if binary else 'ascii'}"
        write(name, grid(VTK_HEXAHEDRON, VTK_DOUBLE if version == 51 else VTK_FLOAT), version, binary)
write("voxel", grid(VTK_VOXEL, VTK_DOUBLE), 51, False)
write("tetra", grid(VTK_TETRA, VTK_DOUBLE), 51, False)


# XML files
def writeXml(name, g, mode, compressor="zlib", encode=True, header=64, bigEndian=False, blockSize=None):
    w = vtkXMLUnstructuredGridWriter()
    w.SetFileName(f"{out}/{name}.vtu")
    w.SetInputData(g)
    getattr(w, f"SetDataModeTo{mode}")()
    {None: w.SetCompressorTypeToNone, "zlib": w.SetCompressorTypeToZLib,
     "lz4": w.SetCompressorTypeToLZ4}[compressor]()
    w.SetEncodeAppendedData(encode)
    w.SetHeaderTypeToUInt64() if header == 64 else w.SetHeaderTypeToUInt32()
    w.SetByteOrderToBigEndian() if bigEndian else w.SetByteOrderToLittleEndian()
    if blockSize:
        w.SetBlockSize(blockSize)
    assert w.Write() == 1

hexa = lambda: grid(VTK_HEXAHEDRON, VTK_DOUBLE)
writeXml("ascii", hexa(), "Ascii", None)
writeXml("binary", hexa(), "Binary", None, header=32)
writeXml("binary_zlib", hexa(), "Binary")
writeXml("appended_base64", grid(VTK_HEXAHEDRON, VTK_FLOAT), "Appended", None)
writeXml("appended_raw", hexa(), "Appended", None, encode=False, header=32)
writeXml("appended_raw_bigendian", hexa(), "Appended", None, encode=False, bigEndian=True)
# VTK's default settings, and several compressed blocks per array
writeXml("appended_base64_zlib", hexa(), "Appended")
writeXml("appended_raw_zlib_blocks", hexa(), "Appended", encode=False, header=32, blockSize=64)
writeXml("voxel", grid(VTK_VOXEL, VTK_DOUBLE), "Appended")
writeXml("tetra", grid(VTK_TETRA, VTK_DOUBLE), "Ascii", None)
writeXml("lz4", hexa(), "Appended", "lz4")
