/*=========================================================================

  Program:   ParaView
  Module:    TestTipsyVertexCells.cxx

  Tests the three VertexCells modes (None, Cell Vertex, Poly Vertex)
  of vtkTipsyReader on a real Tipsy binary file.

=========================================================================*/

#include "vtkTipsyReader.h"

#include "vtkCell.h"
#include "vtkCellType.h"
#include "vtkCompositeDataSet.h"
#include "vtkDataArray.h"
#include "vtkInformation.h"
#include "vtkNew.h"
#include "vtkPartitionedDataSet.h"
#include "vtkPartitionedDataSetCollection.h"
#include "vtkPointData.h"
#include "vtkPolyData.h"

#include <vtksys/CommandLineArguments.hxx>
#include <vtksys/SystemTools.hxx>

#include <iostream>
#include <map>
using namespace std;

// Checks the point-data arrays of a partition against the field table of its
// particle type (guards the offsetof()-based tables in vtkTipsyReader)
static int
CheckPointData(vtkPolyData *dataset, const string &name)
{
  static const map<string, vector<pair<string,int>>> Expected = {
    {"Gas",  {{"mass",1},{"vel",3},{"rho",1},{"temp",1},{"hsmooth",1},{"metals",1},{"phi",1}}},
    {"Dark", {{"mass",1},{"vel",3},{"eps",1},{"phi",1}}},
    {"Star", {{"mass",1},{"vel",3},{"metals",1},{"tform",1},{"eps",1},{"phi",1}}},
  };

  auto it = Expected.find(name);
  if (it == Expected.end())
  {
    cerr << "ERROR: no expected field list for partition '" << name << "'\n";
    return EXIT_FAILURE;
  }

  vtkPointData *pd = dataset->GetPointData();
  if (pd->GetNumberOfArrays() != static_cast<int>(it->second.size()))
  {
    cerr << "ERROR: partition '" << name << "': expected " << it->second.size()
         << " point-data arrays, got " << pd->GetNumberOfArrays() << "\n";
    return EXIT_FAILURE;
  }
  if (pd->HasArray("coords"))
  {
    cerr << "ERROR: partition '" << name << "': 'coords' must be the vtkPoints,"
         << " not a point-data array\n";
    return EXIT_FAILURE;
  }
  for (const auto &e : it->second)
  {
    vtkDataArray *array = pd->GetArray(e.first.c_str());
    if (!array)
    {
      cerr << "ERROR: partition '" << name << "': missing array '" << e.first << "'\n";
      return EXIT_FAILURE;
    }
    if (array->GetNumberOfComponents() != e.second)
    {
      cerr << "ERROR: partition '" << name << "': array '" << e.first << "' has "
           << array->GetNumberOfComponents() << " components, expected " << e.second << "\n";
      return EXIT_FAILURE;
    }
  }
  return EXIT_SUCCESS;
}

// Checks one partition against the requested VertexCells mode
static int
CheckPartition(vtkPolyData *dataset, int mode, const string &name)
{
  const vtkIdType nPts   = dataset->GetNumberOfPoints();
  const vtkIdType nCells = dataset->GetNumberOfCells();

  cout << "  partition '" << name << "' : " << nPts << " points, "
       << nCells << " cells\n";

  if (nPts < 1)
  {
    cerr << "ERROR: partition '" << name << "' has no points\n";
    return EXIT_FAILURE;
  }

  switch (mode)
  {
    case vertexCellType::NoCells:
      if (nCells != 0)
      {
        cerr << "ERROR: mode None: expected 0 cells, got " << nCells << "\n";
        return EXIT_FAILURE;
      }
      break;

    case vertexCellType::CellVertex:
      if (nCells != nPts)
      {
        cerr << "ERROR: mode CellVertex: expected one cell per point ("
             << nPts << "), got " << nCells << "\n";
        return EXIT_FAILURE;
      }
      if (dataset->GetNumberOfVerts() != nPts || dataset->GetNumberOfLines() ||
          dataset->GetNumberOfPolys()   || dataset->GetNumberOfStrips())
      {
        cerr << "ERROR: mode CellVertex: expected all cells in Verts\n";
        return EXIT_FAILURE;
      }
      for (vtkIdType c = 0; c < nCells; c++)
      {
        vtkCell *cell = dataset->GetCell(c);
        if (cell->GetCellType() != VTK_VERTEX || cell->GetNumberOfPoints() != 1)
        {
          cerr << "ERROR: mode CellVertex: cell " << c << " is not a VTK_VERTEX\n";
          return EXIT_FAILURE;
        }
      }
      break;

    case vertexCellType::PolyVertex:
      if (nCells != 1)
      {
        cerr << "ERROR: mode PolyVertex: expected 1 cell, got " << nCells << "\n";
        return EXIT_FAILURE;
      }
      {
        vtkCell *cell = dataset->GetCell(0);
        if (cell->GetCellType() != VTK_POLY_VERTEX ||
            cell->GetNumberOfPoints() != nPts)
        {
          cerr << "ERROR: mode PolyVertex: cell is not a VTK_POLY_VERTEX "
               << "over all " << nPts << " points\n";
          return EXIT_FAILURE;
        }
      }
      break;
  }
  return EXIT_SUCCESS;
}

// Runs the reader in mode, and validates every non-null partition
static int
RunMode(vtkTipsyReader *reader, int mode, const string &modeName)
{
  cout << "Testing VertexCells mode '" << modeName << "'\n";
  reader->SetVertexCells(mode);
  if (reader->GetVertexCells() != mode)
  {
    cerr << "ERROR: GetVertexCells() != " << modeName << "\n";
    return EXIT_FAILURE;
  }
  reader->Update();

  vtkPartitionedDataSetCollection *pdc = reader->GetOutput();
  int checked = 0;
  for (vtkIdType i = 0; i < pdc->GetNumberOfPartitionedDataSets(); i++)
  {
    vtkPartitionedDataSet *pds = pdc->GetPartitionedDataSet(i);
    if (!pds) continue;
    for (vtkIdType j = 0; j < pds->GetNumberOfPartitions(); j++)
    {
      vtkPolyData *part = vtkPolyData::SafeDownCast(pds->GetPartition(j));
      if (!part) continue;
      string name = "block";
      vtkInformation *meta = pdc->GetMetaData(i);
      if (meta && meta->Has(vtkCompositeDataSet::NAME()))
        name = meta->Get(vtkCompositeDataSet::NAME());
      if (CheckPartition(part, mode, name) != EXIT_SUCCESS)
        return EXIT_FAILURE;
      if (CheckPointData(part, name) != EXIT_SUCCESS)
        return EXIT_FAILURE;
      checked++;
    }
  }
  if (!checked)
  {
    cerr << "ERROR: mode '" << modeName << "' produced no partitions\n";
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}

int
TestTipsyVertexCells(int argc, char* argv[])
{
  string filein = "/local/data/Tipsy/hr8799_bol_bd1.017300";

  vtksys::CommandLineArguments args;
  args.Initialize(argc, argv);
  args.AddArgument(
    "-f", vtksys::CommandLineArguments::SPACE_ARGUMENT, &filein, "(the Tipsy file to read)");

  if (!args.Parse())
    {
    cerr << "TestTipsyVertexCells: options are:\n" << args.GetHelp() << "\n";
    return EXIT_FAILURE;
    }

  if (!vtksys::SystemTools::FileExists(filein.c_str()))
    {
    // signal a skip (CTest SKIP_RETURN_CODE 1) on machines without the data
    cout << "WARNING: file " << filein << " not found, skipping test\n";
    return 1;
    }

  vtkNew<vtkTipsyReader> reader;
  reader->DebugOff();
  reader->SetFileName(filein.c_str());
  reader->UpdateInformation();
  reader->SetParticleTypeToAll();
  reader->EnableAllPointArrays();

  // the setter is clamped to the valid range
  reader->SetVertexCells(-5);
  if (reader->GetVertexCells() != vertexCellType::NoCells)
    { cerr << "ERROR: SetVertexCells is not clamped to NoCells\n"; return EXIT_FAILURE; }
  reader->SetVertexCells(42);
  if (reader->GetVertexCells() != vertexCellType::PolyVertex)
    { cerr << "ERROR: SetVertexCells is not clamped to PolyVertex\n"; return EXIT_FAILURE; }

  // the convenience setters
  reader->SetVertexCellsToNone();
  if (reader->GetVertexCells() != vertexCellType::NoCells)
    { cerr << "ERROR: SetVertexCellsToNone failed\n"; return EXIT_FAILURE; }
  reader->SetVertexCellsToCellVertex();
  if (reader->GetVertexCells() != vertexCellType::CellVertex)
    { cerr << "ERROR: SetVertexCellsToCellVertex failed\n"; return EXIT_FAILURE; }
  reader->SetVertexCellsToPolyVertex();
  if (reader->GetVertexCells() != vertexCellType::PolyVertex)
    { cerr << "ERROR: SetVertexCellsToPolyVertex failed\n"; return EXIT_FAILURE; }

  if (RunMode(reader, vertexCellType::NoCells,    "None")       != EXIT_SUCCESS)
    return EXIT_FAILURE;
  if (RunMode(reader, vertexCellType::CellVertex, "CellVertex") != EXIT_SUCCESS)
    return EXIT_FAILURE;
  if (RunMode(reader, vertexCellType::PolyVertex, "PolyVertex") != EXIT_SUCCESS)
    return EXIT_FAILURE;

  cout << "All VertexCells modes passed on " << filein << "\n";
  return EXIT_SUCCESS;
}

int
main(int argc, char* argv[])
{
  return TestTipsyVertexCells(argc, argv);
}
