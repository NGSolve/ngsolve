#ifdef NGS_PYTHON

#include <regex>

#include <core/python_ngcore.hpp>

#include "../ngstd/python_ngstd.hpp"
#include "meshaccess.hpp"
#include "python_comp.hpp"
#include "../fem/python_fem.hpp"
#include "gridfunction.hpp"
#include "pmltrafo.hpp"
using namespace ngcomp;

inline auto Nr2Vert(size_t nr) {  return NodeId(NT_VERTEX,nr); };
inline auto Nr2Edge(size_t nr) {  return NodeId(NT_EDGE,nr); };
inline auto Nr2Face(size_t nr) {  return NodeId(NT_FACE,nr); };
inline auto Nr2VolElement(size_t nr) {  return ElementId(VOL,nr); };

  class LocalHCF : public CoefficientFunctionNoDerivative
  {
  public:
    shared_ptr<netgen::LocalH> loch;
    LocalHCF (shared_ptr<netgen::LocalH> loch_ ) :
        CoefficientFunctionNoDerivative(1, false),
        loch(loch_)
      { ; }

    virtual double Evaluate (const BaseMappedIntegrationPoint & ip) const override
    {
       auto p = ip.GetPoint();
       return loch->GetH({p[0], p[1], p.Size()>2 ? p[2] : 0.0 });
    }

      using CoefficientFunctionNoDerivative::Evaluate;
  };

  class GeoParamCF : public CoefficientFunctionNoDerivative
  {
  public:
    shared_ptr<MeshAccess> ma;
    GeoParamCF (shared_ptr<MeshAccess> ma_) :
        CoefficientFunctionNoDerivative(2, false),
        ma(ma_)
      { ; }

    virtual double Evaluate (const BaseMappedIntegrationPoint & ip) const override
    {
        throw Exception("GeoParamCF - no scalar evalute");
    }

    virtual void Evaluate (const BaseMappedIntegrationPoint & ip, FlatVector<> result) const override
    {
       const ElementTransformation & trafo = ip.GetTransformation();
       ElementId ei = trafo.GetElementId();
       result = 0.0;
       if((ma->GetDimension() == 3 && ei.VB() == BND) || (ma->GetDimension()==2 && ei.VB() == VOL))
       {
           const auto & el = (*ma->GetNetgenMesh())[netgen::SurfaceElementIndex::FromNr0(ei.Nr())];
           Mat<4,2> vals;
           auto np = el.GetNP();
           for(auto i : Range(np))
               vals.Row(i) = Vec<2>{el.GeomInfoPi(i+1).u, el.GeomInfoPi(i+1).v};

           const auto & p = ip.IP();
           ArrayMem<double, 4> lam;
           auto p0 = p(0);
           auto p1 = p(1);
           if(np==3)
               lam = {p0, p1, 1-p0-p1};
           if(np==4)
               lam = {(1-p0)*(1-p1), p0*(1-p1), p0*p1, (1-p0)*p1};

           for(auto i : Range(lam))
               result += lam[i] * vals.Row(i);
       }
    }

      using CoefficientFunctionNoDerivative::Evaluate;
  };


void ExportPml(py::module_ &m);

// MeshAccess construction writes netgen's global mesh pointer
static std::mutex & NetgenGlobalMeshMutex()
{
  static std::mutex m;
  return m;
}

void ExportNgcompMesh (py::module_ &m)
{
  py::module_ pml = m.def_submodule("pml", "module for perfectly matched layers");
  ExportPml(pml);


  
  py::enum_<VorB>(m, "VorB", py::is_arithmetic(), "Enum specifying the codimension. VOL is volume, BND is boundary and BBND is codimension 2 (edges in 3D, points in 2D)")
    .value("VOL", VOL)
    .value("BND", BND)
    .value("BBND", BBND)
    .value("BBBND", BBBND)
    .export_values()
    .def("__call__", [](VorB vb, string name) { return RegionDescriptor{vb, name}; })
    ;

  // as flag values they go to the C++ constructors unchanged
  RegisterPyArchiveCaster<RegionDescriptor>();
  RegisterPyArchiveCaster<MixedRegionDescriptor>();
  py::class_<RegionDescriptor>(m, "RegionDescriptor")
    .def(PyPickle([](const RegionDescriptor & rd) { return py::make_tuple(rd.vb, rd.name); },
                    [](py::tuple state) { return RegionDescriptor { py::cast<VorB>(state[0]), py::cast<string>(state[1]) }; }))
    .def(~py::self)
    .def(py::self+py::self)    
    .def("__or__", [](const RegionDescriptor & a, const RegionDescriptor & b) -> py::object
         {
           if (a.vb == b.vb)
             return py::cast(a + b);
           return py::cast(MixedRegionDescriptor(a) | MixedRegionDescriptor(b));
         }, py::is_operator(), py::arg("other").noconvert(),
         "union: a RegionDescriptor for the same VorB, a MixedRegionDescriptor otherwise")
    .def("__or__", [](const RegionDescriptor & a, const MixedRegionDescriptor & b)
         { return MixedRegionDescriptor(a) | b; }, py::is_operator(), py::arg("other").noconvert())
    .def("__repr__", &ToString<RegionDescriptor>)
    .def_prop_ro("vb", [](RegionDescriptor&rd) { return rd.vb; })
    .def_prop_ro("name", [](RegionDescriptor&rd) { return rd.name; })
    ;

  py::class_<MixedRegionDescriptor>(m, "MixedRegionDescriptor", docu_string(R"raw_string(
Name patterns for regions of several codimensions, without a mesh:
BND("bot") | BBBND("pin"). A mesh turns it into a MixedRegion: mesh[descriptor].
)raw_string"))
    .def(py::init<const RegionDescriptor&>(), py::arg("descriptor"))
    .def(PyPickle([](const MixedRegionDescriptor & rd)
                    { return py::make_tuple(rd.names[0], rd.names[1], rd.names[2], rd.names[3]); },
                    [](py::tuple state)
                    {
                      MixedRegionDescriptor rd;
                      for (int i = 0; i < 4; i++)
                        rd.names[i] = py::cast<optional<string>>(state[i]);
                      return rd;
                    }))
    .def("__or__", [](const MixedRegionDescriptor & a, const MixedRegionDescriptor & b) { return a | b; },
         py::is_operator())
    .def("__getitem__", [](const MixedRegionDescriptor & self, VorB vb) -> optional<RegionDescriptor>
         {
           if (!self.names[vb]) return nullopt;
           return RegionDescriptor { vb, *self.names[vb] };
         }, "RegionDescriptor of the given VorB, None if there is none")
    .def("__repr__", &ToString<MixedRegionDescriptor>)
    ;
  py::implicitly_convertible <RegionDescriptor, MixedRegionDescriptor> ();

  
  py::class_<ElementId>(m, "ElementId", docu_string(R"raw_string(
An element identifier containing element number and Volume/Boundary flag

3 __init__ overloads:

1)

Parameters:

vb : ngsolve.comp.VorB
  input Volume or Boundary (VOL, BND, BBND, BBBND)

nr : int
  input element number


2)

Parameters:

nr : int
  input element number


3)

Parameters:

el : ngcomp::Ngs_Element
  input Ngs element

)raw_string"))
    .def(py::init<VorB,size_t>(), py::arg("vb"), py::arg("nr"))
    .def(py::init<size_t>(), py::arg("nr"))
    .def(py::init<Ngs_Element>(), py::arg("el"))
    .def("__str__", &ToString<ElementId>)
    .def_prop_ro("nr", &ElementId::Nr, "the element number")    
    .def("VB", &ElementId::VB, "VorB of element")
    .def_prop_ro("valid", [] (ElementId ei) { return ei.Nr() != -1; }, "is element valid")
    .def(py::self!=py::self)
    .def(py::self==py::self)
    .def("__hash__" , &ElementId::Nr)
    ;
  
  m.def("BndElementId",[] (int nr) { return ElementId(BND,nr); },
          py::arg("nr"), docu_string(R"raw_string(
Creates an element-id for a boundary element

Parameters:

nr : int
  input Bnd element number

)raw_string"))
    ;


  
  py::class_<NodeId>(m, "NodeId", "an node identifier containing node type and node nr")
    .def(py::init<NODE_TYPE,size_t>(), py::arg("type"), py::arg("nr"))
    .def("__str__", &ToString<NodeId>)
    .def("__repr__", &ToString<NodeId>)
    .def(py::self!=py::self)
    .def(py::self==py::self)
    .def("__hash__" , &NodeId::GetNr)    
    .def_prop_ro("type", &NodeId::GetType, "the node type")        
    .def_prop_ro("nr", &NodeId::GetNr, "the node number")    
    ;

  class MeshNode : public NodeId
  {
    const MeshAccess & ma;
  public:
    MeshNode (NodeId _ni, const MeshAccess & _ma)
      : NodeId(_ni), ma(_ma) { ; }
    auto & Mesh() { return ma; }
    MeshNode operator++ (int) { return MeshNode(NodeId::operator++(0),ma); }
    MeshNode operator++ () { return MeshNode(NodeId::operator++(), ma); }
    MeshNode operator+ (size_t i) { return MeshNode(NodeId::operator+(i), ma); }
  };

  // node ranges refer to the mesh, keep it alive
  static auto NodeRangeKeepingMesh = [] (shared_ptr<MeshAccess> mesh, T_Range<MeshNode> r)
    {
      py::object pr = py::cast(r);
      py::keep_alive_obj(pr, py::cast(mesh));
      return pr;
    };

  py::class_<MeshNode, NodeId>(m, "MeshNode", "a node within a mesh")
    .def_prop_ro("vertices", [](MeshNode & node) -> py::tuple
                           {
                             auto& mesh = node.Mesh();
                             switch (StdNodeType(node.GetType(), mesh.GetDimension()))
                               {
                               case NT_EDGE:
                                 return MakePyTuple(Substitute(ArrayObject(mesh.GetEdgePNums(node.GetNr())), Nr2Vert));
                               case NT_FACE:
                                 return MakePyTuple(Substitute(mesh.GetFacePNums(node.GetNr()), Nr2Vert));
                               case NT_CELL:
                                 return MakePyTuple(Substitute(mesh.GetElPNums(ElementId(VOL, node.GetNr())),
                                                               Nr2Vert));
                               default:
                                 throw py::type_error("vertices only available for edge, face and cell nodes\n");
                               }
                           }, "tuple of global vertex numbers")
    .def_prop_ro("edges",[](MeshNode & node) -> py::tuple
                           {
                             auto& mesh = node.Mesh();
                             switch(StdNodeType(node.GetType(), mesh.GetDimension()))
                               {
                               case NT_VERTEX:
                                 {
                                   Array<int> enums;
                                   for (auto el : mesh.GetVertexElements(node.GetNr()))
                                     for (auto edge : mesh.GetElement(ElementId(VOL,el)).Edges())
                                       {
                                         auto [v0,v1] = mesh.GetEdgePNums(edge);
                                         if (v0 == node.GetNr() || v1 == node.GetNr())
                                           if (!enums.Contains(edge))
                                             enums.Append(edge);
                                       }
                                   QuickSort (enums);
                                   return MakePyTuple(Substitute(enums, Nr2Edge));
                                 }
                               case NT_FACE:
                                 return MakePyTuple(Substitute(mesh.GetFaceEdges(node.GetNr()), Nr2Edge));
                               case NT_CELL:
                                 return MakePyTuple(Substitute(mesh.GetElEdges(ElementId(VOL,node.GetNr())),
                                                               Nr2Edge));
                               default:
                                 throw py::type_error("edges only available for face and cell nodes\n");
                               }
                           }, "tuple of global edge numbers")
    .def_prop_ro("faces", [](MeshNode & node) -> py::tuple
                           {
                             auto & mesh = node.Mesh();
                             if (StdNodeType(node.GetType(), mesh.GetDimension()) == NT_VERTEX)  
                               {
                                 Array<int> fnums;
                                 for (auto el : mesh.GetVertexElements(node.GetNr()))
                                   for (auto face : mesh.GetElement(ElementId(VOL,el)).Faces())
                                     if (!fnums.Contains(face))
                                       fnums.Append(face);
                                 for (auto el : mesh.GetVertexSurfaceElements(node.GetNr()))
                                   for (auto face : mesh.GetElement(ElementId(BND,el)).Faces())
                                     if (!fnums.Contains(face))
                                       fnums.Append(face);
                                 QuickSort (fnums);
                                 return MakePyTuple(Substitute(fnums, Nr2Face));
                               }
                             if (node.GetType() == NT_EDGE)
                               {
                                 Array<int> faces;
                                 mesh.GetEdgeFaces(node.GetNr(), faces);
                                 return MakePyTuple(Substitute(faces, Nr2Face));
                               }
                             if (node.GetType() == NT_CELL)
                               return MakePyTuple(Substitute(mesh.GetElFacets(ElementId(VOL, node.GetNr())),
                                                             Nr2Face));
                             throw py::type_error("faces only available for cell nodes\n");
                           }, "tuple of global face numbers")
    
    .def_prop_ro("point", [](MeshNode & node) -> py::tuple
                           {
                             auto & mesh = node.Mesh();
                             if (node.GetType() == NT_VERTEX)
                               switch (mesh.GetDimension())
                                 {
                                 case 1:
                                   {
                                     auto p = mesh.GetPoint<1>(node.GetNr());
                                     return py::make_tuple(p(0));
                                   }
                                 case 2:
                                   {
                                     auto p = mesh.GetPoint<2>(node.GetNr());
                                     return py::make_tuple(p(0), p(1));
                                   }
                                 case 3:
                                   {
                                     auto p = mesh.GetPoint<3>(node.GetNr());
                                     return py::make_tuple(p(0), p(1), p(2));
                                   }
                                 }
                             throw py::type_error("point only available for vertex nodes\n");
                           }, "vertex coordinates")


    .def_prop_ro("elements",[](MeshNode & node) -> py::tuple
                           {
                             auto& mesh = node.Mesh();
                             switch(node.GetType())
                               {
                               case NT_VERTEX:
                                 return MakePyTuple(Substitute(mesh.GetVertexElements(node.GetNr()), Nr2VolElement));
                               case NT_EDGE:
                                 {
                                   Array<int> elnums;
                                   mesh.GetEdgeElements(node.GetNr(), elnums);
                                   return MakePyTuple(Substitute(elnums, Nr2VolElement));
                                 }
                               case NT_FACE:
                                 {
                                   Array<int> elnums;
                                   mesh.GetFaceElements(node.GetNr(), elnums);
                                   return MakePyTuple(Substitute(elnums, Nr2VolElement));
                                 }
                               default:
                                 throw py::type_error("elements only available for vertex nodes\n");
                               }
                           }, "tuple of global element-ids")
    
    ;

  py::class_<ngstd::T_Range<NodeId>>(m, "NodeRange")
    .def("__len__", &T_Range<NodeId>::Size)
    .def("__iter__", [] (ngstd::T_Range<NodeId> & r)
         { return py::make_iterator(r.begin(), r.end()); },
         py::keep_alive<0,1>())
    ;

  py::class_<ngstd::T_Range<MeshNode>>(m, "MeshNodeRange")
    .def("__len__", &T_Range<MeshNode>::Size)
    .def("__iter__", [] (ngstd::T_Range<MeshNode> & r)
         { return py::make_iterator(r.begin(), r.end()); },
         py::keep_alive<0,1>())
    .def("__getitem__", [](ngstd::T_Range<MeshNode> & r, Py_ssize_t i)
         { return r.First()+PyWrapIndex(i, r.Size()); }, py::keep_alive<0,1>())
    ;




  py::class_<Ngs_Element>(m, "Ngs_Element")
    .def_prop_ro("nr", &Ngs_Element::Nr, "the element number")    
    .def("VB", &Ngs_Element::VB, "VorB of element")
    .def_prop_ro("valid", [] (ElementId ei) { return ei.Nr() != -1; }, "is element valid")    
    .def_prop_ro("vertices", [](Ngs_Element &el)
                           {
                             return MakePyTuple(Substitute(el.Vertices(), Nr2Vert));
                           },
                           "tuple of global vertex numbers")
    .def_prop_ro("edges", [](Ngs_Element &el)
                           {
                             return MakePyTuple(Substitute(el.Edges(), Nr2Edge));
                           },
                           "tuple of global edge numbers")
    .def_prop_ro("faces", [](Ngs_Element &el)
                           {
                             return MakePyTuple(Substitute(el.Faces(), Nr2Face));
                           },
                           "tuple of global face numbers")
    .def_prop_ro("facets", [](Ngs_Element &el)
                           {
                             switch (ElementTopology::GetSpaceDim(el.GetType()))
                               {
                               case 1:
                                 return MakePyTuple(Substitute(el.Vertices(), Nr2Vert));
                               case 2:
                                 return MakePyTuple(Substitute(el.Edges(), Nr2Edge));
                               case 3:
                                 return MakePyTuple(Substitute(el.Faces(), Nr2Face));
                               default:
                                 throw Exception ("Illegal dimension in Ngs_Element.faces");
                               }
                           },
                           "tuple of global face, edge or vertex numbers")
    .def_prop_ro("elementnode", [](Ngs_Element &el)
                           {
                             switch (ElementTopology::GetSpaceDim(el.GetType()))
                               {
                               case 1:
                                 return Nr2Edge (el.Edges()[0]);
                               case 2:
                                 return Nr2Face (el.Faces()[0]);
                               case 3:
                                 return NodeId(NT_CELL, el.Nr());
                               default:
                                 throw Exception ("Illegal dimension in Ngs_Element.elementnode");
                               }
                           },
                           "inner node, i.e. cell, face or edge node for 3D/2D/1D")
    .def_prop_ro("type", [](Ngs_Element &self)
        { return self.GetType(); },
        "geometric shape of element")
    .def_prop_ro("index", [](Ngs_Element &self)
        { return self.GetIndex(); },
        "material or boundary condition index")
    .def_prop_ro("mat", [](Ngs_Element & el)
                           { return el.GetMaterial(); },
                           "material or boundary condition label")
    ;

  py::implicitly_convertible <Ngs_Element, ElementId> ();
  
  //////////////////////////////////////////////////////////////////////////////////////////

  RegisterPyArchiveCaster<Region>();
  auto cls_region = py::class_<Region>(m, "Region", "a subset of volume or boundary elements")
    .def(InitValue<Region, shared_ptr<MeshAccess>,VorB,string>(), py::arg("mesh"), py::arg("vb"), py::arg("name"))
    .def(py::new_([](shared_ptr<MeshAccess> ma, VorB vb, BitArray mask)
                  {
                    PyCheckSize (mask.Size(), ma->GetNRegions(vb), "mask size");
                    return Region(ma, vb, mask);
                  }), py::arg("mesh"), py::arg("vb"), py::arg("mask"))
    .def("Mask",[](Region & reg) { return reg.MaskPtr(); }, "BitArray mask of the region")
    .def("VB", [](Region & reg) { return VorB(reg); }, "VorB of the region")
    .def(NGSPickle<Region>())
    .def("Split", [](Region& self)
    {
      py::list regions;
      for(auto i : Range(self.Mask()))
        if(self.Mask()[i])
          {
            Region reg(self.Mesh(), self.VB());
            reg.Mask().SetBit(i);
            regions.append(reg);
          }
      return regions;
    }, "Split region in domains/surfaces/...")
    .def("Neighbours", &Region::GetNeighbours)
    .def("Boundaries", &Region::GetBoundaries)
    .def("Elements", [](const Region& self)
    {
      auto range = self.GetElements();
      return py::make_iterator(range.begin(), range.end());
    }, py::keep_alive<0,1>())
    .def_prop_ro("mesh", &Region::Mesh)
    .def("__hash__", &Region::Hash)
    .def("__eq__", &Region::operator==, py::is_operator())
    .def(py::self + py::self)
    .def(py::self + string())
    .def(py::self - py::self)
    .def(py::self - string())
    .def(py::self * py::self)
    .def(py::self * string())
    .def(~py::self)
    // .def("__ror__", [] (const Region& c2, shared_ptr<CoefficientFunction> c1) -> shared_ptr<CoefficientFunction> {
    // return make_shared<RestrictedCoefficientFunction> (c1, c2); 
    // })
    ;
  PyDefVectorized(cls_region, "__call__",
                  [](Region* reg, double x, double y, double z)
                  {
                    if(reg->VB() == BBND || reg->VB() == BBBND)
                      throw Exception("Evaluate on BBND and BBBND regions not implemented!");
                    IntegrationPoint ip;
                    int elnr;
                    Array<int> indices;
                    // TODO: Do this differently, this is super inefficient...
                    for(auto i : Range(reg->Mask()))
                      if(reg->Mask()[i])
                        {
                          indices.Append(i+1);
                        }
                    Vec<3> p(x, y, z);
                    if(reg->VB() == VOL)
                      elnr = reg->Mesh()->FindElementOfPoint(p, ip, true, &indices).Nr();
                    else if(reg->VB() == BND)
                      elnr = reg->Mesh()->FindSurfaceElementOfPoint(p, ip, true, &indices);
                    else
                      throw Exception("VorB not implemented!");
                    return MeshPoint { ip(0), ip(1), ip(2), reg->Mesh().get(), reg->VB(), elnr };
                  }, py::arg("x"), py::arg("y")=0., py::arg("z")=0., py::keep_alive<0,1>());

  py::implicitly_convertible <Region, BitArray> ();

  RegisterPyArchiveCaster<MixedRegion>();
  py::class_<MixedRegion>(m, "MixedRegion", docu_string(R"raw_string(
Selection of regions of all codimensions (VOL, BND, BBND, BBBND), one mask per VorB.
Holds exactly the listed regions; Closure() adds the incident lower-dimensional ones.
Created by combining Regions with |, e.g. mesh.Boundaries("left") | mesh.BBBoundaries("pin").
)raw_string"))
    .def(py::new_([](shared_ptr<MeshAccess> ma, optional<string> vol, optional<string> bnd,
                     optional<string> bbnd, optional<string> bbbnd)
                  {
                    MixedRegion res(ma);
                    optional<string> patterns[4] = { vol, bnd, bbnd, bbbnd };
                    for (int i = 0; i < 4; i++)
                      if (patterns[i])
                        res = res | MixedRegion(Region(ma, VorB(i), *patterns[i]));
                    return res;
                  }), py::arg("mesh"), py::arg("VOL")=py::none(), py::arg("BND")=py::none(),
         py::arg("BBND")=py::none(), py::arg("BBBND")=py::none(),
         "regex patterns per VorB, unset VorBs stay empty")
    .def(InitValue<MixedRegion, const Region&>(), py::arg("region"))
    .def("__getitem__", [](const MixedRegion & self, VorB vb) { return self[vb]; },
         "Region of the given VorB")
    .def("__or__", [](const MixedRegion & a, const MixedRegion & b) { return a | b; }, py::is_operator())
    .def("__and__", [](const MixedRegion & a, const MixedRegion & b) { return a & b; }, py::is_operator())
    .def("__sub__", [](const MixedRegion & a, const MixedRegion & b) { return a - b; }, py::is_operator())
    .def("__invert__", [](const MixedRegion & a) { return ~a; })
    // a Region is never equal to a MixedRegion (consistent with the hashes)
    .def("__eq__", [](const MixedRegion & a, const MixedRegion & b) { return a == b; },
         py::is_operator(), py::arg("other").noconvert())
    .def("__hash__", &MixedRegion::Hash)
    .def("Empty", &MixedRegion::Empty)
    .def("Boundary", &MixedRegion::Boundary, "incident regions one VorB down")
    .def("Closure", &MixedRegion::Closure, "this plus all incident lower-dimensional regions")
    .def("Star", &MixedRegion::Star, "this plus all incident higher-dimensional regions")
    .def("IsClosed", &MixedRegion::IsClosed)
    .def("IndicatorCF", &MixedRegion::IndicatorCF,
         "CoefficientFunction: 1 on elements of the selected regions of any VorB, 0 elsewhere")
    .def_prop_ro("mesh", &MixedRegion::Mesh)
    .def(NGSPickle<MixedRegion>())
    .def("__repr__", [](const MixedRegion & self)
         {
           string s = "MixedRegion(";
           bool first = true;
           for (int i = 0; i < 4; i++)
             {
               auto & mask = self.Mask(VorB(i));
               if (!mask.NumSet()) continue;
               s += string(first ? "" : ", ") + ToString(VorB(i)) + ": [";
               bool firstname = true;
               for (auto j : Range(mask.Size()))
                 if (mask[j])
                   {
                     s += string(firstname ? "" : ", ") + string(self.Mesh()->GetMaterial(VorB(i), j));
                     firstname = false;
                   }
               s += "]";
               first = false;
             }
           return s + ")";
         })
    ;
  py::implicitly_convertible <Region, MixedRegion> ();

  cls_region
    .def("__or__", [](const Region & a, const Region & b) -> py::object
         {
           if (a.VB() == b.VB())
             return py::cast(a + b);
           return py::cast(MixedRegion(a) | MixedRegion(b));
         }, py::is_operator(), py::arg("other").noconvert(),
         "union: a Region for regions of the same VorB, a MixedRegion otherwise")
    .def("__or__", [](const Region & a, const MixedRegion & b) { return MixedRegion(a) | b; },
         py::is_operator(), py::arg("other").noconvert());


/*
  //////////////////////////////////////////////////////////////////////////////////////////

  py::class_<RestrictedCoefficientFunction, CoefficientFunction>(m, "RestrictedCF")
    .def(InitShared<RestrictedCoefficientFunction, shared_ptr<CoefficientFunction>,Region>())
    ;
*/

  //////////////////////////////////////////////////////////////////////////////////////////
  
  
  typedef PML_Transformation PML;
  
  RegisterPyArchiveCaster<MeshAccess>();
  py::class_<MeshAccess> mesh_access(m, "Mesh", docu_string(R"raw_string(
NGSolve interface to the Netgen mesh. Provides access and functionality
to use the mesh for finite element calculations.

Parameters:

mesh (netgen.Mesh): a mesh generated from Netgen


)raw_string"), py::dynamic_attr());
    
  mesh_access
    .def(py::new_([](shared_ptr<netgen::Mesh> ngmesh)
                  {
                     std::lock_guard lock(NetgenGlobalMeshMutex());
                     auto mesh = make_shared<MeshAccess>(ngmesh);
                     mesh->GetNetgenMesh()->updateSignal.Connect( mesh.get(), [p=mesh.get()]
                         {
                           p->UpdateBuffers();
                         });
                     return mesh;
                  }),
         py::arg("ngmesh"),
         py::call_guard<py::gil_scoped_release>(),
         "Make an NGSolve-mesh from a Netgen-mesh")

    .def(py::new_([](const string & filename, NgMPI_Comm comm)
                  {
                    std::lock_guard lock(NetgenGlobalMeshMutex());
                    NGSOStream::SetGlobalActive (comm.Rank()==0);
                    auto mesh = make_shared<MeshAccess>(filename, comm);
                    mesh->GetNetgenMesh()->updateSignal.Connect( mesh.get(), [p=mesh.get()]
                        {
                          p->UpdateBuffers();
                        });
                    return mesh;
                  }),
         py::arg("filename"), py::arg("comm")=NgMPI_Comm{},
         py::call_guard<py::gil_scoped_release>(),
         "Load a mesh from file.\n"
         "In MPI-parallel mode the mesh is distributed over the MPI-group given by the communicator (WIP!)")
    
    .def("__eq__",
         [] (shared_ptr<MeshAccess> self, shared_ptr<MeshAccess> other)
         { return self == other; }, py::arg("mesh"))
     .def_prop_ro("comm", [](const MeshAccess& ma) -> NgMPI_Comm
                            { return ma.GetCommunicator(); },
                            "MPI-communicator the Mesh lives in")
   
    .def(NGSPickle<MeshAccess>())
    /*
    .def("LoadMesh", static_cast<void(MeshAccess::*)(const string &)>(&MeshAccess::LoadMesh),
         "Load mesh from file")
    */
    
    .def("Elements", static_cast<ElementRange(MeshAccess::*)(VorB)const> (&MeshAccess::Elements),
	 (py::arg("VOL_or_BND")=VOL), py::keep_alive<0,1>(),
         docu_string("Return an iterator over elements on VOL/BND"))

    // keep_alive by hand: py::keep_alive on overloads breaks when an overload is rejected
    .def("__getitem__", [](shared_ptr<MeshAccess> self, ElementId ei)
         {
           PyCheckId (*self, ei);
           py::object res = py::cast((*self)[ei]);
           py::keep_alive_obj(res, py::cast(self));
           return res;
         },
         "Return Ngs_Element from given ElementId")
    
    .def("__getitem__", [](shared_ptr<MeshAccess> self, NodeId ni)
         {
           PyCheckId (*self, ni);
           py::object res = py::cast(MeshNode(ni, *self));
           py::keep_alive_obj(res, py::cast(self));
           return res;
         },
         "Return MeshNode from given NodeId")

    .def ("GetNE", static_cast<size_t(MeshAccess::*)(VorB)const> (&MeshAccess::GetNE),
          docu_string("Return number of elements of codimension VorB."))
    
    .def_prop_ro("nv", &MeshAccess::GetNV, "number of vertices")
    .def_prop_ro("ne",  static_cast<size_t(MeshAccess::*)()const> (&MeshAccess::GetNE), "number of volume elements")
    .def_prop_ro("nedge", &MeshAccess::GetNEdges, "number of edges")
    .def_prop_ro("nface", &MeshAccess::GetNFaces, "number of faces")
    .def_prop_ro("nfacet", &MeshAccess::GetNFacets, "number of facets")
    .def ("nnodes", &MeshAccess::GetNNodes, "number of nodes given type")
    .def_prop_ro("dim", &MeshAccess::GetDimension, "mesh dimension")
    .def_prop_ro("ngmesh", &MeshAccess::GetNetgenMesh, "the Netgen mesh")
    .def_prop_ro("levels", &MeshAccess::GetNLevels, "multigrid levels")
    
    .def_prop_ro("vertices", [] (shared_ptr<MeshAccess> mesh)
          {
            return NodeRangeKeepingMesh (mesh, T_Range<MeshNode> (MeshNode(NodeId(NT_VERTEX, 0), *mesh),
                                      MeshNode(NodeId(NT_VERTEX, mesh->GetNNodes(NT_VERTEX)), *mesh)));
          }, "iterable of mesh vertices")
    
    .def_prop_ro("edges", [] (shared_ptr<MeshAccess> mesh)
          {
            return NodeRangeKeepingMesh (mesh, T_Range<MeshNode> (MeshNode(NodeId(NT_EDGE, 0), *mesh),
                                      MeshNode(NodeId(NT_EDGE, mesh->GetNNodes(NT_EDGE)), *mesh)));
          }, "iterable of mesh edges")
    
    .def_prop_ro("faces", [] (shared_ptr<MeshAccess> mesh)
          {
            return NodeRangeKeepingMesh (mesh, T_Range<MeshNode> (MeshNode(NodeId(NT_FACE, 0), *mesh),
                                      MeshNode(NodeId(NT_FACE, mesh->GetNNodes(NT_FACE)), *mesh)));
          }, "iterable of mesh faces")

    .def_prop_ro("facets", [] (shared_ptr<MeshAccess> mesh)
          {
            auto nt = StdNodeType(NT_FACET, mesh->GetDimension());
            return NodeRangeKeepingMesh (mesh, T_Range<MeshNode> (MeshNode(NodeId(nt, 0), *mesh),
                                      MeshNode(NodeId(nt, mesh->GetNNodes(nt)), *mesh)));
          }, "iterable of mesh facets")

    .def("nodes", [] (shared_ptr<MeshAccess> mesh, NODE_TYPE type)
         {
           return T_Range<MeshNode> (MeshNode(NodeId(type, 0), *mesh),
                                     MeshNode(NodeId(type, mesh->GetNNodes(type)),*mesh));
         }, py::arg("node_type"), py::keep_alive<0,1>(), "iterable of mesh nodes of type node_type")

    /*
    .def ("GetTrafo", 
          static_cast<ElementTransformation&(MeshAccess::*)(ElementId,Allocator&)const>
          (&MeshAccess::GetTrafo), 
          py::rv_policy::reference)
    */

    .def("GetPeriodicNodePairs", [](MeshAccess& self, NODE_TYPE type)
         {
           py::list pairs;
           for(auto idnr : Range(self.GetNPeriodicIdentifications()))
             {
               const auto& periodic_nodes = self.GetPeriodicNodes(type, idnr);
               for(auto pair : periodic_nodes)
                 pairs.append(py::make_tuple(py::make_tuple(pair[0], pair[1]),idnr));
             }
           return pairs;
         }, "returns list of periodic nodes with their identification number as [((master_nr, minion_nr),idnr),...]")
    
    .def ("GetTrafo",
          [](MeshAccess & ma, ElementId id)
          { PyCheckId (ma, id);
            return &ma.GetTrafo(id, global_alloc); }, py::arg("eid"),
          py::rv_policy::take_ownership, py::keep_alive<0,1>(), "returns element transformation of given element id")

    .def("SetDeformation", 
	 [](MeshAccess & ma, shared_ptr<GridFunction> gf)
         { ma.SetDeformation(gf); }, py::arg("gf"),
         docu_string("Deform the mesh with the given GridFunction"))

    .def("UnsetDeformation", [](MeshAccess & ma){ ma.SetDeformation(nullptr);}, "Unset the deformation")

    .def_prop_rw("deformation", 
                  &MeshAccess::GetDeformation,
                  [](MeshAccess & ma, OptPtr<GridFunction> gf) { ma.SetDeformation(gf); },
                  "mesh deformation (None removes it)")

    .def("SetPML", 
	 [](MeshAccess & ma,  shared_ptr<PML> apml, py::object definedon)
          {
            if (py::extract<int>(definedon).check())
              {
                int dom = py::extract<int>(definedon)();
                PyCheckIndex (dom-1, ma.GetNDomains(), "domain number - 1");
                ma.SetPML(apml, dom-1);
              }

            if (py::isinstance<py::str>(definedon))
              {
                std::regex pattern(py::cast<string>(definedon));
                for (int i = 0; i < ma.GetNDomains(); i++)
                  if (std::regex_match (string(ma.GetMaterial(VOL,i)), pattern))
                    ma.SetPML(apml, i);
              }
          },
         py::arg("pmltrafo"),py::arg("definedon"),
         "Set PML transformation on domain"
         )
    
    .def("UnSetPML", [](MeshAccess & ma, py::object definedon)
          {
            if (py::extract<int>(definedon).check())
              {
                int dom = py::extract<int>(definedon)();
                PyCheckIndex (dom-1, ma.GetNDomains(), "domain number - 1");
                ma.UnSetPML(dom-1);
              }

            if (py::isinstance<py::str>(definedon))
              {
                std::regex pattern(py::cast<string>(definedon));
                for (int i = 0; i < ma.GetNDomains(); i++)
                  if (std::regex_match (string(ma.GetMaterial(VOL,i)), pattern))
                    ma.UnSetPML(i);
              }
          }, py::arg("definedon"), "Unset PML transformation on domain")
    
    .def("GetPMLTrafos", [](MeshAccess & ma) 
      {
        py::list pml_trafos;
        for (int i : Range(ma.GetNDomains()))
        {
          if (ma.GetPMLTrafos()[i])
            pml_trafos.append(shared_ptr<PML>(ma.GetPMLTrafos()[i]));
          else
            pml_trafos.append(py::none());
        }
        return pml_trafos;
      },
        "Return list of pml transformations"
    )
    .def("GetPMLTrafo", [](MeshAccess & ma, int domnr) {
        PyCheckIndex (domnr-1, ma.GetNDomains(), "domain number - 1");
        if (ma.GetPMLTrafos()[domnr-1])
     	  return ma.GetPMLTrafos()[domnr-1];
        else
          throw Exception("No PML Trafo set"); 
        },
        py::arg("dom")=1,
        "Return pml transformation on domain dom"
        )

    .def("Region",
	 [](const shared_ptr<MeshAccess> & ma, VorB vb, optional<string> opt_pattern)
	  {
            if (opt_pattern)
                return Region (ma, vb, *opt_pattern);

            // empty region
            auto region = Region(ma, vb);
            region.Mask().Clear();
            return region;
	  },
         py::arg("vb"),
         py::arg("pattern") = ".*",
	 "Return boundary mesh-region matching the given regex pattern")

    .def("__getitem__",
	 [](const shared_ptr<MeshAccess> & ma, RegionDescriptor vbn) {
            return Region(ma, vbn.vb, vbn.name);
	  },
         py::arg("vbn"),
	 "Return mesh-region from RegionDescriptor object")
    .def("__getitem__",
	 [](const shared_ptr<MeshAccess> & ma, const MixedRegionDescriptor & rd) {
            return MixedRegion(ma, rd);
	  },
         py::arg("descriptor"),
	 "Return MixedRegion from a MixedRegionDescriptor, e.g. mesh[BND('bot') | BBBND('pin')]")

    
    .def("GetMaterials",
	 [](const MeshAccess & ma)
         {
           return MakePyTuple(ma.GetMaterials(VOL));
         },
         "Return list of material names")

    .def("Materials",
	 [](const shared_ptr<MeshAccess> & ma, string pattern) 
	  {
            return Region (ma, VOL, pattern);
	  },
         py::arg("pattern"),
	 docu_string("Return mesh-region matching the given regex pattern"))
    
    .def("Materials",
	 [](const shared_ptr<MeshAccess> & ma, vector<int> domains)
	  {
            cout << "warning: Materials( [int list] ) is deprecated, pls generate Region" << endl;
            BitArray mask(ma->GetNDomains());
            mask.Clear();
            for (auto i : domains)
              if (i >= 0 && i < mask.Size())
                mask.SetBit(i);
              else
                throw Exception ("index "+ToString(i)+" out of range [0,"+ToString(mask.Size())+")");
            return Region (ma, VOL, mask);
	  },
         py::arg("domains"),
	 "Generate mesh-region by domain numbers"
         )
    
    .def("GetBoundaries",
	 [](const MeshAccess & ma)
	  {
            return MakePyTuple(ma.GetMaterials(BND));
	  },
	 "Return list of boundary condition names")

    .def("Boundaries",
	 [](const shared_ptr<MeshAccess> & ma, string pattern)
	  {
            return Region (ma, BND, pattern);
	  },
         py::arg("pattern"),
	 "Return boundary mesh-region matching the given regex pattern")

    .def("Boundaries",
	 [](const shared_ptr<MeshAccess> & ma, vector<int> bnds)
	  {
            cout << "warning: Boundaries( [int list] ) is deprecated, pls generate Region" << endl;            
            BitArray mask(ma->GetNBoundaries());
            mask.Clear();
            for (auto i : bnds)
              if (i >= 0 && i < mask.Size())
                mask.SetBit(i);
              else
                throw Exception ("boundary index "+ToString(i)+" out of range [0,"+ToString(mask.Size())+")");
            return Region (ma, BND, mask);
	  },
         py::arg("bnds"),
	 "Generate boundary mesh-region by boundary condition numbers")

    .def("GetBBoundaries",
	 [](const MeshAccess & ma)
	  {
            return MakePyTuple(ma.GetMaterials(BBND));
	  },
	 "Return list of boundary conditions for co dimension 2")
    
    .def("BBoundaries", [](const shared_ptr<MeshAccess> & ma, string pattern)
	  {
	    return Region (ma, BBND, pattern);
	  },
	 (py::arg("self"), py::arg("pattern")),
	 "Return co dim 2 boundary mesh-region matching the given regex pattern")

    .def("GetBBBoundaries",
	 [](const MeshAccess & ma)
	  {
            return MakePyTuple(ma.GetMaterials(BBBND));
	  },
	 "Return list of boundary conditions for co dimension 3")

    .def("BBBoundaries", [](const shared_ptr<MeshAccess> & ma, string pattern)
	  {
	    return Region (ma, BBBND, pattern);
	  },
	 (py::arg("self"), py::arg("pattern")),
	 "Return co dim 3 boundary mesh-region matching the given regex pattern")

    .def("MixedRegion", [](py::object self, py::kwargs kwargs)
         {
           return py::module_::import_("ngsolve.comp").attr("MixedRegion")(self, **kwargs);
         },
         "MixedRegion from regex patterns per VorB: mesh.MixedRegion(VOL='a', BND='b|c', BBND=..., BBBND=...)")

    .def("RegionCF", [](MeshAccess& self, VorB vb,
                        py::dict py_svals,
                        OptPtr<CoefficientFunction> default_value)
    {
      Array<pair<variant<string, Region>, shared_ptr<CoefficientFunction>>> vals;
      for(auto val : py_svals)
        vals.Append(make_pair(py::cast<variant<string, Region>>(val.first),
                              val.second.is_none() ? nullptr :
                              py::cast<shared_ptr<CoefficientFunction>>(val.second)));
      return self.RegionCF(vb, default_value, std::move(vals));
    }, py::arg("VorB"), py::arg("value"), py::arg("default") = nullptr,
         R"delimiter(Region wise CoefficientFunction.
First argument is VorB, defining the co-dimension,
second argument is a dict from either region names or Region objects to
CoefficientFunction (-values). Later given names/regions override earlier
values. Optional last argument (default) is the value for not given regions.
The value None leaves the region undefined, also if a default is given.
>>> sigma = mesh.RegionCF(VOL, { "steel_.*" : 2e6 }, default=0)
will create a CF being 2e6 on all domains starting with 'steel_' and 0 elsewhere.
)delimiter")
    .def("RegionCF", [](MeshAccess& self, py::dict py_values,
                        OptPtr<CoefficientFunction> default_value)
    {
      Array<pair<Region, shared_ptr<CoefficientFunction>>> vals;
      for(auto val : py_values)
        {
          auto cf = val.second.is_none() ? nullptr :
            py::cast<shared_ptr<CoefficientFunction>>(val.second);
          if (py::isinstance<Region>(val.first))
            vals.Append(make_pair(py::cast<Region>(val.first), cf));
          else if (py::isinstance<MixedRegion>(val.first) || py::isinstance<RegionDescriptor>(val.first)
                   || py::isinstance<MixedRegionDescriptor>(val.first))
            {
              // one entry per VorB part
              shared_ptr<MeshAccess> spm(&self, NOOP_Deleter);
              auto mr = py::isinstance<MixedRegion>(val.first) ? py::cast<MixedRegion>(val.first)
                : MixedRegion(spm, py::cast<MixedRegionDescriptor>(val.first));
              for (auto vb : { VOL, BND, BBND, BBBND })
                if (mr.Mask(vb).NumSet())
                  vals.Append(make_pair(mr[vb], cf));
            }
          else
            throw py::type_error("RegionCF without VorB needs Region or MixedRegion objects or region descriptors as keys, e.g. mesh.Materials('iron') or VOL('iron')");
        }
      if (!vals.Size())
        throw Exception ("RegionCF: no region given (an empty MixedRegion does not select a co-dimension)");
      return self.RegionCF(default_value, vals);
    }, py::arg("values"), py::arg("default") = nullptr,
         R"delimiter(Region wise CoefficientFunction on regions of different co-dimensions.
The argument is a dict from Region or MixedRegion objects, or from region descriptors
like VOL("plate") or BND("a") | BBND("b"), to CoefficientFunction (-values),
a MixedRegion sets the value in its non-empty co-dimensions.
Later given regions override earlier values. The optional argument default is
the value for the other regions of those co-dimensions which have a given region.
Where no value is given the CoefficientFunction is undefined, evaluation throws.
The value None leaves the region undefined, also if a default is given.
>>> sigma = mesh.RegionCF({ mesh.Materials("plate") : 5e6, mesh.Boundaries("casing") : 2e6 })
will create a CF being 5e6 in the domain 'plate' and 2e6 on the boundary 'casing'.
)delimiter")

    .def("MaterialCF", [](MeshAccess& self,
                          py::dict py_svals,
                          OptPtr<CoefficientFunction> default_value)
    {
      Array<pair<variant<string, Region>, shared_ptr<CoefficientFunction>>> vals;
      for(auto val : py_svals)
        vals.Append(make_pair(py::cast<variant<string, Region>>(val.first),
                              val.second.is_none() ? nullptr :
                              py::cast<shared_ptr<CoefficientFunction>>(val.second)));
      return self.MaterialCF(default_value, std::move(vals));
    }, py::arg("values"), py::arg("default") = nullptr,
                  R"delimiter(Domain wise CoefficientFunction.
First argument is a dict from either material names or Region objects to
CoefficientFunction (-values). Later given names/regions override earlier
values. Optional last argument (default) is the value for not given materials.
The value None leaves the region undefined, also if a default is given.
>>> sigma = mesh.MaterialCF({ "steel_.*" : 2e6 }, default=0)
will create a CF being 2e6 on all domains starting with 'steel_' and 0 elsewhere.
)delimiter")

    .def("BoundaryCF", [](MeshAccess& self,
                          py::dict py_svals,
                          OptPtr<CoefficientFunction> default_value)
    {
      Array<pair<variant<string, Region>, shared_ptr<CoefficientFunction>>> vals;
      for(auto val : py_svals)
        vals.Append(make_pair(py::cast<variant<string, Region>>(val.first),
                              val.second.is_none() ? nullptr :
                              py::cast<shared_ptr<CoefficientFunction>>(val.second)));
      return self.BoundaryCF(default_value, std::move(vals));
    }, py::arg("values"), py::arg("default") = nullptr,
         R"delimiter(Boundary wise CoefficientFunction.
First argument is a dict from either boundary names or Region objects to
CoefficientFunction (-values). Later given names/regions override earlier
values. Optional last argument (default) is the value for not given boundaries.
The value None leaves the region undefined, also if a default is given.
>>> penalty = mesh.BoundaryCF({ "top" : 1e6 }, default=0)
will create a CF being 1e6 on the top boundary and 0. elsewhere.
)delimiter")
    .def("LocalHCF", [](MeshAccess& self, int layer) -> shared_ptr<CoefficientFunction>
            {
              if (!self.GetNetgenMesh()->LocalHFunctionGenerated())
                throw Exception ("LocalHCF: mesh has no local mesh-size function");
              return make_shared<LocalHCF>( self.GetNetgenMesh()->GetLocalH(layer) );
            }, py::arg("layer")=1)
    .def("GeoParamCF", [](shared_ptr<MeshAccess> self) -> shared_ptr<CoefficientFunction>
            {
              return make_shared<GeoParamCF>( self );
            })

    // TODO: explain how to mark elements
    .def("Refine",
         [](MeshAccess & ma, bool mark_surface_elements, bool onlyonce)
          {
            if (!mark_surface_elements)
              {
                for (ElementId ei : ma.Elements(BND))
                  ma.SetRefinementFlag(ei, false);
              }
            ma.Refine(onlyonce);
          },py::call_guard<py::gil_scoped_release>(),
         py::arg("mark_surface_elements")=false, py::arg("onlyonce")=false,
	 "Local mesh refinement based on marked elements, uses element-bisection algorithm")

    // Uniform refinement
    .def("RefineUniform", [](MeshAccess &ma)
    {
      auto ngmesh = ma.GetNetgenMesh();
      ngmesh->GetGeometry()->GetRefinement().Refine(*ngmesh);
      ngmesh->UpdateTopology();
      ma.updateSignal.Emit();
    }, "Uniform mesh-refinement (splitting trigs into 4, and tets into 8)")
    
    
    .def("RefineHP",
         [](MeshAccess & ma, int levels, double factor)
          {
            ma.HPRefinement(levels, factor);
            // Ng_HPRefinement(levels, factor);
            // ma.UpdateBuffers();
          },
         py::arg("levels"), py::arg("factor")=0.125,
	 "Geometric mesh refinement towards marked vertices and edges, uses factor for placement of new points")

    .def("SplitElements_Alfeld",
         [] (MeshAccess & ma)
         {
           ma.GetNetgenMeshX().SplitAlfeld();
           ma.UpdateBuffers();
         })
    .def("_updateBuffers", &MeshAccess::UpdateBuffers, "Update NGSolve mesh information, needs to be called if Netgen mesh changes")
    .def("SetRefinementFlag", [](MeshAccess & ma, ElementId ei, bool refine)
         {
           PyCheckId (ma, ei);
           ma.SetRefinementFlag (ei, refine);
         },
         py::arg("ei"), py::arg("refine"),
	 "Set refinementflag for mesh-refinement")

    .def("SetRefinementFlags", [&](MeshAccess & ma, std::vector<bool> flags)
         {
           PyCheckSize (flags.size(), ma.GetNE(VOL), "number of flags");
           for (ElementId ei : ma.Elements(VOL))
             ma.SetRefinementFlag (ei, flags[ei.Nr()]);
         }, py::arg("refine"),
	 "Set refinementflags for mesh-refinement")
    
    .def("GetParentElement", [](MeshAccess & ma, ElementId ei)
         {
           PyCheckId (ma, ei);
           return ma.GetParentElement (ei);
         },
         py::arg("ei"),
         "Return parent element id on refined mesh")

    .def("GetParentVertices", [](MeshAccess & ma, int vnum)
         {
            PyCheckIndex (vnum, ma.GetNV(), "vertex number");
            auto parents = ma.GetParentNodes (vnum);
            return py::make_tuple(parents[0], parents[1]);
          },
         py::arg("vnum"),
         "Return parent vertex numbers on refined mesh")
    
    .def("GetParentFaces", [](MeshAccess & ma, int fnum) -> py::tuple
         {
           PyCheckIndex (fnum, ma.GetNFaces(), "face number");
           if (!ma.GetNetgenMesh()->GetTopology().HasParentFaces())
             throw Exception ("GetParentFaces: mesh has no parent faces (not refined)");
           auto [info,nrs] = ma.GetParentFaces (fnum);
           if (nrs[1] == -1)
             return py::make_tuple(nrs[0]);
           else
             return py::make_tuple(nrs);
         },
         py::arg("fnum"),
         "Return parent faces")

    .def("BuildRefinementTree", &MeshAccess::BuildRefinementTree,
         py::call_guard<py::gil_scoped_release>())
    .def("RefineFromTree", &MeshAccess::RefineFromTree,
         py::call_guard<py::gil_scoped_release>())
    
    .def("GetHPElementLevel", [](MeshAccess & ma, ElementId ei)
         {
           PyCheckId (ma, ei);
           return ma.GetHPElementLevel (ei);
         },
         py::arg("ei"),
         "THIS FUNCTION IS WIP!\n Return HP-refinement level of element")
    .def("SetElementOrder",
         [](MeshAccess & ma, ElementId id, int order)
         {
           PyCheckId (ma, id);
           if (id.VB() != VOL || ma.GetDimension() < 2)
             throw Exception ("SetElementOrder: only for VOL elements of 2D and 3D meshes");
           ma.SetElOrder(id.Nr(), order);
         }, py::arg("eid"), py::arg("order"), "For backward compatibility, not recommended to use")
    .def("SetElementOrders",
         [](MeshAccess & ma, ElementId id, tuple<int,int,int> orders)
         {
           PyCheckId (ma, id);
           if (id.VB() != VOL || ma.GetDimension() < 2)
             throw Exception ("SetElementOrders: only for VOL elements of 2D and 3D meshes");
           ma.SetElOrders(id.Nr(), get<0>(orders), get<1>(orders), get<2>(orders));
         }, py::arg("eid"), py::arg("orders"), "Set anisotropic element order (expert only)")
    
    .def("Curve", //  &MeshAccess::Curve,
         [] (MeshAccess * self, int order)
         {
           self->Curve(order);
           return self;
         },
         py::arg("order"),
         "Curve the mesh elements for geometry approximation of given order")

    .def("GetCurveOrder", &MeshAccess::GetCurveOrder,
	 "")

    .def("Contains",
         [](MeshAccess & ma, double x, double y, double z) 
          {
            IntegrationPoint ip;
            ElementId ei = ma.FindElementOfPoint(Vec<3>(x, y, z), ip, true);
            return !ei.IsInvalid();
          }, 
         py::arg("x") = 0.0, py::arg("y") = 0.0, py::arg("z") = 0.0
	 ,"Check if the point (x,y,z) is in the meshed domain (is inside a volume element)")
    .def("MapToAllElements", [](MeshAccess* self, IntegrationRule& rule, std::variant<VorB, Region> vb_or_reg)
         -> py::object
                             {
                               Array<MeshPoint> points;
                               {
                               py::gil_scoped_release release;
                               if (auto vb = get_if<VorB>(&vb_or_reg); vb)
                               {
                                 points.SetAllocSize(self->Elements(*vb).Size() * rule.Size());
                                 for(auto el : self->Elements(*vb))
                                   for(const auto& p : rule)
                                     points.Append({p(0), p(1), p(2), self, *vb, int(el.Nr())});
                               }

                               if (auto reg = get_if<Region>(&vb_or_reg); reg)
                               {
                                 for(auto el : self->Elements(reg->VB()))
                                   if (reg->Mask().Test(el.GetIndex()))
                                     for(const auto& p : rule)
                                       points.Append({p(0), p(1), p(2), self, reg->VB(), int(el.Nr())});
                               }
                               }
                               return MoveToNumpyArray(points);
                             })
    .def("MapToAllElements", [](MeshAccess* self, std::map<ngfem::ELEMENT_TYPE, IntegrationRule> rules, std::variant<VorB, Region> vb_or_reg,
        VorB element_boundary)
         -> py::object
                             {
                               Array<MeshPoint> points;
                               // read only: operator[] would insert from the parallel jobs
                               IntegrationRule no_rule;
                               auto rule_of = [&] (ngfem::ELEMENT_TYPE et) -> const IntegrationRule &
                               {
                                 auto it = rules.find(et);
                                 return it == rules.end() ? no_rule : it->second;
                               };
                               {
                               py::gil_scoped_release release;
                               [&] {
                               if(element_boundary != VOL)
                                 {
                                   Region reg = get_if<Region>(&vb_or_reg) ? *get_if<Region>(&vb_or_reg) : Region(self->shared_from_this(), *get_if<VorB>(&vb_or_reg), true);
                                   for(auto el : self->Elements(reg.VB()))
                                    {
                                      if (reg.Mask().Test(el.GetIndex()))
                                        {
                                          Facet2ElementTrafo trafo(el.GetType(), el.Vertices());
                                          for(int fnr : Range(el.Facets()))
                                            {
                                              for(const auto& p : rule_of(self->GetFacetType(el.Facets()[fnr])) )
                                                {
                                                  IntegrationPoint ipfac(p(0), p(1), p(2));
                                                  auto ipvol = trafo(fnr, ipfac);
                                                  points.Append({ipvol(0), ipvol(1), ipvol(2), self, reg.VB(), int(el.Nr()), int(fnr), element_boundary});
                                                }
                                            }
                                        }
                                    }
                                   return;
                               }

                               if (auto vb = get_if<VorB>(&vb_or_reg); vb)
                               {
                                 constexpr int nt = 16;
                                 // array<size_t,nt> cnt;
                                 size_t cnt[nt];
                                 ParallelJob ([&] (TaskInfo & ti)
                                              {
                                                size_t mycnt = 0;
                                                auto myrange = Range(self->GetNE(*vb)).Split (ti.task_nr, ti.ntasks);
                                                for (size_t nr : myrange)
                                                  mycnt += rule_of(self->GetElType( { *vb, nr })).Size();
                                                cnt[ti.task_nr] = mycnt;
                                              }, nt);
                                 size_t totcnt = 0;
                                 for (size_t i = 0; i < nt; i++)
                                   {
                                     auto tmp = cnt[i];
                                     cnt[i] = totcnt;
                                     totcnt += tmp;
                                   }

                                 points.SetSize(totcnt);
                                 ParallelJob ([&] (TaskInfo & ti)
                                              {
                                                size_t i = cnt[ti.task_nr];
                                                auto myrange = Range(self->GetNE(*vb)).Split (ti.task_nr, ti.ntasks);
                                                for (size_t nr : myrange)
                                                  for(const auto& p : rule_of(self->GetElType( { *vb, nr })))
                                                    points[i++] = {p(0), p(1), p(2), self, *vb, int(nr)};
                                              }, nt);
                                 
                                 /*
                                 size_t i = 0;
                                 for(auto el : self->Elements(*vb))
                                   for(const auto& p : rules[el.GetType()])
                                     // points.Append({p(0), p(1), p(2), self, *vb, int(el.Nr())});
                                     points[i++] = {p(0), p(1), p(2), self, *vb, int(el.Nr())};
                                 */
                               }

                               if (auto reg = get_if<Region>(&vb_or_reg); reg)
                               {
                                 for(auto el : self->Elements(reg->VB()))
                                   if (reg->Mask().Test(el.GetIndex()))
                                     for(const auto& p : rule_of(el.GetType()))
                                       points.Append({p(0), p(1), p(2), self, reg->VB(), int(el.Nr())});
                               }
                               }();
                               }
                               return MoveToNumpyArray(points);
                             }, py::arg("rules"), py::arg("vb_or_reg"), py::arg("element_boundary")=VOL)
    ;
    auto find_point = [](MeshAccess* ma, double x, double y, double z, VorB vb, double tol)
          {
            IntegrationPoint ip;
            ElementId ei(VOL,-1);
            if (vb == VOL)
              ei = ma->FindElementOfPoint(Vec<3>(x, y, z), ip, true, nullptr, tol);
            else if (vb == BND)
              ei = ElementId(BND, ma->FindSurfaceElementOfPoint(Vec<3>(x, y, z), ip, true));
            else
              ei = ElementId(BBND, ma->FindCD2ElementOfPoint(Vec<3>(x, y, z), ip, true));              
            return MeshPoint { ip(0), ip(1), ip(2), ma, ei.VB(), int(ei.Nr()) };
          };
    const char * call_doc = docu_string("Get a MappedIntegrationPoint in the point (x,y,z) on the matching volume (VorB=VOL, default) or surface (VorB=BND) element. BBND elements aren't supported");
    mesh_access.def("__call__", find_point,
         py::arg("x") = 0.0, py::arg("y") = 0.0, py::arg("z") = 0.0,
         py::arg("VOL_or_BND") = VOL, py::arg("tol") = 1e-4,
         py::keep_alive<0,1>(),   // mesh points refer to the mesh
         call_doc);
    // vectorized: arrays (or lists) of coordinates give a structured array of MeshPoints
    mesh_access.def("__call__",
      [find_point](MeshAccess* ma, py::object x, py::object y, py::object z, VorB vb, double tol) -> py::object
          {
            if (!ngstd::detail::PyIsArrayLike(x) && !ngstd::detail::PyIsArrayLike(y) && !ngstd::detail::PyIsArrayLike(z))
              throw py::next_overload();   // scalars: the MeshPoint overload
            auto np = py::module_::import_("numpy");
            py::list bc;
            try
              {
                py::object dt = np.attr("float64");
                bc = py::list(np.attr("broadcast_arrays")(np.attr("asarray")(x, dt), np.attr("asarray")(y, dt), np.attr("asarray")(z, dt)));
              }
            catch (py::python_error &)
              {
                throw py::next_overload();
              }
            NumpyArray<double> ax(bc[0]), ay(bc[1]), az(bc[2]);
            std::vector<Py_ssize_t> shape;
            for (int i = 0; i < ax.ndim(); i++)
              shape.push_back(ax.shape(i));
            NumpyArray<MeshPoint> res(shape);
            for (size_t i = 0; i < ax.size(); i++)
              res(i) = find_point(ma, ax(i), ay(i), az(i), vb, tol);
            return res;
          },
         py::arg("x") = 0.0, py::arg("y") = 0.0, py::arg("z") = 0.0,
         py::arg("VOL_or_BND") = VOL, py::arg("tol") = 1e-4,
         py::keep_alive<0,1>(), call_doc);

  
    m.def("DefinedOnRegion",
          [] (shared_ptr<CoefficientFunction> cf, const Region & region)
          {
            if (!cf) throw Exception("DefinedOnRegion: no function given");
            return DefinedOnRegion (*cf, region);
          }, py::arg("cf"), py::arg("region"),
          docu_string(R"raw_string(The part of the region where the function is defined.

A GridFunction is defined where its space is defined and has an operator for
elements of that co-dimension (a function of a surface space is not defined on
volume elements), a region-wise function where it has an entry, an expression
where all its inputs are defined. One element per region index is asked.)raw_string"));

    m.def("BoundaryFromVolumeCF", 
          [] (shared_ptr<CoefficientFunction> vol_cf)
          { return MakeBoundaryFromVolumeCoefficientFunction(vol_cf); }, py::arg("vol_cf"),
          docu_string(R"raw_string(Allows the evaluation of volumetric functions on the boundary.

When evaluated on a boundary element, this function searches for the associated
volume element, transforms the local coordinates, and evaluates the function in the
volume. A typical use case is to visualize L2-functions, or mechanical stresses at
the boundary.

It is different from the boundary Trace()-operator. The trace provides a function
which is defined by boundary degrees of freedom only. E.g. the trace of an H(div)
function is only the normal component, while the BoundaryFromVolumeCF gives the
whole function. Obviously, the Trace() function is cheaper to evaluate.

If called on an interface, it evaluates from one side (which one is not specified).
If the function is only defined on one side, this side will be taken. One can use
a domain-wise CF to define a function only locally:
uloc = CoefficientFunction( [None, None, u, None] )
)raw_string")
          );
}







void ExportPml(py::module_ &m)
{
  typedef CoefficientFunction CF;
  typedef PML_Transformation PML;
  py::class_<PML>(m, "PML", R"raw_string(Base PML object

can only be created by generator functions. Use PML(x, [y, z]) to evaluate the scaling.)raw_string")
    .def("__call__",  [](py::args varargs) {
                      auto self = py::extract<shared_ptr<PML>>(varargs[0])();
                      int dim = self->GetDimension();
                      Vector<double> hpoint(dim);
                      hpoint = 0.;
                      for (int i : Range(min(int(py::len(varargs)-1),dim)))
                        hpoint[i] = py::extract<double>(varargs[i+1])();
                      Vector<Complex> point(dim);
                      Matrix<Complex> jac(dim,dim);
                      self->MapPointV(hpoint,point,jac);
                      return point;
                    },"map a point")
    .def("__str__", [] (shared_ptr<PML> self) { return ToString(*self); } )
    .def("call_jacobian",  [](py::args varargs) {
                      auto self = py::extract<shared_ptr<PML>>(varargs[0])();
                      int dim = self->GetDimension();
                      Vector<double> hpoint(dim);
                      hpoint = 0.;
                      for (int i : Range(min(int(py::len(varargs)-1),dim)))
                        hpoint[i] = py::extract<double>(varargs[i+1])();
                      Vector<Complex> point(dim);
                      Matrix<Complex> jac(dim,dim);
                      self->MapPointV(hpoint,point,jac);
                      return jac;
                    },"evaluate PML jacobian at point x, [y, z]")
    .def_prop_ro("dim", [] (shared_ptr<PML> self) {return self->GetDimension(); },
        "dimension")
    .def_prop_ro("PML_CF", [](shared_ptr<PML> self)->shared_ptr<CF> {
        return make_shared<PML_CF> (self);
      },
      "the scaling as coefficient function")
    .def_prop_ro("Jac_CF", [](shared_ptr<PML>self)->shared_ptr<CF> {
        return make_shared<PML_Jac> (self);
      },
      "the jacobian of the PML as coefficient function")
    .def_prop_ro("Det_CF", [](shared_ptr<PML> self)->shared_ptr<CF> {
        return make_shared<PML_Det> (self);
      },
      "the determinant of the jacobian as coefficient function")
    .def_prop_ro("JacInv_CF", [](shared_ptr<PML> self)->shared_ptr<CF> {
        return make_shared<PML_JacInv> (self);
      },
      "the inverse of the jacobian as coefficient function")
    .def("__add__", [](shared_ptr<PML> pml1, shared_ptr<PML> pml2)
         -> shared_ptr<PML>
         {
        int dim = pml1->GetDimension();
        if (pml2->GetDimension() != dim)
          throw Exception("Dimensions do not match");
        switch (dim)
          {
          case 1:
            return make_shared<SumPML<1>> (pml1,pml2);
          case 2:
            return make_shared<SumPML<2>> (pml1,pml2);
          case 3:
            return make_shared<SumPML<3>> (pml1,pml2);
          }
        throw Exception("No valid dimension");
         }, py::arg("pml"))
    ;

  m.def("Radial", [](py::object _origin, double rad, Complex alpha) -> shared_ptr<PML>{
      Vector<double> origin;
      int dim = 0;
      if (py::extract<double>(_origin).check())
        {
          dim = 1;
          origin.SetSize(1);
          origin(0)=py::extract<double>(_origin)();
        }
      else if (py::extract<py::tuple>(_origin).check())
        {
          py::tuple torigin(_origin);
          dim = py::len(torigin);
          origin.SetSize(dim);
          for (int j : Range(dim))
            origin(j)=py::extract<double>(torigin[j])();
        }
      switch (dim)
        {
        case 1:
          return make_shared<RadialPML_Transformation<1>> (rad,alpha,origin);
        case 2:
          return make_shared<RadialPML_Transformation<2>> (rad,alpha,origin);
        case 3:
          return make_shared<RadialPML_Transformation<3>> (rad,alpha,origin);
        }
      throw Exception("No valid dimension");
    },
    py::arg("origin"),py::arg("rad")=1,py::arg("alpha")=Complex(0,1),
    R"raw_string(radial pml transformation

origin is a list/tuple with as many entries as dimenson)raw_string");

  m.def("Custom", [](shared_ptr<CF> trafo, shared_ptr<CF> jac) -> shared_ptr<PML>{
      switch (trafo->Dimension())
        {
        case 1:
          return make_shared<CustomPML_Transformation<1>> (trafo,jac);
        case 2:
          return make_shared<CustomPML_Transformation<2>> (trafo,jac);
        case 3:
          return make_shared<CustomPML_Transformation<3>> (trafo,jac);
        }
      throw Exception("No valid dimension");
    },
    py::arg("trafo"),py::arg("jac"),
    R"raw_string(custom pml transformation

trafo and jac are coefficient functions of the scaling and the jacobian)raw_string")
    ;
  m.def("Cartesian", [](py::object mins,py::object maxs, Complex alpha) -> shared_ptr<PML>{
      int dim = 0;
      Matrix<double> bounds;
      if (py::extract<double>(mins).check())
        {
          dim = 1;
          bounds.SetSize(dim,2);
          bounds = 0.;
          bounds(0,0)=py::extract<double>(mins)();
        }
      else if (py::extract<py::tuple>(mins).check())
        {
          py::tuple tmins(mins);
          dim = py::len(tmins);
          bounds.SetSize(dim,2);
          bounds = 0.;
          for (int j : Range(dim))
            bounds(j,0)=py::extract<double>(tmins[j])();
        }

      if (py::extract<double>(maxs).check())
        bounds(0,1)=py::extract<double>(maxs)();

          else if (py::extract<py::tuple>(maxs).check())
          {
            py::tuple tmax(maxs);
            for (int j : Range(min(int(py::len(tmax)),dim)))
              bounds(j,1)=py::extract<double>(tmax[j])();
          }
          switch (dim)
          {
            case 1:
              return make_shared<CartesianPML_Transformation<1>> (bounds,alpha);
            case 2:
              return make_shared<CartesianPML_Transformation<2>> (bounds,alpha);
            case 3:
              return make_shared<CartesianPML_Transformation<3>> (bounds,alpha);
           }
          throw Exception("No valid dimension");
        },
        py::arg("mins"),py::arg("maxs"), py::arg("alpha")=Complex(0,1),
        R"raw_string(cartesian pml transformation

mins and maxs are tuples/lists determining the dimension)raw_string")
    ;
  m.def("HalfSpace", [](py::object point,py::object normal, Complex alpha) -> shared_ptr<PML>{
          int dim = 0;
          Vector<double> vpoint;
          Vector<double> vnormal;
          if (py::extract<double>(point).check())
          {
            dim = 1;
            vpoint.SetSize(dim);
            vpoint = 0.;
            vnormal.SetSize(dim);
            vnormal = 0.;
            vpoint(0)=py::extract<double>(point)();
          }
          else if (py::extract<py::tuple>(point).check())
          {
            py::tuple tpoint(point);
            dim = py::len(tpoint);
            vpoint.SetSize(dim);
            vnormal.SetSize(dim);
            vpoint = 0.;
            vnormal = 0.;
            for (int j : Range(dim))
              vpoint(j)=py::extract<double>(tpoint[j])();
          }

          if(py::extract<double>(normal).check())
          {
            dim = 1;
            vnormal(0)=py::extract<double>(normal)();
          }
          else if (py::extract<py::tuple>(normal).check())
          {
            py::tuple tnormal(normal);
            dim = py::len(tnormal);
            for (int j : Range(min(int(py::len(tnormal)),dim)))
              vnormal(j)=py::extract<double>(tnormal[j])();
          }
          switch (dim)
          {
            case 1:
              return make_shared<HalfSpacePML_Transformation<1>> (vpoint,vnormal,alpha);
            case 2:
              return make_shared<HalfSpacePML_Transformation<2>> (vpoint,vnormal,alpha);
            case 3:
              return make_shared<HalfSpacePML_Transformation<3>> (vpoint,vnormal,alpha);
          }
          throw Exception("No valid dimension");
        },
        py::arg("point"),py::arg("normal"), py::arg("alpha")=Complex(0,1),
        R"raw_string(half space pml

scales orthogonal to specified plane in direction of normal point and normal are given as tuples/lists determining the dimension)raw_string")
    ;
    m.def("BrickRadial", [](py::object mins,py::object maxs,py::object _origin, Complex alpha) {
          int dim = 0;
          Matrix<double> bounds;
          if (py::extract<double>(mins).check())
          {
            dim = 1;
            bounds.SetSize(dim,2);
            bounds = 0.;
            bounds(0,0)=py::extract<double>(mins)();
          }
          else if (py::extract<py::tuple>(mins).check())
          {
            py::tuple tmins(mins);
            dim = py::len(tmins);
            bounds.SetSize(dim,2);
            bounds = 0.;
            for (int j : Range(dim))
              bounds(j,0)=py::extract<double>(tmins[j])();
          }

          if (py::extract<double>(maxs).check())
              bounds(0,1)=py::extract<double>(maxs)();

          else if (py::extract<py::tuple>(maxs).check())
          {
            py::tuple tmax(maxs);
            for (int j : Range(min(int(py::len(tmax)),dim)))
              bounds(j,1)=py::extract<double>(tmax[j])();
          }
          Vector<double> vorigin(dim);
          vorigin = 0.;
          if (py::extract<double>(_origin).check())
          {
            vorigin(0)=py::extract<double>(_origin)();
          }
          else if (py::extract<py::tuple>(_origin).check())
          {
            py::tuple torigin(_origin);
            for (int j : Range(min(int(py::len(torigin)),dim)))
              vorigin(j)=py::extract<double>(torigin[j])();
          }
          switch (dim)
          {
            case 1:
              return shared_ptr<PML>(make_shared<BrickRadialPML_Transformation<1>> (bounds,alpha,vorigin));
            case 2:
              return shared_ptr<PML>(make_shared<BrickRadialPML_Transformation<2>> (bounds,alpha,vorigin));
            case 3:
              return shared_ptr<PML>(make_shared<BrickRadialPML_Transformation<3>> (bounds,alpha,vorigin));
          }
          throw Exception("No valid dimension");
        },
        py::arg("mins"),py::arg("maxs"), py::arg("origin")=py::make_tuple(0.,0.,0.),py::arg("alpha")=Complex(0,1),
        R"raw_string(radial pml on a brick

mins, maxs and origin are given as tuples/lists)raw_string")
      ;
    m.def("Compound", [](shared_ptr<PML> pml1,shared_ptr<PML> pml2,py::object dims1,py::object dims2)
          ->shared_ptr<PML>
          {
          int dim1 = pml1->GetDimension();
          int dim2 = pml2->GetDimension();
          int dim = dim1 + dim2;
          Vector<int> vdims1;
          Vector<int> vdims2;

          if(dims1.is_none())
          {
            vdims1.SetSize(dim1);
            for (int j : Range(dim1))
              vdims1(j)=j+1;
          }
          else if(py::isinstance<py::tuple>(dims1))
          {
            auto tdims1 = py::tuple(dims1);
            vdims1.SetSize(py::len(tdims1));
            for (int j : Range(py::len(tdims1)))
              vdims1(j)=py::cast<double>(tdims1[j]);
          }
          else
          {
            vdims1.SetSize(1);
            vdims1=py::cast<double>(dims1);
          }
          if(dims2.is_none())
          {
            vdims2.SetSize(dim2);
            for (int j : Range(dim2))
              vdims2(j)=j+dim1+1;
          }
          else if (py::isinstance<py::tuple>(dims2))
          {
            auto tdims2 = py::tuple(dims2);
            vdims2.SetSize(py::len(tdims2));
            for (int j : Range(py::len(tdims2)))
              vdims2(j)=py::cast<double>(tdims2[j]);
          }
          else
          {
            vdims2.SetSize(1);
            vdims2=py::cast<double>(dims2);
          }
          if (vdims1.Size()!=dim1 || vdims2.Size()!=dim2)
          {
            throw Exception("Dimensions do not match");
          }
          switch (dim)
          {
            case 1:
              if (dim1==1)
                return pml1;
              else
                return pml2;
            case 2:
              switch(dim1)
              {
                case 0:
                  return shared_ptr<PML>(make_shared<CompoundPML<2,0,2>> (pml1,pml2,vdims1,vdims2));
                case 1:
                  return shared_ptr<PML>(make_shared<CompoundPML<2,1,1>> (pml1,pml2,vdims1,vdims2));
                case 2:
                  return shared_ptr<PML>(make_shared<CompoundPML<2,2,0>> (pml1,pml2,vdims1,vdims2));
              }
            case 3:
              switch(dim1)
              {
                case 0:
                  return shared_ptr<PML>(make_shared<CompoundPML<3,0,3>> (pml1,pml2,vdims1,vdims2));
                case 1:
                  return shared_ptr<PML>(make_shared<CompoundPML<3,1,2>> (pml1,pml2,vdims1,vdims2));
                case 2:
                  return shared_ptr<PML>(make_shared<CompoundPML<3,2,1>> (pml1,pml2,vdims1,vdims2));
                case 3:
                  return shared_ptr<PML>(make_shared<CompoundPML<3,3,0>> (pml1,pml2,vdims1,vdims2));
              }
          }
          throw Exception("No valid dimension");
        },
        py::arg("pml1"),py::arg("pml2"), 
        py::arg("dims1")=py::none(),py::arg("dims2")=py::none(),
        R"raw_string(tensor product of two pml transformations

        dimensions are optional, given as tuples/lists and start with 1)raw_string")
      ;
}


#endif
