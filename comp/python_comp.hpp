#ifndef NGSOLVE_PYTHON_COMP_HPP
#define NGSOLVE_PYTHON_COMP_HPP

#include <python_ngstd.hpp>
#include <python_linalg.hpp>


#include "gridfunction.hpp"
#include "periodic.hpp"

namespace nanobind::detail
{
  // unregistered derived spaces (e.g. QuasiPeriodicFESpace<double>) are
  // presented as their registered base PeriodicFESpace
  template<>
  struct type_hook<ngcomp::FESpace>
  {
    static const std::type_info* get(ngcomp::FESpace* src)
    {
      if (!src) return &typeid(ngcomp::FESpace);
      if (NB_CALL(nb_type_lookup)(NB_CTX, &typeid(*src)))
        return &typeid(*src);
      if(dynamic_cast<const ngcomp::PeriodicFESpace*>(src))
        return &typeid(ngcomp::PeriodicFESpace);
      return &typeid(ngcomp::FESpace);
    }
  };
}

namespace ngcomp
{
  inline void PyCheckId (const MeshAccess & ma, ElementId ei)
  {
    PyCheckIndex (ei.Nr(), ma.GetNE(ei.VB()), "element number");
  }

  inline void PyCheckBonusOrder (int order)
  {
    if (order < -1000 || order > 1000)
      throw py::value_error("bonus_intorder " + std::to_string(order) + " out of range [-1000, 1000]");
  }

  inline void PyCheckId (const MeshAccess & ma, NodeId ni)
  {
    PyCheckIndex (ni.GetNr(), ma.GetNNodes(ni.GetType()), "node number");
  }

  // TODO: use Archive structure to pickle fespaces
  inline py::tuple fesPickle (const FESpace& fes)
  {
    auto flags = fes.GetFlags();
    auto mesh = fes.GetMeshAccess();
    auto type = fes.type;

    // orders of regions, elements and single nodes are not in the flags.
    // a linked space has the base orders in its flag orderlink
    auto & spec = fes.GetOrderSpecification();
    auto & base = *spec.base;
    bool nodes = spec.node_order_level == mesh->GetNLevels();
    bool withbase = !flags.AnyFlagDefined ("orderlink") &&
      (base.region_orders.Size() || base.element_order.Size() || base.has_links);
    if (!withbase && !nodes)
      return py::make_tuple(type,mesh,flags);

    py::list nodeorders;
    for (int i = 0; i < 3; i++)
      nodeorders.append (nodes ? py::bytes ((const char*)spec.node_order[i].Data(),
                                            spec.node_order[i].Size()*sizeof(short)) : py::bytes("", 0));
    return py::make_tuple(type,mesh,flags,
                          py::make_tuple (withbase ? py::cast(spec.base) : py::object(py::none()),
                                          nodes, nodeorders));
  }
  
  template<typename FESPACE>
  shared_ptr<FESPACE> fesUnpickle(py::tuple state)
  {
    auto mesh = py::cast<shared_ptr<MeshAccess>>(state[1]);
    auto fes = CreateFESpace(py::cast<string>(state[0]), mesh,
                             py::cast<Flags>(state[2]));
    if (state.size() > 3)
      {
        FESpace::OrderSpecification spec;
        py::tuple extra = py::borrow<py::tuple>(state[3]);
        bool creator = !extra[0].is_none();
        spec.base = creator ? py::cast<shared_ptr<FESpace::BaseOrders>>(extra[0])
          : fes->GetOrderSpecification().base;
        if (py::cast<bool>(extra[1]))
          {
            auto nodeorders = py::borrow<py::list>(extra[2]);
            for (int i = 0; i < 3; i++)
              {
                std::string s = BytesToString(nodeorders[i]);
                spec.node_order[i].SetSize (s.size()/sizeof(short));
                memcpy ((void*)spec.node_order[i].Data(), s.data(), s.size());
              }
            spec.node_order_level = mesh->GetNLevels();
          }
        fes->SetOrderSpecification (spec, creator);
      }
    fes->Update();
    fes->FinalizeUpdate();
    // MR: connect_auto_update?
    return dynamic_pointer_cast<FESPACE>(fes);
  };


  inline void connect_auto_update(FESpace* fes) {
    fes->ConnectAutoUpdate();
  }

  /*
  inline void connect_auto_update(GridFunction* gf) {
    gf->ConnectAutoUpdate();
  }
  */
  
  template <typename FES, typename BASE=FESpace>
  auto ExportFESpace (py::module_ & m, string pyname, bool module_local = false)
  {
    auto docu = FES::GetDocu();
    string docstring = docu.GetPythonDocString();
    auto pyspace = py::class_<FES, BASE> (m, pyname.c_str(), docstring.c_str());

    pyspace
      .def(py::new_([pyspace](shared_ptr<MeshAccess> ma, py::kwargs kwargs)
                    {
                      py::list info;
                      info.append(ma);
                      auto flags = CreateFlagsFromKwArgs(kwargs, pyspace, info);
                      auto fes = make_shared<FES>(ma,flags);
                      if (flags.AnyFlagDefined ("orderlink") && !fes->IsOrderLinked())
                        throw Exception ("orderlink is not available for space " + fes->GetClassName());
                      fes->Update();
                      fes->FinalizeUpdate();
                      // connect_auto_update(fes.get());
                      fes -> ConnectAutoUpdate();
                      return fes;
                    }),py::arg("mesh"), py::arg("kwargs"))

      .def(PyPickle(&fesPickle,
                    (shared_ptr<FES>(*)(py::tuple)) fesUnpickle<FES>))
      ;

    pyspace.def_static("__flags_doc__", [docu]()
                                        {
                                          py::dict flags_doc;
                                          for (auto & flagdoc : FES::GetDocu().arguments)
                                            flags_doc[get<0> (flagdoc).c_str()] = get<1> (flagdoc).c_str();
                                          return flags_doc;
                                         });
    
    return pyspace;
  }
}
#endif // NGSOLVE_PYTHON_COMP_HPP
