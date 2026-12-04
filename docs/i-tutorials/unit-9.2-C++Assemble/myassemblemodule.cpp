#include <comp.hpp>
#include <python_comp.hpp>

#include "myIntegrator.cpp"
#include "myAssembling.cpp"

   
// NGCORE_API_EXPORT: gcc gives nanobind types hidden visibility, and passes it
// on to this function - without it the symbol is not exported and not found
extern "C" NGCORE_API_EXPORT void mymodule(py::object & res) {
  // import ngsolve such that python base classes are defined    
  auto ngs = py::module_::import_("ngsolve");    

  py::module_ m = ngcore::NewPyModule("ngsolve_jit");    
    
  // ExportMyFESpace(m);

  using namespace ngfem;
  py::class_<MyLaplaceIntegrator, BilinearFormIntegrator>(m, "MyLaplace")
    .def(InitShared<MyLaplaceIntegrator, shared_ptr<CoefficientFunction>>())
    ;
  py::class_<MySourceIntegrator, LinearFormIntegrator>(m, "MySource")
    .def(InitShared<MySourceIntegrator, shared_ptr<CoefficientFunction>>())
    ;
  
  m.def ("MyAssembleMatrix",
         &ngcomp::MyAssembleMatrix,
         py::arg("fes"),py::arg("integrator"), py::arg("parallel")=false);
  
  res = m;    
}    

