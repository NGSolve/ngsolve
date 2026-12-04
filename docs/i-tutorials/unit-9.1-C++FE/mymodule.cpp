#include <comp.hpp>
#include <python_comp.hpp>

// using namespace ngcomp;

#include "myElement.cpp"
#include "myFESpace.cpp"

   
// NGCORE_API_EXPORT: gcc gives nanobind types hidden visibility, and passes it
// on to this function - without it the symbol is not exported and not found
extern "C" NGCORE_API_EXPORT void mymodule(py::object & res) {
  cout << "called mymodule" << endl;
  // import ngsolve such that python base classes are defined    
  auto ngs = py::module_::import_("ngsolve");    

  py::module_ m = ngcore::NewPyModule("ngsolve_jit");    
    
  ExportMyFESpace(m);                                                                         
  res = m;    
}    

