#ifndef NGSOLVE_PYTHON_LINALG_HPP
#define NGSOLVE_PYTHON_LINALG_HPP

#include <la.hpp>

// The pybind11 version had a type caster that tied the lifetime of a C++
// shared_ptr<BaseMatrix> to the python object (python derived matrices).
// nanobind's shared_ptr conversion holds a python reference by itself.

#endif // NGSOLVE_PYTHON_LINALG_HPP
