#ifndef PYTHON_FEM_HPP___
#define PYTHON_FEM_HPP___
#ifdef NGS_PYTHON

#include <core/register_archive.hpp>
#include <coefficient.hpp>
#include <finiteelement.hpp>
#include <intrule.hpp>

namespace nanobind::detail
{
  // entries in a numpy array are numpy.void so we need a type caster to MeshPoint
  template <> struct type_caster<ngfem::MeshPoint> : type_caster_base<ngfem::MeshPoint>
  {
    bool from_python (handle src, uint32_t flags, cleanup_list * cleanup) noexcept
    {
      if (type_caster_base::from_python(src, flags, cleanup)) return true;
      if (!ngstd::have_numpy || !cleanup) return false;
      try
        {
          if (!isinstance(src, module_::import_("numpy").attr("void")) ||
              !src.attr("dtype").equal(ngcore::NumpyDtype<ngfem::MeshPoint>()))
            return false;
          object pnt = nanobind::cast(ngcore::NumpyArray<ngfem::MeshPoint>(src)(0));
          cleanup->append(pnt.inc_ref().ptr());
          return type_caster_base::from_python(pnt, flags, cleanup);
        }
      catch (...)
        {
          PyErr_Clear();
          return false;
        }
    }
  };
}

namespace ngfem
{
  shared_ptr<CoefficientFunction> MakeCoefficient (py::object val);
  Array<shared_ptr<CoefficientFunction>> MakeCoefficients (py::object py_coef);

  template <typename FUNC>
  void ExportStdMathFunction(py::module_ &m, string name, string description)
  {
    static RegisterClassForArchive<cl_UnaryOpCF<FUNC>, CoefficientFunction> reguopcf;

    m.def (name.c_str(), [name] (py::object x) -> py::object
              {
                FUNC func;
                py::extract<double> ed(x);
                if (ed.check()) return py::cast(func(ed()));
                if (py::extract<Complex> (x).check())
                  return py::cast(func(py::extract<Complex> (x)()));
                if (py::extract<shared_ptr<CoefficientFunction>>(x).check())
                  {
                    auto coef = py::extract<shared_ptr<CoefficientFunction>>(x)();
                    return py::cast(UnaryOpCF(coef, func, FUNC::Name()));
                  }
                throw py::type_error (string("can't compute math-function, type = ")
                                      + typeid(FUNC).name());
              }, py::arg("x"), description.c_str());
  }

  template <typename FUNC>
  void ExportStdMathFunction_(py::module_ &m, string name,
                              string description)
  {
    static RegisterClassForArchive<cl_UnaryOpCF<FUNC>, CoefficientFunction> reguopcf;

    m.def(name.c_str(), [](double x)
    {
        FUNC func;
        return func(x);
    }, py::arg("x"), description.c_str());
    m.def(name.c_str(), [](Complex x)
    {
        FUNC func;
        return func(x);
    }, py::arg("x"), description.c_str());
    m.def(name.c_str(), [] (shared_ptr<CoefficientFunction> x) -> shared_ptr<CoefficientFunction> {
        FUNC func;
        return func(x);
      }, py::arg("x"), description.c_str());
    // numpy arrays
    m.def(name.c_str(), PyVectorize([](py::object x) -> py::object
    {
        FUNC func;
        if (py::isinstance<py::float_>(x) || py::isinstance<py::int_>(x))
          return py::cast(func(py::cast<double>(x)));
        return py::cast(func(py::cast<Complex>(x)));
    }), description.c_str());
  }
  

  template <typename FUNC>
  void ExportStdMathFunction2(py::module_ &m, string name, string description, string arg0="x", string arg1="y")
  {
    static RegisterClassForArchive<cl_BinaryOpCF<FUNC>, CoefficientFunction> regbinopcf;

    m.def(name.c_str(), [](double x, double y)
    {
        FUNC func;
        return func(x,y);
    }, py::arg(arg0.c_str()), py::arg(arg1.c_str()), description.c_str());
    m.def(name.c_str(), [](Complex x, Complex y)
    {
        FUNC func;
        return func(x,y);
    }, py::arg(arg0.c_str()), py::arg(arg1.c_str()), description.c_str());
    m.def(name.c_str(),
          [](shared_ptr<CoefficientFunction> x,
             shared_ptr<CoefficientFunction> y)
          -> shared_ptr<CoefficientFunction>
    {
      if constexpr (requires { FUNC::Create(x, y); })
        return FUNC::Create(x, y);
      else
        {
          FUNC func;
          return BinaryOpCF(x, y, func, FUNC::Name());
        }
    }, py::arg(arg0.c_str()), py::arg(arg1.c_str()), description.c_str());
    // numpy arrays
    m.def(name.c_str(), PyVectorize([](py::object x, py::object y) -> py::object
    {
        FUNC func;
        double dx, dy;
        if (py::try_cast(x, dx) && py::try_cast(y, dy))
          return py::cast(func(dx, dy));
        Complex cx, cy;
        if (py::try_cast(x, cx) && py::try_cast(y, cy))
          return py::cast(func(cx, cy));
        throw py::next_overload();
    }), description.c_str());
  }


} // namespace ngfem

#endif // NGS_PYTHON
#endif // PYTHON_FEM_HPP___
