#ifndef PYTHON_NGSTD_HPP___
#define PYTHON_NGSTD_HPP___
#ifdef NGS_PYTHON

#include <core/python_ngcore.hpp>
#include <ngstd.hpp>
#include <thread>
#include <iostream>

using std::string;
using std::cout;
using std::endl;

namespace ngstd {
  extern bool have_numpy;

  // numpy-vectorized version of a scalar function (replacement for py::vectorize):
  // same arity as f with python object arguments. Numbers and arrays (also
  // lists) are vectorized with numpy.vectorize, other arguments (self, enums)
  // are passed through; a failing scalar call tries the next overload.
  namespace detail
  {
    template <typename T> using PyObjectFor = py::object;

    inline bool PyIsNumber (py::handle a)
    {
      return PyFloat_Check(a.ptr()) || PyLong_Check(a.ptr()) || PyComplex_Check(a.ptr()) ||
        (py::hasattr(a, "__array__") && py::hasattr(a, "ndim") && py::cast<int>(a.attr("ndim")) == 0);
    }
    inline bool PyIsArrayLike (py::handle a)
    {
      return PyList_Check(a.ptr()) || PyTuple_Check(a.ptr()) ||
        (py::hasattr(a, "__array__") && py::hasattr(a, "ndim") && py::cast<int>(a.attr("ndim")) > 0);
    }

    template <typename F, typename Sig> struct Vectorized;
    template <typename F, typename R, typename... Args>
    struct Vectorized<F, R(Args...)>
    {
      F f;
      py::object operator() (PyObjectFor<Args>... args) const
      {
        // leaked on purpose: no python decref after interpreter shutdown
        static py::object & cf = *new py::object(py::cpp_function(f));
        bool has_array = false;
        py::set excluded;
        size_t i = 0;
        for (py::handle a : { py::handle(args)... })
          {
            if (PyIsArrayLike(a)) has_array = true;
            else if (!PyIsNumber(a)) excluded.add(i);
            i++;
          }
        try
          {
            if (!has_array)
              return cf(args...);
            return py::module_::import_("numpy").attr("vectorize")(cf, py::arg("excluded") = excluded)(args...);
          }
        catch (py::python_error & e)
          {
            if (e.matches(PyExc_TypeError))
              throw py::next_overload();
            throw;
          }
      }
    };
  }

  template <typename F>
  auto PyVectorize (F f)
  {
    return detail::Vectorized<F, py::detail::function_signature_t<F>>{ std::move(f) };
  }

  template<typename TClass, typename TFunc, typename... T>
  TClass &  PyDefVectorized(TClass & cls, const char * name, TFunc && f, T && ... args )
  {
      cls.def(name, f, args...);
      if(have_numpy)
          cls.def(name, PyVectorize(f), args...);
      return cls;
  }

  // (name, dtype, offset) field of a structured numpy dtype, see RegisterNumpyDtype
  template<typename T, typename TOffset>
  std::tuple<std::string, py::object, size_t> getNumpyFieldDescriptor(const char *name, TOffset offset) {
      return { name, NumpyDtype<T>(), size_t(offset) };
  }
}

namespace ngstd
{
  // argument checks for bindings, release builds have no range checks

  inline size_t PyCheckIndex (Py_ssize_t i, size_t n, const char * what = "index")
  {
    if (i < 0 || size_t(i) >= n)
      throw py::index_error (string(what) + " " + std::to_string(i) + " out of range, size = " + std::to_string(n));
    return i;
  }

  // negative index counts from the end
  inline size_t PyWrapIndex (Py_ssize_t i, size_t n, const char * what = "index")
  {
    return PyCheckIndex (i < 0 ? i + Py_ssize_t(n) : i, n, what);
  }

  template <typename TR>
  inline void PyCheckRange (TR r, size_t n, const char * what = "range")
  {
    if (r.First() > r.Next() || size_t(r.Next()) > n)
      throw py::index_error (string(what) + " [" + std::to_string(r.First()) + "," + std::to_string(r.Next())
                             + ") not within size " + std::to_string(n));
  }

  inline void PyCheckSize (size_t given, size_t expected, const char * what = "size")
  {
    if (given != expected)
      throw py::value_error (string(what) + " is " + std::to_string(given) + ", expected " + std::to_string(expected));
  }
}

using namespace ngstd;


// None is no valid shared_ptr argument for NGSolve classes (NGS_PYTHON_NONNULL_ARGS, see
// python_ngcore.hpp), use OptPtr where None is allowed. Add-ons keep the pybind11 default.

namespace ngstd
{
  template <typename T>
  struct OptPtr : std::shared_ptr<T>
  {
    OptPtr () = default;
    OptPtr (std::nullptr_t) { }
    OptPtr (std::shared_ptr<T> p) : std::shared_ptr<T>(std::move(p)) { }
  };
}

namespace nanobind::detail
{
  template <typename T> struct has_arg_defaults<ngstd::OptPtr<T>> : std::true_type { };

  template <typename T>
  struct type_caster<ngstd::OptPtr<T>>
  {
    using Caster = make_caster<std::shared_ptr<T>>;
    NB_TYPE_CASTER(ngstd::OptPtr<T>, const_name("Optional[") + Caster::Name + const_name("]"))

    bool from_python (handle src, uint32_t flags, cleanup_list * cleanup) noexcept
    {
      if (src.is_none())
        {
          value = ngstd::OptPtr<T>();
          return true;
        }
      Caster sub;
      if (!sub.from_python(src, flags, cleanup)) return false;
      value = ngstd::OptPtr<T>(static_cast<std::shared_ptr<T>&&>(sub));
      return true;
    }

    static handle from_cpp (const ngstd::OptPtr<T> & p, rv_policy policy, cleanup_list * cleanup) noexcept
    {
      if (!p) return none().release();
      return Caster::from_cpp(static_cast<const std::shared_ptr<T>&>(p), policy, cleanup);
    }
  };
}

struct DummyArgument {};

class PythonEnvironment
{
public:

  PythonEnvironment () { ; }

  virtual ~PythonEnvironment() { }

  auto operator[] ( const char *s )
  {
    return py::module_::import_("__main__").attr(s);
  }

  virtual void exec(const string s)
  {
    try{
      // PyRun_SimpleString is not in the limited API; plain C API since this may
      // run before any nanobind module is loaded (embedded gui)
      PyObject * globals = PyModule_GetDict(PyImport_AddModule("__main__"));
      PyObject * code = Py_CompileString(s.c_str(), "<string>", Py_file_input);
      PyObject * res = code ? PyEval_EvalCode(code, globals, globals) : nullptr;
      Py_XDECREF(code);
      if (res)
        Py_DECREF(res);
      else
        PyErr_Print();
    }
    catch (py::python_error const &e) {
      cout << "caught python error: " << e.what() << endl;
      PyErr_Print();
    }
  }

  virtual void exec_file(const string fstr) {
    string output;
    ifstream file;
    file.open(fstr.c_str());
    if (file.is_open())
    {
      while (!file.eof())
        {
          std::string line;
          std::getline(file, line);
          output += line.append("\n");
        }
    }
    file.close();
    exec(output);
  }
};



typedef py::gil_scoped_acquire AcquireGIL;
typedef py::gil_scoped_release ReleaseGIL;


using ngcore::MoveToNumpyArray;


template<typename ... Args>
inline py::object PyRange(Args ... i)
{
  constexpr size_t n = sizeof...(Args);
  static_assert(n>=1 && n<=3, "Wrong number of arguments");
  return py::module_::import_("builtins").attr("range")(i...);
}

inline py::object PyRange(IntRange i)
{
  return PyRange(i.First(), i.Next());
}

//////////////////////////////////////////////////////////////////////
template <typename T, typename TCLASS = py::class_<T> >
void PyDefToString( py::module_ &m, TCLASS &c )
{
    c.def("__str__", &ToString<T>);
    c.def("__repr__", &ToString<T>);
}

//////////////////////////////////////////////////////////////////
// SymbolTable - template

template <typename T>
class PyRef
{
  const T & ref;
public:
  PyRef (const T & aref) : ref(aref) { ; }
  const T & Cast () const { return ref; }
};

template <typename T>
inline ostream & operator<< (ostream & ost, PyRef<T> ref)
{
  ost << (ref.Cast());
  return ost;
}

template<typename T> struct PyTraits { };
template<> struct PyTraits<double> {typedef py::float_ type;};
template<> struct PyTraits<string> {typedef py::str type;};
template<> struct PyTraits<bool> {typedef py::bool_ type;};
template<> struct PyTraits<int> {typedef py::int_ type;};

template <typename T>
Table<T> makeCTable (py::list obj)
{
  size_t n = obj.size();
  Array<int> entrysize(n);

  for (size_t i = 0; i < n; i++)
    entrysize[i] = py::len(py::object(obj[i]));

  Table<T> tab(entrysize);
  for (size_t i = 0; i < n; i++)
    {
      py::object obji = obj[i];
      tab[i] = makeCArray<T> (obji);
    }
  return tab;
}

template <typename T>
py::tuple MakePyTuple (const BaseArrayObject<T> & ao)
{
  size_t s = ao.Size();
  py::tuple_builder tup(s);
  for (size_t i = 0; i < s; i++)
    tup.put(ao[i]);
  return tup.commit();
}

template <typename T>
py::list MakePyList (const BaseArrayObject<T> & ao)
{
  size_t s = ao.Size();
  py::list l;
  for (size_t i = 0; i < s; i++)
    l.append (ao[i]);
  return l;
}




template<typename T>
struct PyNameTraits<SymbolTable<T>> {
  static string GetName() { return string("SymbolTable_") + GetPyName<T>(); }
};

template<typename T>
struct PyNameTraits<PyRef<T>> {
  static string GetName() { return string("Ref_") + GetPyName<T>(); }
};

template <typename T, typename PY_T = T>
void PyExportSymbolTable (py::module_ &m)
{
  typedef SymbolTable<T> ST;

  string name = GetPyName<ST>();
  py::class_<ST>(m, name.c_str())
    .def("__str__", &ToString<ST>)
    .def("__len__", &ST::Size)
    .def("__contains__", &ST::Used)
    .def("GetName", [](ST & self, int i) { return string(self.GetName(i)); })
    .def("__getitem__", [](ST & self, string name) -> PY_T
                                        {
                                          if (!self.Used(name)) throw py::index_error();
                                          return self[name];
                                        }, py::arg("name"))
    .def("__getitem__", [](ST & self, int i) -> PY_T
                                         {
                                           if (i < 0 || i >= self.Size()) throw py::index_error();
                                           return self[i];
                                         }, py::arg("pos"))
    ;
}


// conversion not possible for shared_ptr<double>, so we have a special treatment:
template <> inline void PyExportSymbolTable<shared_ptr<double>, shared_ptr<double>> (py::module_ &m)
{
  typedef SymbolTable<shared_ptr<double>> ST;

  string name = GetPyName<ST>();
  py::class_<ST>(m, name.c_str())
    .def("__str__", &ToString<ST>)
    .def("__len__", &ST::Size)
    .def("__contains__", &ST::Used)
    .def("GetName", [](ST & self, int i) { return string(self.GetName(i)); }, py::arg("pos"))
    .def("__getitem__", [](ST & self, string name)
                                        {
                                          if (!self.Used(name)) throw py::index_error();
                                          return *self[name];
                                        }, py::arg("name"))
    .def("__getitem__", [](ST & self, int i)
                                         {
                                           if (i < 0 || i >= self.Size()) throw py::index_error();
                                           return *self[i];
                                         }, py::arg("pos"))
    ;
}

// replace docu links with plain text for help function
NGS_DLL_HEADER const char* docu_string(const char* str);

namespace ngstd
{
  // MemoryView for pickling without copying
  // doesn't provide memory management, it has to be done from the outside!
  class MemoryView
  {
  private:
    void* ptr;
    size_t size;

  public:
    MemoryView(void* aptr, size_t asize) : ptr(aptr), size(asize) { ; }

    size_t Size() const { return size; }
    void* Ptr() const { return ptr; }
  };
}

#endif // NGS_PYTHON
#endif // PYTHON_NGSTD_HPP___
