#ifdef NGS_PYTHON

#include "python_ngstd.hpp"
#include "gpuwrapper.hpp"
#include "gpukernel.hpp"
#include "tinybla.hpp"
#include <Python.h>



PythonEnvironment pyenv;


using std::ostringstream;
namespace ngstd {
  bool have_numpy = false;
}

const char* docu_string(const char* str)
{
  if(getenv("NETGEN_DOCUMENTATION_RST_FORMAT"))
    return str;
  std::string replacement(str);
  bool replaced = false;
  while(true)
    {
      auto start_pos = replacement.find(":any:`");
      if(start_pos==std::string::npos)
        break;
      else
        replaced = true;
      auto rest = replacement.substr(start_pos+6); //first character after ":any:`"
      auto inner_end = rest.find("<");
      auto end = rest.find("`");
      if(inner_end==std::string::npos)
        inner_end = end;
      replacement.replace(start_pos,end+7,rest.substr(0,inner_end)); 
    }
  if(!replaced)
    return str;
  char * newchar = new char[replacement.size()+1];
  std::copy(replacement.begin(),replacement.end(),newchar);
  newchar[replacement.size()] = '\0';
  return newchar;
}


template<typename T, typename TSCAL, typename TCLASS>
void PyDefVecBuffer( TCLASS & c )
{
  c.def(PyBufferDef([](T &self) -> PyBuffer {
      return PyBuffer(
         &self[0],                                     /* Pointer to buffer */
         sizeof(TSCAL),                                /* Size of one scalar */
         PyFormat<TSCAL>(),       /* Python struct-style format descriptor */
         1,                                            /* Number of dimensions */
         { self.Size() },                              /* Buffer dimensions */
         { sizeof(TSCAL)*(self.Addr(1)-self.Addr(0)) } /* Strides (in bytes) for each index */
         );
    }));
}




static void ExportGPU (py::module_ & m)
{
  using namespace ngs_gpu;

  py::enum_<MemType> (m, "MemType", py::is_arithmetic())
    .value("Device", MemType::Device)
    .value("Shared", MemType::Shared)
    ;

  // a device buffer with a numpy dtype: sizes and offsets count elements
  struct PyGPUBuffer
  {
    shared_ptr<Buffer> buf;
    py::object dtype;
    size_t ItemSize() const { return py::cast<size_t>(dtype.attr("itemsize")); }
    size_t Size() const { return buf->Size() / ItemSize(); }
  };

  // numpy dtype -> kernel argument type
  static auto argtype = [] (const py::object & dt)
  {
    ArgType::Kind k = ArgType::Unknown;
    switch (py::cast<std::string>(dt.attr("kind"))[0])
      {
      case 'f': k = ArgType::Float; break;
      case 'i': k = ArgType::Int; break;
      case 'u': k = ArgType::UInt; break;
      case 'b': k = ArgType::Bool; break;
      case 'c': k = ArgType::Complex; break;
      default: break;
      }
    return ArgType (k, unsigned(py::cast<size_t>(dt.attr("itemsize"))));
  };

  py::class_<PyGPUBuffer>(m, "GPUBuffer", PyBufferProtocol<PyGPUBuffer>())
    .def_prop_ro("size", &PyGPUBuffer::Size, "number of elements")
    .def_prop_ro("nbytes", [](PyGPUBuffer & self) { return self.buf->Size(); })
    .def_prop_ro("dtype", [](PyGPUBuffer & self) { return self.dtype; })
    .def_prop_ro("memtype", [](PyGPUBuffer & self) { return self.buf->GetMemType(); })
    .def_prop_ro("host_visible",
                           [](PyGPUBuffer & self) { return self.buf->HostPtr() != nullptr; })
    .def_prop_ro("__cuda_array_interface__", [](PyGPUBuffer & self)
         {
           // for cupy/numba/torch; queued kernels are finished first, the
           // consumer must keep this object alive while it uses the pointer
           auto ptr = self.buf->DevicePtr();
           if (!ptr) throw Exception("__cuda_array_interface__: not a cuda buffer");
           GetDevice()->DefaultQueue()->Finish();
           py::dict cai;
           cai["version"] = 3;
           cai["shape"] = py::make_tuple(self.Size());
           cai["typestr"] = self.dtype.attr("str");
           cai["data"] = py::make_tuple(ptr, false);
           cai["strides"] = py::none();
           return cai;
         }, "cuda array interface of the buffer (cuda backend only)")
    .def("__len__", &PyGPUBuffer::Size)
    .def("H2D", [](PyGPUBuffer & self, py::object obj, size_t offset)
         {
           PyArray a(py::module_::import_("numpy").attr("ascontiguousarray")(obj, py::arg("dtype")=self.dtype));
           PyBufferView av;
           av.Acquire(a.Object());
           size_t n = a.size();
           if (offset > self.Size() || n > self.Size() - offset)
             throw py::index_error("GPUBuffer.H2D: does not fit");
           self.buf->H2D (av.Ptr(), n*self.ItemSize(), offset*self.ItemSize());
         }, py::arg("array"), py::arg("offset")=0,
         "upload an array (converted to the buffer's dtype), offset in elements")
    .def("D2H", [](PyGPUBuffer & self, py::object nobj, size_t offset)
         {
           if (offset > self.Size())
             throw py::index_error("GPUBuffer.D2H: offset out of range");
           size_t n = nobj.is_none() ? self.Size()-offset : py::cast<size_t>(nobj);
           if (n > self.Size() - offset)
             throw py::index_error("GPUBuffer.D2H: does not fit");
           py::object a = py::module_::import_("numpy").attr("empty")(n, self.dtype);
           PyBufferView av;
           av.Acquire(a, PyBUF_STRIDES | PyBUF_FORMAT | PyBUF_WRITABLE);
           self.buf->D2H (av.Ptr(), n*self.ItemSize(), offset*self.ItemSize());
           return a;
         }, py::arg("n")=py::none(), py::arg("offset")=0,
         "download n elements (default: all) as a numpy array, offset in elements")
    // numpy view without a copy, host visible buffers only
    .def(PyBufferDef([](PyGPUBuffer & self) -> PyBuffer
         {
           void * ptr = self.buf->HostPtr();
           if (!ptr)
             throw Exception("GPUBuffer is not host visible, use D2H");
           return PyBuffer(ptr, Py_ssize_t(self.ItemSize()),
                                   py::cast<std::string>(self.dtype.attr("char")),
                                   1, { Py_ssize_t(self.Size()) }, { Py_ssize_t(self.ItemSize()) });
         }))
    .def("numpy", [](py::object self)
         {
           if (!py::cast<PyGPUBuffer&>(self).buf->HostPtr())
             throw Exception("GPUBuffer.numpy: not host visible, use D2H");
           return py::module_::import_("numpy").attr("asarray")(self);
         }, "numpy view of a host visible buffer, no copy")
    .def("__str__", [](PyGPUBuffer & self)
         { return "GPUBuffer, size = " + ToString(self.Size()) + ", dtype = "
             + py::cast<std::string>(py::str(self.dtype)); })
    ;

  py::class_<Kernel>(m, "GPUKernel")
    .def_prop_ro("name", &Kernel::Name)
    .def("Info", [](Kernel & self, size_t groupsize)
         {
           auto ki = self.Info(groupsize);
           py::dict d;
           d["registers"] = ki.registers; d["local_bytes"] = ki.local_bytes;
           d["shared_bytes"] = ki.shared_bytes;
           d["max_threads_per_group"] = ki.max_threads_per_group;
           d["max_groups_per_unit"] = ki.max_groups_per_unit;
           return d;
         }, py::arg("groupsize") = 0, "resource usage: registers, local, shared, occupancy")
    .def_prop_ro("signature", [](Kernel & self) -> py::object
         {
           auto sig = self.Signature();
           if (!sig) return py::none();
           py::list l;
           for (auto & a : sig->args)
             l.append (py::make_tuple (a.kind == KernelSignature::Buffer ? "buffer" :
                                       a.kind == KernelSignature::Value ? "value" : "?",
                                       a.type.ToString(), a.name));
           return l;
         }, "declared arguments as (kind, type, name), None if not declared with KERNEL(...)")
    .def("__str__", [](Kernel & self) { return "GPUKernel " + self.Name(); })
    ;

  py::class_<Library>(m, "GPULibrary")
    .def("GetKernel", &Library::GetKernel, py::arg("name"))
    ;

  py::class_<Program>(m, "GPUProgram", "a recorded sequence of kernel launches, see GPUQueue.BeginRecording")
    .def("Run", &Program::Run, "replay all launches")
    .def("__len__", &Program::Size)
    .def("__repr__", [] (Program & p) { return "GPUProgram with " + ToString(p.Size()) + " launches"; })
    ;

  py::class_<Queue>(m, "GPUQueue")
    .def("Launch", [](Queue & self, shared_ptr<Kernel> kernel,
                      std::vector<unsigned> groups, std::vector<unsigned> groupsize,
                      py::list args, size_t group_memory)
         {
           auto dim = [](std::vector<unsigned> & v, const char * what)
           {
             if (v.empty() || v.size() > 3)
               throw Exception(string("GPUQueue.Launch: ")+what+" needs 1 to 3 entries");
             v.resize(3, 1);
             return Dim3(v[0], v[1], v[2]);
           };

           auto npgeneric = py::module_::import_("numpy").attr("generic");
           std::vector<KernelArg> kargs;
           for (auto arg : args)
             {
               if (py::isinstance<PyGPUBuffer>(arg))
                 {
                   auto & b = py::cast<PyGPUBuffer&>(arg);
                   kargs.push_back (KernelArg(b.buf).WithType(argtype(b.dtype)));
                 }
               else if (py::isinstance(arg, npgeneric))
                 {
                   // numpy scalar: passed with its own dtype (np.float64 -> double)
                   py::bytes bytes = py::borrow<py::bytes>(arg.attr("tobytes")());
                   py::object dt = py::module_::import_("numpy").attr("dtype")(arg.attr("dtype"));
                   kargs.push_back (KernelArg(bytes.c_str(), bytes.size(), argtype(dt)));
                 }
               else if (py::isinstance<py::float_>(arg))
                 kargs.push_back (KernelArg(py::cast<float>(arg)));   // Metal is fp32
               else if (py::isinstance<py::int_>(arg))
                 kargs.push_back (KernelArg(py::cast<int32_t>(arg)));
               else
                 throw Exception("GPUQueue.Launch: argument must be GPUBuffer, numpy scalar, float or int");
             }

           self.Launch (*kernel, dim(groups, "groups"), dim(groupsize, "groupsize"),
                        kargs, group_memory);
         },
         py::arg("kernel"), py::arg("groups"), py::arg("groupsize"),
         py::arg("args")=py::list(), py::arg("group_memory")=0)
    .def("Finish", &Queue::Finish)
    .def("BeginRecording", &Queue::BeginRecording,
         "record the following launches into a program instead of running them")
    .def("EndRecording", &Queue::EndRecording, "stop recording, returns the GPUProgram")
    .def_prop_ro("recording", &Queue::IsRecording)
    ;

  py::class_<Device>(m, "GPUDevice")
    .def_prop_ro("name", &Device::Name)
    .def_prop_ro("has_float64", &Device::HasFloat64)
    .def_prop_ro("unified_memory", &Device::IsUnifiedMemory)
    .def_prop_ro("max_threads_per_group", &Device::MaxThreadsPerGroup)
    .def_prop_ro("simd_width", &Device::SimdWidth)
    .def("NewBuffer", [](Device & self, size_t size, py::object dtype, MemType mt)
         {
           py::object dt = py::module_::import_("numpy").attr("dtype")(dtype);
           return make_shared<PyGPUBuffer> (PyGPUBuffer{ self.NewBuffer(size*py::cast<size_t>(dt.attr("itemsize")), mt), dt });
         }, py::arg("size"), py::arg("dtype"), py::arg("memtype")=MemType::Shared,
         "buffer of size elements of dtype")
    .def("NewBuffer", [](Device & self, py::object arraylike, MemType mt)
         {
           // dtype, size and contents from the array, multi-dim arrays are flattened
           PyArray a(py::module_::import_("numpy").attr("ascontiguousarray")(arraylike));
           PyBufferView av;
           av.Acquire(a.Object());
           size_t nbytes = a.size() * a.dtype().itemsize();
           auto buf = self.NewBuffer (nbytes, mt);
           buf->H2D (av.Ptr(), nbytes);
           return make_shared<PyGPUBuffer> (PyGPUBuffer{ buf, a.dtype().Object() });
         }, py::arg("array"), py::arg("memtype")=MemType::Shared,
         "buffer with the dtype and contents of an array-like")
    .def("CompileSource", &Device::CompileSource, py::arg("source"))
    .def("DefaultQueue", &Device::DefaultQueue)
    .def("__str__", [](Device & self) { return "GPUDevice " + self.Name(); })
    ;

  m.def("GetGPUDevice", &GetDevice,
        "the GPU device, None if no backend (ngsmetal / ngscuda) is loaded");
  m.def("HasGPUDevice", &HasDevice);
  m.def("GetCPUDevice", &GetCpuDevice,
        "host reference backend, kernels compiled with the host c++ compiler");
  m.def("SetGPUDevice", [] (shared_ptr<Device> dev)
        { SetDeviceCreator ([dev]() { return dev; }); }, py::arg("device"),
        "run gpu vectors and matrices on this device, e.g. GetCPUDevice()");

  // common kernel syntax, prepend to the source given to CompileSource
  m.attr("GPUKernelPrelude") = code_gpukernel;

  // small linear algebra inside a kernel, prepend after GPUKernelPrelude
  m.attr("TinyBlaPrelude") = code_tinybla;
}


void NGS_DLL_HEADER  ExportNgstd(py::module_ & m) {
  try {
      auto numpy = py::module_::import_("numpy");
      have_numpy = !numpy.is_none();
  }
  catch(...) {}

  
  std::string nested_name = "ngstd";

  {
    // AllocationError is an NgException and a MemoryError
    py::object ngexc = py::none();
    try { ngexc = py::module_::import_("netgen.libngpy._meshing").attr("NgException"); }
    catch (py::python_error &) { }
    py::list lbases;
    if (!ngexc.is_none()) lbases.append(ngexc);
    lbases.append(py::handle(PyExc_MemoryError));
    py::tuple bases(lbases);
    static PyObject * alloc_exc = PyErr_NewException ("ngsolve.ngstd.AllocationError", bases.ptr(), nullptr);
    m.attr("AllocationError") = py::handle(alloc_exc);
    py::register_exception_translator([](const std::exception_ptr & p, void *)
    {
      try { if (p) std::rethrow_exception(p); }
      catch (const AllocationException & e) { PyErr_SetString (alloc_exc, e.what()); }
    });
  }

  ExportGPU (m);

  py::class_<DummyArgument>(m, "DummyArgument")
    .def("__bool__", []( DummyArgument &self ) { return false; } )
    .def("__repr__", [] ( DummyArgument & self) { return "<ngsolve.ngstd.DummyArgument>"; })
    ;
  
  py::class_<ngstd::LocalHeap>(m, "LocalHeap", "A heap for fast memory allocation")
     .def(py::init<size_t,const char*>(), "size"_a=1000000, "name"_a="PyLocalHeap")
    ;

  py::class_<ngstd::HeapReset>(m, "HeapReset", "stores heap-pointer on init, and resets it on exit")
    .def(py::init<LocalHeap&>(), py::arg("lh"))
    ;
  
  m.def("TestFlagsConversion", []( Flags flags) { cout << flags << endl; }, py::arg("flags") );

  py::class_<ngstd::IntRange>(m, "IntRange")
    .def( py::new_([](size_t first, size_t next)
                   {
                     if (first > next) throw py::value_error("IntRange: first > next");
                     return IntRange(first, next);
                   }), py::arg("first"), py::arg("next"))
    .def("__str__", &ToString<IntRange>)
    .def("__iter__", [] (ngstd::IntRange & i)
         { return py::make_iterator(i.begin(), i.end()); },
         py::keep_alive<0,1>())
    .def("__contains__", [] (const IntRange & self, int i)
         { return i >= self.begin() && i < self.end(); })
    .def_prop_ro("start", [](IntRange& self) { return self.First();})
    .def_prop_ro("stop", [](IntRange& self) { return self.Next();})
    .def_prop_ro("step", [](IntRange& self) { return 1; })
    ;
  
  py::class_<Archive>(m, "Archive")
      /*
    .def("__init__", [](const string & filename, bool write,
                              bool binary) -> shared_ptr<Archive>
                           {
                             if(binary) {
                               if (write)
                                return make_shared<BinaryOutArchive> (filename);
                              else
                                return make_shared<BinaryInArchive> (filename);
                              }
                              else {
                                if (write)
                                  return make_shared<TextOutArchive> (filename);
                                else
                                  return make_shared<TextInArchive> (filename);
                              }
                           })
      */
      .def(py::new_([](const string & filename, bool write,
                          bool binary) -> shared_ptr<Archive>
                       {
                         if(binary) {
                           if (write)
                             return make_shared<BinaryOutArchive> (filename);
                           else
                             return make_shared<BinaryInArchive> (filename);
                         }
                         else {
                           if (write)
                             return make_shared<TextOutArchive> (filename);
                           else
                             return make_shared<TextInArchive> (filename);
                         }
                       }), py::arg("filename"), py::arg("write"), py::arg("binary"))
    .def("__and__" , [](shared_ptr<Archive> & self, Array<int> & a) 
                                         { cout << "output array" << endl;
                                           *self & a; return self; }, py::arg("array"))
  ;

  m.def("_PickleMemory", [](py::object pickler, MemoryView& view)
        {
          pickler.attr("write")(py::bytes("\xf0"));
          size_t size = view.Size();
          pickler.attr("write")(py::bytes((char*) & size, sizeof(size_t)));
          pickler.attr("write")(py::steal(PyMemoryView_FromMemory((char*) view.Ptr(), Py_ssize_t(view.Size()), PyBUF_READ)));
        }, py::arg("pickler"), py::arg("view"));
  m.def("_UnpickleMemory", [](py::object unpickler)
        {
          auto size = *(size_t*) PyBytes_AsString(unpickler.attr("read")(sizeof(size_t)).ptr());
          char* mem = new char[size];
          constexpr int BUFFER_SIZE = 8 * 1024 * 1024; // read 8 MB
          size_t n = 0;
          while (n + BUFFER_SIZE < size)
            {
              auto buffer = unpickler.attr("read")(BUFFER_SIZE);
              memcpy(&mem[n], PyBytes_AsString(buffer.ptr()), BUFFER_SIZE);
              n += BUFFER_SIZE;
            }
          auto buffer = unpickler.attr("read")(size-n);
          memcpy(&mem[n], PyBytes_AsString(buffer.ptr()), size-n);
          unpickler.attr("append")(MemoryView(mem,size));
        }, py::arg("unpickler"));

  py::class_<MemoryView>(m, "_MemoryView")
    .def(PyPickle([](MemoryView& mv) -> py::tuple
                    {
                      if(have_numpy)
                          return py::make_tuple(true,
                                                NumpyArray<char> (mv.Size(), (char*) mv.Ptr()));
                      else
                          return py::make_tuple(false,
                                                py::bytes((char*) mv.Ptr(),
                                                          mv.Size()));
                    },
                    [](py::tuple state)
                    {
                      if(py::cast<bool>(state[0]))
                        {
                          if(!have_numpy)
                            throw Exception("Data was pickled using numpy, need numpy to unpickle it!");
                          auto array = py::cast<NumpyArray<char>>(state[1]);
                          auto size = array.size();
                          char* mem = new char[size];
                          if (size) memcpy(mem, array.data(), size);   // data(0) throws for empty arrays
                          return MemoryView (mem, size);
                        }
                      else
                        {
                          auto bytes = py::borrow<py::bytes>(state[1]);
                          char* buffer;
                          Py_ssize_t size;
                          PyBytes_AsStringAndSize(bytes.ptr(), &buffer, &size);
                          char *mem = new char[size];
                          memcpy(mem, buffer, size);
                          return MemoryView(mem, (size_t) size);
                        }
                    }))
    ;

}

#endif // NGS_PYTHON
