#ifdef NGS_PYTHON
#include <la.hpp>
// #include <parallelngs.hpp>
#include "../parallel/parallelvector.hpp"
#include "../parallel/parallel_matrices.hpp"
#include "../ngstd/python_ngstd.hpp"
#include "sparsefactorization_interface.hpp"
#include "acceleratesparseinverse.hpp"

#ifdef USE_MKL
#include <mkl_pardiso.h>
#include <mkl_service.h>
#endif // USE_MKL

using namespace ngla;
// include netgen-header to get access to PyMPI
#include <myadt.hpp>

#include "python_linalg.hpp"

template <typename T>
Array<T> ArrayFromVector (const std::vector<T> & vec)
{
  Array<T> a (vec.size());
  for (int i = 0; i < a.Size(); i++)
    a[i] = vec[i];
  return a;
}


// matrix dimensions are int
static void PyCheckDim (size_t n, const char * what)
{
  if (n > size_t(std::numeric_limits<int>::max()))
    throw py::value_error(string(what) + " = " + ToString(n) + " exceeds the int range");
}

// bytes of one copy of v, plus object overhead
static size_t VectorBytes (const BaseVector & v)
{
  CheckAllocationSize (v.Size(), v.EntrySize()*sizeof(double), "BaseVector");
  return v.Size()*v.EntrySize()*sizeof(double) + 128;
}

static void CheckMVCompat (const MultiVector & x, const BaseVector & y)
{
  if (!x.RefVec())
    throw Exception("MultiVector without reference vector");
  if (x.RefVec()->Size() != y.Size())
    throw Exception("MultiVector inner product: vector size mismatch");
  if (x.IsComplex() != y.IsComplex())
    throw Exception("MultiVector inner product: real and complex operands cannot be mixed");
}


static void CheckMVCompat (const MultiVector & x, const MultiVector & y)
{
  if (!y.RefVec())
    throw Exception("MultiVector without reference vector");
  CheckMVCompat(x, *y.RefVec());
}


class PyLinearOperator : public BaseMatrix
{
protected:
  py::object pyop;
  size_t h, w;
  bool is_complex;
  Scalar scal = double(0);
public:
  PyLinearOperator (py::object apyop)
    : pyop(apyop)
  {
    py::object shape = pyop.attr("shape");
    h = py::cast<size_t> (shape.attr("__getitem__")(0));
    w = py::cast<size_t> (shape.attr("__getitem__")(1));

    // auto dtype = pyop.attr("dtype");
    // const auto pyarray_dtype = py::reinterpret_borrow<py::dtype>(dtype);
    auto pyarray_dtype = py::cast<py::dtype>(pyop.attr("dtype"));
    is_complex = pyarray_dtype.is(pybind11::dtype::of<Complex>());
    if (is_complex) scal = Complex(0);
    else if (pyarray_dtype.is(pybind11::dtype::of<float>())) scal = float(0);
  }

  bool IsComplex() const override { return is_complex; }
  int VHeight() const override { return h; }
  int VWidth() const override { return w; }
  VecFormat RowFormat () const override { return VecFormat(w, scal); }
  VecFormat ColFormat () const override { return VecFormat(h, scal); }

  DynamicVectorExpression Apply (const BaseVector & x, py::object & keep) const
  {
    shared_ptr<BaseVector> spx(const_cast<BaseVector*>(&x), &NOOP_Deleter);
    keep = pyop * py::cast(spx);
    DynamicVectorExpression pyv;
    try { pyv = py::cast<DynamicVectorExpression> (keep); }
    catch (py::cast_error &)
      { throw Exception("linear operator did not return a vector"); }
    if (size_t(pyv.CreateVector().Size()) != h)
      throw Exception("linear operator returned a vector of wrong size");
    return pyv;
  }

  void Mult (const BaseVector & x, BaseVector & y) const override
  {
    py::gil_scoped_acquire gil;
    py::object keep;
    Apply(x, keep).AssignTo (1, y);
  }

  void MultAdd (double s, const BaseVector & x, BaseVector & y) const override
  {
    py::gil_scoped_acquire gil;
    py::object keep;
    Apply(x, keep).AddTo (s, y);
  }
};


template<typename T>
void ExportSparseMatrix(py::module m)
{
  auto sparse = py::class_<SparseMatrix<T>, shared_ptr<SparseMatrix<T>>, BaseSparseMatrix /*, S_BaseMatrix<typename mat_traits<T>::TSCAL> */ >
    (m, (string("SparseMatrix") + typeid(T).name()).c_str(),
     "a sparse matrix in CSR storage");
  sparse.def("__getitem__",
         [](const SparseMatrix<T> & self, py::tuple t)
         {
           size_t row = t[0].cast<size_t>();
           size_t col = t[1].cast<size_t>();
           if(row >= self.Height() || col >= self.Width())
             throw py::index_error("Access (" + ToString(row) + "," + ToString(col) + ") in " + ToString(self.Height()) + "x" + ToString(self.Width()) + " matrix!");
           return self(row,col);
         }, py::arg("pos"), "Return value at given position")
    .def("__setitem__",
         [](SparseMatrix<T> & self, py::tuple t, T value)
         {
           size_t row = t[0].cast<size_t>();
           size_t col = t[1].cast<size_t>();
           if(row >= self.Height() || col >= self.Width())
             throw py::index_error("Access (" + ToString(row) + "," + ToString(col) + ") in " + ToString(self.Height()) + "x" + ToString(self.Width()) + " matrix!");
           self(row,col) = value;
         }, py::arg("pos"), py::arg("value"), "Set value at given position")

    .def("COO", [] (SparseMatrix<T> * sp) -> py::object
         {
           size_t nze = sp->NZE();
           Array<int> ri(nze), ci(nze);
           Vector<T> vals(nze);
           for (size_t i = 0, ii = 0; i < sp->Height(); i++)
             {
               FlatArray ind = sp->GetRowIndices(i);
               FlatVector<T> rv = sp->GetRowValues(i);
               for (int j = 0; j < ind.Size(); j++, ii++)
                 {
                   ri[ii] = i;
                   ci[ii] = ind[j];
                   vals[ii] = rv[j];
                 }
             }
           /*
           t2.Start();
           // still copies, we don't understand why
           py::object pyri = py::cast(std::move(ri));
           py::object pyci = py::cast(std::move(ci));
           py::object pyvals = py::cast(std::move(vals));
           t2.Stop();
           return py::make_tuple (pyri, pyci, pyvals);
           */
           // moves the arrays
           return py::make_tuple (std::move(ri), std::move(ci), std::move(vals));
         })
    
    .def("CSR", [] (shared_ptr<SparseMatrix<T>> sp) -> py::object
         {
           // FlatArray<int> colind(sp->NZE(), sp->GetRowIndices().Addr(0));
           FlatArray colind = sp->GetColIndices();
           // FlatVector<T> values(sp->NZE(), sp->GetRowValues().Addr(0));
           FlatVector<T> values = sp->GetValues();
           typedef typename mat_traits<T>::TSCAL TSCAL;
           FlatVector<TSCAL> svalues (values.Size()*sizeof(T)/sizeof(TSCAL), (TSCAL*)(void*)values.Addr(0));
           FlatArray<size_t> first = sp->GetFirstArray();
           if (sp->NZE() != colind.Size() || sp->NZE() != values.Size())
             {
               cout << "sizes don't match:" << endl
                    << "nze = " << sp->NZE() << endl
                    << "val.size = " << values.Size() << endl
                    << "colind.size = " << colind.Size() << endl;
             }
           if constexpr (is_same_v<TSCAL, float>)
             {
               // FlatVector<float> has no Python binding. Keep the matrix alive
               // for each NumPy view, including separately retained indices.
               auto owner = py::cast(sp);
               return py::make_tuple(py::array_t<float>(svalues.Size(), svalues.Addr(0), owner),
                                     py::array_t<int>(colind.Size(), colind.Data(), owner),
                                     py::array_t<size_t>(first.Size(), first.Data(), owner));
             }
           return py::make_tuple (svalues, colind, first);
         },
         py::return_value_policy::reference_internal)

    .def_property_readonly("entrysizes", [](shared_ptr<SparseMatrix<T>> self)
                           { return self->EntrySizes(); })
    
    .def_static("CreateFromCOO",
                [] (const Array<int> & cindi, const Array<int> & cindj, const Array<T> & cvalues, size_t h, size_t w)
                {
                  PyCheckDim(h, "h"); PyCheckDim(w, "w");
                  CheckAllocationSize (h+1, 2*sizeof(size_t), "SparseMatrix");
                  PyCheckSize(cindj.Size(), cindi.Size(), "indj length");
                  PyCheckSize(cvalues.Size(), cindi.Size(), "values length");
                  for (size_t k = 0; k < cindi.Size(); k++)
                    {
                      PyCheckIndex(cindi[k], h, "row index");
                      PyCheckIndex(cindj[k], w, "column index");
                    }
                  // auto cindi = makeCArray<int>(indi);
                  // auto cindj = makeCArray<int>(indj);
                  // auto cvalues = makeCArray<double>(values);
                  return SparseMatrix<T>::CreateFromCOO (cindi,cindj,cvalues, h,w);
                }, py::arg("indi"), py::arg("indj"), py::arg("values"), py::arg("h"), py::arg("w"))

    .def_static("CreateFromElmat",
                [] (py::list coldnums, py::list rowdnums, py::list elmats, size_t h, size_t w)
                {
                  PyCheckDim(h, "h"); PyCheckDim(w, "w");
                  CheckAllocationSize (h+1, 2*sizeof(size_t), "SparseMatrix");
                  PyCheckSize(py::len(rowdnums), py::len(coldnums), "row_ind length");
                  PyCheckSize(py::len(elmats), py::len(coldnums), "matrices length");
                  auto cdnums1 = makeCTable<int>(coldnums);
                  auto rdnums1 = makeCTable<int>(rowdnums);
                  for (size_t i = 0; i < cdnums1.Size(); i++)
                    {
                      const Matrix<double> & m = py::cast<const Matrix<double>&> (elmats[i]);
                      PyCheckSize(m.Height(), cdnums1[i].Size(), "element matrix height");
                      PyCheckSize(m.Width(), rdnums1[i].Size(), "element matrix width");
                      for (auto dof : cdnums1[i]) PyCheckIndex(dof, h, "col_ind dof number");
                      for (auto dof : rdnums1[i]) PyCheckIndex(dof, w, "row_ind dof number");
                    }
                  auto sparsemat = make_shared<SparseMatrix<double>>(h, w, cdnums1, rdnums1, false);
                  sparsemat->SetZero();
                  auto cdnums = makeCTable<int>(coldnums);
                  auto rdnums = makeCTable<int>(rowdnums);
                  for (int i = 0; i < py::len(elmats); i++)
                    {
                      const Matrix<double> & m = py::cast<const Matrix<double>&> (elmats[i]);
                      sparsemat -> AddElementMatrix(cdnums[i], rdnums[i], m, false);
                    }
                  return sparsemat;
                  // auto cvalues = makeCArray<double>(values);
                  // return SparseMatrix<double>::CreateFromCOO (cindi,cindj,cvalues, h,w);
                }, py::arg("col_ind"), py::arg("row_ind"), py::arg("matrices"), py::arg("h"), py::arg("w"))
    
    .def("CreateTranspose", [] (const SparseMatrix<T> & sp, bool sorted)
    { return sp.CreateTranspose (sorted); }, py::arg("sorted")=true, "Return transposed matrix")

    .def("__matmul__", [] (const SparseMatrix<double> & a, const SparseMatrix<double> & b)
         {
           return MatMult(a,b);
         }, py::arg("mat"))
    .def("__matmul__", [] (const SparseMatrix<std::complex<double>> & a, const SparseMatrix<std::complex<double>> & b)
         ->shared_ptr<BaseMatrix>
         {
           return MatMult(a,b);
         }, py::arg("mat"))
    .def("__matmul__", [](shared_ptr<SparseMatrix<T>> a, shared_ptr<BaseMatrix> mb)
         ->shared_ptr<BaseMatrix> { return make_shared<ProductMatrix> (a, mb); }, py::arg("mat"))
    ;

  if constexpr (is_same_v<T, double> || is_same_v<T, float> || is_same_v<T, Complex>)
    sparse.def_static("CreateFromCSR",
      [] (py::array_t<T, py::array::c_style> values, py::object col_indices, py::object row_offsets,
          size_t h, size_t w)
      {
        PyCheckDim(h, "h");
        PyCheckDim(w, "w");
        // Accept both NumPy arrays and the FlatArray views returned by CSR().
        auto indices = py::array::ensure(col_indices);
        auto indptr = py::array::ensure(row_offsets);
        if (!indices || !indptr)
          throw py::type_error("CSR indices and indptr must be array-like");
        if (values.ndim() != 1 || indices.ndim() != 1 || indptr.ndim() != 1)
          throw py::value_error("CSR arrays must be one-dimensional");
        size_t nze = values.size();
        PyCheckSize(indices.size(), nze, "indices length");
        PyCheckSize(indptr.size(), h+1, "indptr length");
        CheckAllocationSize(h+1, 2*sizeof(size_t), "SparseMatrix");
        CheckAllocationSize(nze, sizeof(T)+sizeof(int), "SparseMatrix");

        // Validate before narrowing to int. SciPy uses signed indices,
        // while CSR() returns size_t row offsets.
        auto integer_array = [] (const py::array & array)
          {
            if (array.dtype().kind() != 'i' && array.dtype().kind() != 'u')
              throw py::type_error("CSR indices and indptr must be integer arrays");
            return py::array_t<int64_t, py::array::c_style | py::array::forcecast>(array);
          };
        auto first = integer_array(indptr);
        auto cols = integer_array(indices);
        if (first.data()[0] != 0 || first.data()[h] != values.size())
          throw py::value_error("CSR offsets must start at zero and end at the number of entries");

        Array<int> counts(h);
        for (size_t i : Range(h))
          {
            auto begin = first.data()[i], end = first.data()[i+1];
            if (end < begin || end > values.size() || size_t(end-begin) > w)
              throw py::value_error("Invalid CSR row offsets");
            counts[i] = int(end-begin);
          }
        auto mat = make_shared<SparseMatrix<T>>(counts, w);
        auto columns = mat->GetColIndices();
        auto offsets = mat->GetFirstArray();
        for (size_t i : Range(h))
          for (size_t k = offsets[i]; k < offsets[i+1]; k++)
            {
              auto col = cols.data()[k];
              PyCheckIndex(col, w, "column index");
              if (k > offsets[i] && col <= cols.data()[k-1])
                throw py::value_error("CSR columns must be strictly increasing within each row");
              columns[k] = int(col);
            }
        if (nze)
          std::copy_n(values.data(), nze, mat->GetValues().Addr(0));
        return mat;
      }, py::arg("values"), py::arg("indices"), py::arg("indptr"), py::arg("h"), py::arg("w"),
      "Copy a scalar matrix from zero-based CSR arrays in CSR() order. "
      "Column indices must be sorted and unique within each row.");

  py::class_<SparseMatrixSymmetric<T>, shared_ptr<SparseMatrixSymmetric<T>>, SparseMatrix<T>>
    (m, (string("SparseMatrixSymmetric") + typeid(T).name()).c_str());
}

void NGS_DLL_HEADER ExportNgla(py::module &m) {

#ifdef USE_ACCELERATE_SPARSE
  RegisterAccelerateSparseInverse();
#endif

  py::enum_<PARALLEL_STATUS>(m, "PARALLEL_STATUS", "enum of possible parallel statuses")
    .value("DISTRIBUTED", DISTRIBUTED)
    .value("CUMULATED", CUMULATED)
    .value("NOT_PARALLEL", NOT_PARALLEL)
    ;


  py::class_<ParallelDofs, shared_ptr<ParallelDofs>> (m, "ParallelDofs")
#ifdef PARALLEL
    .def("SubSet", [](const ParallelDofs & self, shared_ptr<BitArray> take_dofs) { 
        return self.SubSet(take_dofs); }, py::arg("dofs"))
    .def(py::init([](py::object procs, NgMPI_Comm comm) {
	  size_t n = py::len(procs);
	  TableCreator<int> ct(n);
	  while (!ct.Done()) {
	    size_t rn = 0;
	    for (auto row:procs) {
	      for (auto v:row)
		ct.Add(rn,v.cast<int>()); 
	      rn++;
	    }
	    ct++;
	  }
	  return new ParallelDofs(comm, ct.MoveTable());
	}), py::arg("dist_procs"), py::arg("comm"))
#endif
    .def_property_readonly ("comm", [](const ParallelDofs & self) { return self.GetCommunicator(); })
    .def_property_readonly ("ndoflocal", [](const ParallelDofs & self) 
			    { return self.GetNDofLocal(); },
                            "number of degrees of freedom")

    .def_property_readonly ("ndofglobal",
                            [](const ParallelDofs & self) 
			    { return self.GetNDofGlobal(); },    
                            "number of global degrees of freedom")
    .def("ExchangeProcs", [] (const ParallelDofs & self)
         { return self.GetDistantProcs(); } )
    .def("Dof2Proc", [] (const ParallelDofs & self, int dof)
         { return self.GetDistantProcs(dof); }, py::arg("dof"))
    .def("Proc2Dof", [] (const ParallelDofs & self, int proc)
         { return self.GetExchangeDofs(proc); }, py::arg("proc"))
    .def("EnumerateGlobally", [] (shared_ptr<ParallelDofs> pardofs, shared_ptr<BitArray> freedofs) {
        Array<int> globnum;
        int num_glob_dofs;
        pardofs->EnumerateGlobally (freedofs, globnum, num_glob_dofs);
        return tuple ( py::cast(globnum), py::cast(num_glob_dofs) );
      }, py::arg("freedofs")=nullptr)
    .def("MasterDofs", &ParallelDofs::MasterDofs)
    .def_property_readonly("entrysize", [](shared_ptr<ParallelDofs> self)  { return self->GetEntrySize(); })
    ;

  py::class_<DofRange, IntRange> (m, "DofRange")
    ;

    m.def("CreateVVector",
          [] (size_t s, bool is_complex, int es) -> shared_ptr<BaseVector>
          {
            if (es < 1) throw py::value_error("entrysize must be >= 1");
            return CreateBaseVector(s,is_complex, es);
          },
          "size"_a, "complex"_a=false, "entrysize"_a=1);

    m.def("CreateParallelVector",
          [] (shared_ptr<ParallelDofs> pardofs, PARALLEL_STATUS status) -> shared_ptr<BaseVector>
          {
            return CreateParallelVector(pardofs, status);
            /*
#ifdef PARALLEL
	    if(pardofs->IsComplex())
	      return make_shared<S_ParallelBaseVectorPtr<Complex>> (pardofs->GetNDofLocal(), pardofs->GetEntrySize(), pardofs, DISTRIBUTED);
	    else
	      return make_shared<S_ParallelBaseVectorPtr<double>> (pardofs->GetNDofLocal(), pardofs->GetEntrySize(), pardofs, DISTRIBUTED);
#else
	    if(pardofs->IsComplex())
	      return make_shared<VVector<Complex>>(pardofs->GetNDofLocal());
	    else
	      return make_shared<VVector<double>>(pardofs->GetNDofLocal());
#endif
            */
	  },
          py::arg("pardofs"), py::arg("status"));
     


    py::class_<BaseScalar, shared_ptr<BaseScalar>> (m, "Scalar")
      .def("__str__", [](BaseScalar &self) { return ToString(self); } )
      ;
    
  py::class_<VecFormat> (m, "VecFormat",
                         "Describes a vector type: size, scalar type, entry size, "
                         "parallel, device, blocks. Axes an operator does not know stay open.")
    .def(py::init<>())
    .def(py::init<size_t>(), py::arg("size"))
    .def("__str__", [] (const VecFormat & f) { return ToString(f); })
    .def("__repr__", [] (const VecFormat & f) { return "VecFormat(" + ToString(f) + ")"; })
    .def_property_readonly("size", [] (const VecFormat & f) -> py::object
         { if (f.size) return py::cast(*f.size); return py::none(); })
    .def_property_readonly("scalar", [] (const VecFormat & f) -> py::object
         { if (f.scal) return py::cast(ScalarName(*f.scal)); return py::none(); })
    .def_property_readonly("entrysize", [] (const VecFormat & f) -> py::object
         { if (f.es) return py::cast(*f.es); return py::none(); })
    .def_property_readonly("is_complex", &VecFormat::IsComplex)
    .def_property_readonly("is_parallel", [] (const VecFormat & f) { return bool(f.pardofs); })
    .def_property_readonly("is_device", [] (const VecFormat & f) { return f.device.has_value(); })
    .def_property_readonly("mixed_precision", [] (const VecFormat & f) { return f.mixedprec; },
                           "operator format: float and double vectors are both accepted")
    .def_property_readonly("blocks", [] (const VecFormat & f) { return f.blocks; })
    .def("Merge", [] (const VecFormat & a, const VecFormat & b) { return VecFormat::Merge(a, b); })
    .def("WithDefaults", &VecFormat::WithDefaults)
    .def("CreateVector", [] (const VecFormat & f) { return shared_ptr<BaseVector>(CreateBaseVector(f.WithDefaults())); })
    ;

  py::class_<MemoryUsage> (m, "MemoryUsage", "bytes held by one storage block of an object")
    .def_property_readonly("name", &MemoryUsage::Name)
    .def_property_readonly("host", &MemoryUsage::NBytes, "bytes in host ram")
    .def_property_readonly("device", &MemoryUsage::NDeviceBytes, "bytes in device memory")
    .def_property_readonly("owner", [] (const MemoryUsage & self) { return uintptr_t(self.Owner()); },
                           "address of the object holding the memory, 0 if unknown")
    .def("__repr__", [] (const MemoryUsage & self)
         { return "MemoryUsage(" + self.Name() + ", host=" + ToString(self.NBytes())
             + ", device=" + ToString(self.NDeviceBytes()) + ")"; })
    ;

  py::class_<BaseVector, shared_ptr<BaseVector>>(m, "BaseVector",
                                                 py::dynamic_attr(), // add dynamic attributes
                                                 py::buffer_protocol()
      )
    .def(py::init([] (py::ssize_t s, bool is_complex, int es) -> shared_ptr<BaseVector>
                  {
                    if (s < 0) throw py::value_error("size must be >= 0");
                    if (es < 1) throw py::value_error("entrysize must be >= 1");
                    return CreateBaseVector(s,is_complex, es);
                  }),
         "size"_a, "complex"_a=false, "entrysize"_a=1)
    .def(py::init([] (DynamicVectorExpression expr)
                  { cout << IM(5) << "experimental: vector from expression" << endl;
                    return shared_ptr<BaseVector> (expr.Evaluate()); }))
    .def(py::init([] (py::array_t<double> bvec)
                  { 
                    auto vec = bvec. template unchecked<1>();
                    shared_ptr<BaseVector> bv = CreateBaseVector(vec.size(), false, 1);
                    FlatVector<double> fv = bv->FV<double>();
                    for (size_t i = 0; i < fv.Size(); i++)
                      fv(i) = vec(i);
                    return bv;
                  }))
    .def_property_readonly("local_vec", [](shared_ptr<BaseVector> self) -> shared_ptr<BaseVector> {
        return self->GetLocalVector();
        /*
#ifdef PARALLEL
	auto pv = dynamic_cast_ParallelBaseVector (self.get());
	return (pv==nullptr) ? self : pv->GetLocalVector();
#else
	return self;
#endif
        */
      } )

    .def_buffer([](BaseVector & self) -> py::buffer_info {
      
      if (!self.IsComplex())
        return py::buffer_info
          (
           self.FV<double>().Data(),                       /* Pointer to buffer */
           sizeof(double),                               /* Size of one scalar */
           py::format_descriptor<double>::format(),      /* Python struct-style format descriptor */
           1,                                            /* Number of dimensions */
           { self.FV<double>().Size() },                              /* Buffer dimensions */
           { sizeof(double)  }                           /* Strides (in bytes) for each index */
        );
      else
        return py::buffer_info
          (
           self.FV<Complex>().Data(),                       /* Pointer to buffer */
           sizeof(Complex),                               /* Size of one scalar */
           py::format_descriptor<Complex>::format(),      /* Python struct-style format descriptor */
           1,                                            /* Number of dimensions */
           { self.FV<Complex>().Size() },                              /* Buffer dimensions */
           { sizeof(Complex)  }                           /* Strides (in bytes) for each index */
        );
    })
    
    .def(py::pickle([] (const BaseVector& bv)
                    {
                      MemoryView mv((void*) bv.FV<double>().Data(), sizeof(double) * bv.FV<double>().Size());   // Data(): also for empty vectors
                      return py::make_tuple(bv.Size(),bv.IsComplex(),bv.EntrySize(),mv);
                    },
                    [] (py::tuple state) -> shared_ptr<BaseVector>
                    {
                      auto mv = state[3].cast<MemoryView>();
                      shared_ptr<BaseVector> bv;
                      if (state[1].cast<bool>())
                        {
                          // create basevector with owning pointer and afterwards assign it to mem
                          // the state stores the entry size in doubles
                          auto bptr = make_shared<S_BaseVectorPtr<Complex>>(0, state[2].cast<size_t>()/2);
                          bptr->AssignMemory(state[0].cast<size_t>(), mv.Ptr());
                          return bptr;
                        }
                      else
                        {
                          // create basevector with owning pointer and afterwards assign it to mem
                          auto bptr = make_shared<S_BaseVectorPtr<double>>(0, state[2].cast<size_t>());
                          bptr->AssignMemory(state[0].cast<size_t>(), mv.Ptr());
                          return bptr;
                        }
                    }
                    ))
    .def("__str__", [](BaseVector &self) { return ToString<BaseVector>(self); } )
    .def("__repr__", [](BaseVector &self) { return "basevector"; } )
    .def_property_readonly("size", py::cpp_function( [] (BaseVector &self) { return self.Size(); } ) )
    .def("__len__", [] (BaseVector &self) { return self.Size(); })
    .def_property_readonly("is_complex", &BaseVector::IsComplex)
    .def_property_readonly ("comm", [](const BaseVector & self) { return self.GetCommunicator(); })
    
    .def("GetFormat", &BaseVector::GetFormat, "vector type as VecFormat")
    .def("CreateVector", [] (BaseVector & self, bool copy)
         {
           auto newvec = self.CreateVector();
           if (copy) newvec = self;
           return shared_ptr<BaseVector>(newvec);
         }, py::arg("copy")=false,
         "creates a new vector of same type, contents is undefined if copy is false")

    .def("CreateVectors", [] (BaseVector & self, int num)
         {
           if (num < 0) throw py::value_error("num must be >= 0");
           CheckAllocationSize (num, VectorBytes(self), "CreateVectors");
           std::vector<shared_ptr<BaseVector>> vecs;
           for ([[maybe_unused]] auto i : Range(num))
             vecs.push_back(self.CreateVector());
           return vecs;
         }, py::arg("num"),
         "creates a num new vector of same type, contents is undefined")

    .def("CreateScalar", [] (BaseVector & self)
         {
           return self.CreateScalar(); 
         })
    
    .def("Copy", [] (BaseVector & self)
         {
           auto hv = shared_ptr<BaseVector>(self.CreateVector());
           *hv = self;
           return hv;
         },
         "creates a new vector of same type, copy contents")
    .def("copy", [] (BaseVector & self)
         {
           auto hv = shared_ptr<BaseVector>(self.CreateVector());
           *hv = self;
           return hv;
         },
         "creates a new vector of same type, copy contents (scipy compatibility)")
    .def_property_readonly("dtype", [](BaseVector & self)
      {
        return std::visit ([] (auto proto) { return py::dtype::of<decltype(proto)>(); },
                           self.GetScalarType());
      })
    
    .def("Assign",[](BaseVector & self, BaseVector & v2, py::object s)->void
                                   { 
                                     if ( py::extract<double>(s).check() )
                                       {
                                         self.Set (py::extract<double>(s)(), v2);
                                         return;
                                       }
                                     if ( py::extract<Complex>(s).check() )
                                       {
                                         self.Set (py::extract<Complex>(s)(), v2);
                                         return;
                                       }
                                     throw Exception ("BaseVector::Assign called with non-scalar type");
                                   }, py::arg("vec"), py::arg("value"))
    .def("Add",[](BaseVector & self, BaseVector & v2, py::object s)->void
                                   { 
                                     if ( py::extract<double>(s).check() )
                                       {
                                         self.Add (py::extract<double>(s)(), v2);
                                         return;
                                       }
                                     if ( py::extract<Complex>(s).check() )
                                       {
                                         self.Add (py::extract<Complex>(s)(), v2);
                                         return;
                                       }
                                     throw Exception ("BaseVector::Assign called with non-scalar type");
                                   }, py::arg("vec"), py::arg("value"))


    // TODO
//     .add_property("expr", py::object(expr_namespace["VecExpr"]) )
//     .add_property("data", py::object(expr_namespace["VecExpr"]), py::object(expr_namespace["expr_data"] ))
//     .def("__add__" , py::object(expr_namespace["expr_add"]) )
//     .def("__sub__" , py::object(expr_namespace["expr_sub"]) )
//     .def("__rmul__" , py::object(expr_namespace["expr_rmul"]) )
    .def("__getitem__",
          [](BaseVector & self,  int ind )
           {
             if (ind < 0) ind+=self.Size();
             if (ind < 0 || ind >= self.Size()) 
               throw py::index_error();
             int entrysize = self.EntrySize();
             if( self.IsComplex() ) entrysize/=2;
             if(entrysize == 1)
             {
                 if( !self.IsComplex() )
                     return py::cast(self.FV<double>()[ind]);
                 else
                     return py::cast(self.FV<Complex>()[ind]);
             }
             else
             {
                 // return FlatVector<T>
                 if( self.IsComplex() )
                   return py::cast(self.SV<Complex>()(ind));
                 else
                   return py::cast(self.SV<double>()(ind));
             }
           }, py::arg("ind"), "Return value at given position" )
    .def("__getitem__", [](BaseVector & self,  py::slice inds )
      {
          auto [start, step, n] = InitSlice (inds, self.Size());
          if (step != 1)
            throw Exception ("slices with non-unit distance not allowed");
          return shared_ptr<BaseVector>(self.Range(start, start+n));
      }, py::arg("inds"), "Return values at given position" )
    .def("__getitem__", [](BaseVector& self, IntRange range)
         {
           PyCheckRange(range, self.Size());
           return shared_ptr<BaseVector>(self.Range(range));
         })
    .def("__getitem__", [](BaseVector& self, DofRange range)
         {
           PyCheckRange(range, self.Size());
           return shared_ptr<BaseVector>(self.Range(range));
         })
    .def("__setitem__", [](BaseVector & self,  int ind, double d )
      {
          if (ind < 0) ind+=self.Size();
          if (ind < 0 || ind >= self.Size())
            throw py::index_error();
          self.Range(ind,ind+1) = d;
      }, py::arg("ind"), py::arg("value"), "Set value at given position" )
    .def("__setitem__", [](BaseVector & self,  int ind, Complex z )
      {
          if (ind < 0) ind+=self.Size();
          if (ind < 0 || ind >= self.Size())
            throw py::index_error();
        self.Range(ind,ind+1) = z;
      }, py::arg("ind"), py::arg("value"), "Set value at given position" )
    .def("__setitem__", [](BaseVector & self,  py::slice inds, double d )
      {
          auto [start, step, n] = InitSlice (inds, self.Size());
          if (step != 1)
            throw Exception ("slices with non-unit distance not allowed");          
	  if(n==self.Size()) {
	    self.SetScalar(d);
	    return;
	  }
          self.Range(start,start+n) = d;
      }, py::arg("inds"), py::arg("value"), "Set value at given positions" )
    .def("__setitem__", [](BaseVector & self,  py::slice inds, Complex z )
      {
          auto [start, step, n] = InitSlice (inds, self.Size());
          if (step != 1)
            throw Exception ("slices with non-unit distance not allowed");          
          self.Range(start,start+n) = z;
      }, py::arg("inds"), py::arg("value"), "Set value at given positions" )
    .def("__setitem__", [](BaseVector & self, py::slice inds, shared_ptr<BaseVector> v )
      {
        auto [start, step, n] = InitSlice (inds, self.Size());
        if (step != 1)
          throw Exception ("slices with non-unit distance not allowed");          
        self.Range(start, start+n) = *v;
      }, py::arg("inds"), py::arg("vec") )
    .def("__setitem__", [](BaseVector & self, py::slice inds, DynamicVectorExpression expr)
      {
        auto [start, step, n] = InitSlice (inds, self.Size());
        if (step != 1)
          throw Exception ("slices with non-unit distance not allowed");          
        // self.Range(start, start+n) = *v;
        expr.AssignTo (1, self.Range(start, start+n));
      }, py::arg("inds"), py::arg("vec") )
    .def("__setitem__", [](BaseVector & self, DofRange range, DynamicVectorExpression expr)
      {
        PyCheckRange(range, self.Size());
        expr.AssignTo (1, self.Range(range));
      }, py::arg("inds"), py::arg("vec") )    
    .def("__setitem__", [](BaseVector & self,  IntRange range, double d )
      {
        PyCheckRange(range, self.Size());
        self.Range(range) = d;
      }, py::arg("range"), py::arg("value"), "Set value for range of indices" )
    .def("__setitem__", [](BaseVector & self,  IntRange range, Complex z )
      {
        PyCheckRange(range, self.Size());
        self.Range(range) = z;
      }, py::arg("range"), py::arg("value"), "Set value for range of indices" )
    .def("__setitem__", [](BaseVector & self, IntRange range, shared_ptr<BaseVector> v )
      {
        PyCheckRange(range, self.Size());
        self.Range(range) = *v;
      }, py::arg("range"), py::arg("vec") )
    .def("__setitem__", [](BaseVector & self,  int ind, FlatVector<double> & v )
      {
          if (ind < 0) ind+=self.Size();
          if (ind < 0 || ind >= self.Size())
            throw py::index_error();
          if( self.IsComplex() )
            {
              auto e = self.SV<Complex>()(ind);
              PyCheckSize (v.Size(), e.Size(), "vector size");
              e = v;
            }
          else
            {
              auto e = self.SV<double>()(ind);
              PyCheckSize (v.Size(), e.Size(), "vector size");
              e = v;
            }
      }, py::arg("ind"), py::arg("vec") )
    .def("__setitem__", [](BaseVector & self,  int ind, FlatVector<Complex> & v )
      {
          if (ind < 0) ind+=self.Size();
          if (ind < 0 || ind >= self.Size())
            throw py::index_error();
          if( self.IsComplex() )
            {
              auto e = self.SV<Complex>()(ind);
              PyCheckSize (v.Size(), e.Size(), "vector size");
              e = v;
            }
          else
            throw py::index_error("cannot assign complex values to real vector");
      }, py::arg("ind"), py::arg("vec") )
    .def("__setitem__", [](BaseVector & self, shared_ptr<BitArray> mask, BaseVector & other)
         {
           PyCheckSize(mask->Size(), self.Size(), "mask size");
           PyCheckSize(other.Size(), self.Size(), "vector size");
           Projector p(mask, true);
           Projector pnot(mask, false);
           pnot.Project (self);
           self += p * other;
         }, py::arg("mask").none(false), py::arg("vec"))
    .def("__setitem__", [](BaseVector & self, shared_ptr<BitArray> mask, double value)
         {
           PyCheckSize(mask->Size(), self.Size(), "mask size");
           Projector p(mask, true);
           p.SetValues (self, value);
         }, py::arg("mask").none(false), py::arg("value"))
    .def("__iadd__", [](BaseVector & self,  BaseVector & other) -> BaseVector& { self += other; return self;}, py::arg("vec"))
    .def("__iadd__", [](BaseVector & self,  DynamicVectorExpression & other) -> BaseVector& { other.AddTo(1, self); return self;}, py::arg("vec"))
    .def("__isub__", [](BaseVector & self,  BaseVector & other) -> BaseVector& { self -= other; return self;}, py::arg("vec"))
    .def("__isub__", [](BaseVector & self,  DynamicVectorExpression & other) -> BaseVector& { other.AddTo(-1, self); return self;}, py::arg("vec"))
    .def("__imul__", [](BaseVector & self,  double scal) -> BaseVector& { self *= scal; return self;}, py::arg("value"))
    .def("__imul__", [](BaseVector & self,  Complex scal) -> BaseVector& { self *= scal; return self;}, py::arg("value"))
    .def("__itruediv__", [](BaseVector & self,  double scal) -> BaseVector& { self /= scal; return self;}, py::arg("value"))
    .def("__itruediv__", [](BaseVector & self,  Complex scal) -> BaseVector& { self /= scal; return self;}, py::arg("value"))

    .def_property("data",
                  [](shared_ptr<BaseVector> self)
                  { return self; },
                  [](shared_ptr<BaseVector> self, DynamicVectorExpression v2)
                  {
                    py::gil_scoped_release rel;
                    v2.AssignTo(1, *self);
                  })
    
    .def("__add__", [] (shared_ptr<BaseVector> a, DynamicVectorExpression b)
         { return a+b; })
    .def("__iadd__", [] (shared_ptr<BaseVector> a, DynamicVectorExpression b) 
         { b.AddTo(1, *a); return a; })
    
    .def("__sub__", [] (shared_ptr<BaseVector> a, DynamicVectorExpression b)
         { return a-b; })
    .def("__isub__", [] (shared_ptr<BaseVector> a, DynamicVectorExpression b) 
         { b.AddTo(-1, *a); return a; })

    .def("__neg__", [] (shared_ptr<BaseVector> a) { return (-1.0)*a; })
    .def("__imul__", [] (shared_ptr<BaseVector> a, BaseScalar & scal) { a->Scale(scal); return a; })
    .def("__rmul__", [] (shared_ptr<BaseVector> a, double scal) { return scal*a; })
    .def("__rmul__", [] (shared_ptr<BaseVector> a, Complex scal) { return scal*a; })
    .def("__rmul__", [] (shared_ptr<BaseVector> a, shared_ptr<BaseScalar> scal) { return scal*a; })    
    
    .def("InnerProduct", [](BaseVector & self, BaseVector & other, bool conjugate)
                                          {
                                            if (self.IsComplex())
                                              {
                                                if (conjugate)
                                                  return py::cast (S_InnerProduct<ComplexConjugate> (self, other));
                                                else
                                                  return py::cast (S_InnerProduct<Complex> (self, other));
                                              }
                                            else
                                              return py::cast (InnerProduct (self, other));
                                          }, py::arg("other"), py::arg("conjugate")=py::cast(true), "Computes (complex) InnerProduct"         
         )
    .def("InnerProduct", [](BaseVector & self, BaseVector & other, BaseScalar & scal, bool conjugate)
                                          {
                                            self.InnerProduct(other, scal, conjugate);
                                          }, py::arg("other"), py::arg("scal"), py::arg("conjugate")=py::cast(true), "Computes (complex) InnerProduct"
      )


    .def("Norm",  [](BaseVector & self) { return self.L2Norm(); }, "Calculate Norm")
    .def("Range", [](BaseVector & self, int from, int to) -> shared_ptr<BaseVector>
                                   {
                                     PyCheckRange(IntRange(from, to), self.Size());
                                     return shared_ptr<BaseVector>(self.Range(from,to));
                                   }, py::arg("from"), py::arg("to"), "Return values from given range")
    .def("FV", [] (BaseVector & self)
                                {
                                  if (!self.IsComplex())
                                    return py::cast(self.FV<double>());
                                  else
                                    return py::cast(self.FV<Complex>());
                                }, py::keep_alive<0,1>())
    .def("Reshape", [] (BaseVector & self, size_t w)
         {
           if (w < 1 || self.Size() % w != 0)
             throw py::value_error("width must be >= 1 and divide the vector size");
           if (self.IsComplex())
             throw py::value_error("Reshape: complex vectors not supported");
           size_t h = self.Size()/w;
           return FlatMatrix<> (h, w, &self.FV<double>()(0));
         }, py::arg("width"))
    .def("SetRandom", [] (BaseVector & self, optional<unsigned int> seed)
         {
           if (seed.has_value())
             srand(seed.value_or(0));
           self.SetRandom();
         }, py::arg("seed") = optional<unsigned int>())
    .def("Distribute", [] (BaseVector & self) { self.Distribute(); } ) 
    .def("Cumulate", [] (BaseVector & self) { self.Cumulate(); } ) 
    .def("GetParallelStatus", [] (BaseVector & self) { return self.GetParallelStatus(); } )
    .def("SetParallelStatus", [] (BaseVector & self, PARALLEL_STATUS stat) { self.SetParallelStatus(stat); }, py::arg("stat"))

    .def("CreateDeviceVector", [] (BaseVector & self, bool unified, bool copy)
         {
           auto newvec = self.CreateDeviceVector(unified);
           if (copy) *newvec = self;
           return newvec;
         }, py::arg("unified")=true, py::arg("copy")=true,
         "creates a device-vector of the same type")
    ;



  
  // m.def("InnerProduct",[](BaseVector & v1, BaseVector & v2)->double { return InnerProduct(v1,v2); })
  m.def ("InnerProduct",
         [] (py::object x, py::object y, py::kwargs kw) -> py::object
         { return py::handle(x.attr("InnerProduct")) (y, **kw); }, py::arg("x"), py::arg("y"), "Computes InnerProduct of given objects");
  ;
  

  py::class_<BlockVector, BaseVector, shared_ptr<BlockVector>> (m, "BlockVector")
    .def(py::init<> ([] (vector<shared_ptr<BaseVector>> vecs)
                     {
                       Array<shared_ptr<BaseVector>> v2;
                       for (auto v : vecs) v2 += v;
                       return make_shared<BlockVector> (v2);
                     }), py::arg("vecs"), "Makes BlockVector by given array of vectors")
    
    .def("__getitem__", [](BlockVector & self, int ind) { return self[PyWrapIndex(ind, self.NBlocks())]; }, py::arg("ind"), "Return block at given position")
    .def_property_readonly ("nblocks", [](const BlockVector & self) 
			    { return self.NBlocks(); },
                            "number of blocks in BlockVector")
    ;

  py::class_<MultiVectorExpr, shared_ptr<MultiVectorExpr> >(m, "MultiVectorExpr")
    .def("__rmul__", [] (shared_ptr<MultiVectorExpr> a, double scal) { return scal*a; })
    .def("__rmul__", [] (shared_ptr<MultiVectorExpr> a, Complex scal) { return scal*a; })
    .def("Scale", [](shared_ptr<MultiVectorExpr> e, Vector<double> v)
         -> shared_ptr<MultiVectorExpr>
         {
           PyCheckSize(v.Size(), e->Size(), "scale vector size");
           return make_shared<ScaledMultiVectorExpr<double>> (e, v);
         })
    .def("Scale", [](shared_ptr<MultiVectorExpr> e, Vector<Complex> v)
         -> shared_ptr<MultiVectorExpr>
         {
           PyCheckSize(v.Size(), e->Size(), "scale vector size");
           return make_shared<ScaledMultiVectorExpr<Complex>> (e, v);
         })
    .def("__add__", [](shared_ptr<MultiVectorExpr> e1, shared_ptr<MultiVectorExpr> e2)
         { return e1+e2; })
    .def("__neg__", [](shared_ptr<MultiVectorExpr> e1)
         { return -e1; })
    .def("__sub__", [](shared_ptr<MultiVectorExpr> e1, shared_ptr<MultiVectorExpr> e2)
         { return e1-e2; })
    .def("Evaluate", [](shared_ptr<MultiVectorExpr> exp)
      {
        auto vec = exp->CreateVector();
        auto mv = make_shared<MultiVector> (vec, exp->Size());
        Vector<> ones(exp->Size()); ones = 1.0;
        exp->AssignTo(ones, *mv);
        return mv;
      })
    .def("InnerProduct",[](py::object x, py::object y)
         { return x.attr("Evaluate")().attr("InnerProduct")(y); })
    ;

  py::class_<MultiVector, MultiVectorExpr, shared_ptr<MultiVector>> (m, "MultiVector")
    .def(py::init<>([] (shared_ptr<BaseVector> bv, size_t cnt) {
          if (!bv) throw py::type_error ("MultiVector needs a reference vector");
          CheckAllocationSize (cnt, VectorBytes(*bv), "MultiVector");
          return bv->CreateMultiVector(cnt); } ))
    .def(py::init<>([] (size_t size, size_t cnt, bool is_complex) {
          CheckAllocationSize (size, is_complex ? sizeof(Complex) : sizeof(double), "MultiVector");
          CheckAllocationSize (cnt, size * (is_complex ? sizeof(Complex) : sizeof(double)) + 128, "MultiVector");
          return make_shared<MultiVector> (size, cnt, is_complex); }))
    .def("__len__", &MultiVector::Size)
    .def("__getitem__",
         [](MultiVector & self, int ind )
         {
           return self[PyWrapIndex(ind, self.Size())];
         })
    .def("__getitem__", [](MultiVector & self, py::slice inds) {
        auto [start, step, n] = InitSlice (inds, self.Size());
        if (step != 1)
          throw Exception ("slices with non-unit distance not allowed");
        return shared_ptr<MultiVector>(self.Range(IntRange(start, start+n)));
      })
    .def("__getitem__", [](MultiVector & self, const Array<int> & ainds) {
        Array<int> inds(ainds);
        for (auto & i : inds) i = PyWrapIndex(i, self.Size());
        return shared_ptr<MultiVector>(self.SubSet(inds));
      })
    .def("__setitem__", [](MultiVector & x, int nr, DynamicVectorExpression & expr)
        {
          nr = PyWrapIndex(nr, x.Size());
          if( !x.IsComplex() )
              expr.AssignTo (1, *x[nr]);
          else
              expr.AssignTo (Complex(1), *x[nr]);
        })
    .def("__setitem__", [](MultiVector & x, int nr, double val)
        {
          nr = PyWrapIndex(nr, x.Size());
          *x[nr] = val;
        })
    .def("__setitem__", [](MultiVector & x, int nr, Complex val)
        {
          nr = PyWrapIndex(nr, x.Size());
          *x[nr] = val;
        })
    
    .def("__setitem__", [](MultiVector & self, py::slice inds, MultiVector & y) {
          auto [start, step, n] = InitSlice (inds, self.Size());
          if (step != 1)
            throw Exception ("slices with non-unit distance not allowed");
          *self.Range(IntRange(start, start+n)) = y;
      })
    .def("__setitem__", [](MultiVector & self, py::slice inds, const MultiVectorExpr & v2) {
          auto [start, step, n] = InitSlice (inds, self.Size());
          if (step != 1)
            throw Exception ("slices with non-unit distance not allowed");
          PyCheckSize(v2.Size(), n, "multivector size");
          auto selfr = self.Range(IntRange(start, start+n));
          Vector<> ones(n); ones = 1;
          v2.AssignTo (ones, *selfr);
      })
    .def("__setitem__", [](MultiVector & self, std::vector<int> inds, MultiVector & v2) {
        for (auto & i : inds) i = PyWrapIndex(i, self.Size());
        auto selfr = self.SubSet(ArrayFromVector(inds));
        *selfr = v2; })
        /*
        return *self.SubSet(ArrayFromVector(inds));
      })
        */
    .def("__setitem__", [](MultiVector & self, std::vector<int> inds, const MultiVectorExpr & v2) {
        for (auto & i : inds) i = PyWrapIndex(i, self.Size());
        auto selfr = self.SubSet(ArrayFromVector(inds));
        *selfr = v2; })
    .def("__getitem__", [](MultiVector & self, std::tuple<py::slice,py::slice> ind) -> shared_ptr<MultiVector>
	 {
	   auto vecs = get<0>(ind);
	   auto subvecs = get<1>(ind);
	   auto [start1, step1, n1] = InitSlice (vecs, self.Size());
	   if (step1 != 1)
	     throw Exception ("slices with non-unit distance not allowed");
	   auto [start2, step2, n2] = InitSlice (subvecs, self.RefVec()->Size());
	   if (step2 != 1)
	     throw Exception ("slices with non-unit distance not allowed");
	   return self.Range(IntRange(start1,start1+n1))->VectorRange(IntRange(start2, start2+n2));
	 })

    .def(py::pickle([](const MultiVector & mv)
                    {
                      py::object ref = mv.Size() ? py::none() : py::cast(mv.RefVec());
                      return py::make_tuple(makePyTuple(ArrayObject(mv)), ref);
                    },
                    [](py::tuple state)
                    {
                      auto vecs = makeCArray<shared_ptr<BaseVector>>(state[0]);
                      if (vecs.Size() == 0)
                        {
                          if (state.size() < 2 || state[1].is_none())
                            throw py::value_error("cannot unpickle empty MultiVector without reference vector");
                          return make_shared<MultiVector>(state[1].cast<shared_ptr<BaseVector>>(), 0);
                        }
                      return make_shared<MultiVector>(vecs);
                    }))
                    
    .def_property("data",
                  [](shared_ptr<MultiVector> self)
                  { return self; },
                  [](shared_ptr<MultiVector> self, const MultiVectorExpr & v2)
                  { *self = v2; })
    .def("Expand", &MultiVector::Extend, "deprecated, use Extend instead")
    .def("Extend", &MultiVector::Extend)
    .def("Append", [](MultiVector & x, shared_ptr<BaseVector> v)
         {
           if (x.RefVec()) PyCheckSize(v->Size(), x.RefVec()->Size(), "vector size");
           x.Append(v);
         })
    .def("AppendOrthogonalize", [](MultiVector & mv, shared_ptr<BaseVector> v, BaseMatrix * ip, bool parallel, int iterations)
         {
           if (mv.RefVec()) PyCheckSize(v->Size(), mv.RefVec()->Size(), "vector size");
           if (!mv.IsComplex())
             return py::cast(mv.T_AppendOrthogonalize<double>(v, ip, parallel, iterations));
           else
             return py::cast(mv.T_AppendOrthogonalize<Complex>(v, ip, parallel, iterations));
         },
         py::arg("vec"), py::arg("ipmat")=nullptr, py::arg("parallel")=true, py::arg("iterations")=2,
         "assumes that existing vectors are orthogonal, and orthogonalize new vector against existing vectors")
    .def("Replace", [](MultiVector & x, int ind, shared_ptr<BaseVector> v2)
         {
           ind = PyWrapIndex(ind, x.Size());
           PyCheckSize(v2->Size(), x.RefVec()->Size(), "vector size");
           x.Replace(ind, v2);
         }, py::arg("ind"), py::arg("v2"))
    .def("Replace", [](MultiVector & x, std::vector<int> inds, MultiVector & v2)
         {
           PyCheckSize(v2.Size(), inds.size(), "multivector size");
           for (auto & i : inds) i = PyWrapIndex(i, x.Size());
           if (inds.size() && v2.RefVec()->Size() != x.RefVec()->Size())
             throw py::value_error("vector size mismatch");
           for (size_t i = 0; i < inds.size(); i++)
             x.Replace(inds[i], v2[i]);
         }, py::arg("inds"), py::arg("mv2"))
    .def("InnerProduct", [](MultiVector & x, MultiVector & y, bool conjugate)
        { 
          CheckMVCompat(x, y);
          if( !x.IsComplex() )
            return py::cast(x.InnerProductD(y));
          else
            return py::cast(x.InnerProductC(y, conjugate));
        }, py::arg("other"), py::arg("conjugate")=py::cast(true))
    .def("InnerProduct", [](MultiVector & x, BaseVector & y, bool conjugate)
        { 
          CheckMVCompat(x, y);
          if( !x.IsComplex() )
            return py::cast(x.InnerProductD(y));
          else
            return py::cast(x.InnerProductC(y, conjugate));
        }, py::arg("other"), py::arg("conjugate")=py::cast(true))

    .def("InnerProduct", [](MultiVector & x, MultiVectorExpr & y, bool conjugate)
        { 
          CheckMVCompat(x, *y.CreateVector());
          if( !x.IsComplex() )
            return py::cast(x.InnerProductD(y));
          else
            return py::cast(x.InnerProductC(y, conjugate));
        }, py::arg("other"), py::arg("conjugate")=py::cast(true))
    /*
    .def("Orthogonalize", [](MultiVector & x, BaseMatrix * ipmat)
         {
           x.Orthogonalize(ipmat);
         },py::arg("ipmat")=nullptr)
    */
    .def("Orthogonalize",[](MultiVector & x, BaseMatrix * ipmat)
         {
           if (!x.IsComplex())
             return py::cast(x.T_Orthogonalize<double>(ipmat));
           else
             return py::cast(x.T_Orthogonalize<Complex>(ipmat));
         }, py::arg("ipmat")=nullptr,
         "Orthogonalize vectors by modified Gram-Schmidt, returns R-factor of QR decomposition (only ipmat version, for the moment)")
    .def("__mul__", [](shared_ptr<MultiVector> x, Vector<double> a) 
         {
           PyCheckSize(a.Size(), x->Size(), "vector length");
           return DynamicVectorExpression(make_shared<MultiVecAxpyExpr<double>>(a, x)); })
    .def("__mul__", [](shared_ptr<MultiVector> x, Vector<Complex> a) 
         {
           PyCheckSize(a.Size(), x->Size(), "vector length");
           return DynamicVectorExpression(make_shared<MultiVecAxpyExpr<Complex>>(a, x)); })

    .def("__mul__", [](shared_ptr<MultiVector> x, Matrix<double> a)
         -> shared_ptr<MultiVectorExpr>
         {
           return make_shared<MultiVecMatrixExpr<double>>(a, x);
         })
    .def("__mul__", [](shared_ptr<MultiVector> x, Matrix<Complex> a)
         -> shared_ptr<MultiVectorExpr>
         { return make_shared<MultiVecMatrixExpr<Complex>>(a, x); })
    ;
  

  typedef BaseMatrix BM;

  class BaseMatrixTrampoline : public BaseMatrix {
    public:
      using BaseMatrix::BaseMatrix;
      BaseMatrixTrampoline() : BaseMatrix()
          {
            static_assert( sizeof(BaseMatrix)==sizeof(BaseMatrixTrampoline), "slkdf");
          }

      bool IsComplex() const override {
        pybind11::gil_scoped_acquire gil;         
        if (auto overload = pybind11::get_overload(this, "IsComplex"))
          return py::cast<bool> (overload());
        return false;
      }

      void Update() override {
        pybind11::gil_scoped_acquire gil;
        if (auto overload = pybind11::get_overload(this, "Update")) {
          overload();
        }
        BaseMatrix::Update();
      }

    tuple<size_t, size_t> Shape() const override
      {
        pybind11::gil_scoped_acquire gil; 
        pybind11::function overload = pybind11::get_overload(this, "Shape");
        if(overload)
          return py::cast<tuple<size_t, size_t>>(overload());
        else
          {
            auto height = pybind11::get_overload(this, "Height");
            auto width = pybind11::get_overload(this, "Width");
            if(!height || !width)
              throw Exception("Shape must be overloaded in BaseMatrix!");
            return { py::cast<size_t>(height()), py::cast<size_t>(width()) };
          }
      }
      
      int VHeight() const override {
        return get<0>(Shape());
      }

      int VWidth() const override { 
        return get<1>(Shape());
      }
      


      // python classes may define the formats, or the vectors (old style)
      AutoVector CreateRowVector () const override {
        py::gil_scoped_acquire gil;
        if (auto overload = pybind11::get_overload(this, "CreateRowVector"))
          return py::cast<shared_ptr<BaseVector>> (overload());
        if (auto overload = pybind11::get_overload(this, "CreateVector"))
          return py::cast<shared_ptr<BaseVector>> (overload(false));
        return BaseMatrix::CreateRowVector();
      }

      AutoVector CreateColVector () const override {
        py::gil_scoped_acquire gil;
        if (auto overload = pybind11::get_overload(this, "CreateColVector"))
          return py::cast<shared_ptr<BaseVector>> (overload());
        if (auto overload = pybind11::get_overload(this, "CreateVector"))
          return py::cast<shared_ptr<BaseVector>> (overload(true));
        return BaseMatrix::CreateColVector();
      }

      VecFormat RowFormat () const override {
        py::gil_scoped_acquire gil;
        if (auto overload = pybind11::get_overload(this, "RowFormat"))
          return py::cast<VecFormat> (overload());
        if (pybind11::get_overload(this, "CreateRowVector") || pybind11::get_overload(this, "CreateVector"))
          return CreateRowVector().GetFormat();
        // shape only, from Height/Width or Shape
        try { return VecFormat (size_t(VWidth())); }
        catch (Exception &) { return VecFormat(); }
      }

      VecFormat ColFormat () const override {
        py::gil_scoped_acquire gil;
        if (auto overload = pybind11::get_overload(this, "ColFormat"))
          return py::cast<VecFormat> (overload());
        if (pybind11::get_overload(this, "CreateColVector") || pybind11::get_overload(this, "CreateVector"))
          return CreateColVector().GetFormat();
        // shape only, from Height/Width or Shape
        try { return VecFormat (size_t(VHeight())); }
        catch (Exception &) { return VecFormat(); }
      }

      void Mult (const BaseVector & x, BaseVector & y) const override {
        pybind11::gil_scoped_acquire gil;
        
        if (auto overload = pybind11::get_overload(this, "Mult")) 
          overload(x.shared_from_this(), y.shared_from_this());          
        else
          BaseMatrix::Mult(x,y);
      }

      void MultTrans (const BaseVector & x, BaseVector & y) const override {
        pybind11::gil_scoped_acquire gil;
        
        if (auto overload = pybind11::get_overload(this, "MultTrans"))
          overload(x.shared_from_this(), y.shared_from_this());
        else
          BaseMatrix::MultTrans(x,y);
      }

      void MultAdd (double s, const BaseVector & x, BaseVector & y) const override {
        pybind11::gil_scoped_acquire gil;

        if (auto overload = pybind11::get_overload(this, "MultAdd"))
          overload(s, x.shared_from_this(), y.shared_from_this());
        else
          BaseMatrix::MultAdd(s, x, y);
      }

      void MultTransAdd (double s, const BaseVector & x, BaseVector & y) const override {
        pybind11::gil_scoped_acquire gil;

        if (auto overload = pybind11::get_overload(this, "MultTransAdd"))
          overload(s, x.shared_from_this(), y.shared_from_this());
        else
          BaseMatrix::MultTransAdd(s, x, y);
      }


      void MultAdd (Complex s, const BaseVector & x, BaseVector & y) const override {
        pybind11::gil_scoped_acquire gil;

        if (auto overload = pybind11::get_overload(this, "MultAdd"))
          overload(s, x.shared_from_this(), y.shared_from_this());
        else
          BaseMatrix::MultAdd(s, x, y);
      }
      void MultTransAdd (Complex s, const BaseVector & x, BaseVector & y) const override {
        pybind11::gil_scoped_acquire gil;

        if (auto overload = pybind11::get_overload(this, "MultTransAdd"))
          overload(s, x.shared_from_this(), y.shared_from_this());
        else
          BaseMatrix::MultTransAdd(s, x, y);
      }
    };
  

    
    

  py::class_<BaseMatrix, shared_ptr<BaseMatrix>, BaseMatrixTrampoline>(m, "BaseMatrix")
    /*
    .def("__init__", [](BaseMatrix *instance) { 
        new (instance) BaseMatrixTrampoline(); }
        )
    */
    .def_static("GetDefaultInverseType", &BaseMatrix::GetDefaultInverseType)
    .def_static("SetDefaultInverseType", &BaseMatrix::SetDefaultInverseType, py::arg("type"))
    .def(py::init<> ())
    .def(py::init<>([] (shared_ptr<BaseVector> vec)
                    { return make_shared<BaseMatrixFromVector> (vec); }))
    .def(py::init<>([] (shared_ptr<MultiVector> vec)
                    { return make_shared<BaseMatrixFromMultiVector> (vec); }))
    .def(py::init<>([] (Matrix<> mat)
                    { return make_shared<BaseMatrixFromMatrix<>> (std::move(mat)); }))
    .def(py::init<>([] (Matrix<Complex> mat)
                    { return make_shared<BaseMatrixFromMatrix<Complex>> (std::move(mat)); }))
    .def(py::init<>([] (py::object pyob)
                    { return make_shared<PyLinearOperator> (pyob); }))
    .def("__str__", [](BaseMatrix &self) { return ToString<BaseMatrix>(self); } )
    .def_property_readonly("height", [] ( BaseMatrix & self)
                           { return self.Height(); }, "Height of the matrix" )
    .def_property_readonly("width", [] ( BaseMatrix & self)
                           { return self.Width(); }, "Width of the matrix" )
    .def_property_readonly("is_complex", [] ( BaseMatrix & self)
                           { return self.IsComplex(); }, "is the matrix complex-valued ?" )
    .def_property_readonly("is_symmetric", &BaseMatrix::IsSymmetric)
    .def_property_readonly("nze", [] ( BaseMatrix & self)
                           { return self.NZE(); }, "number of non-zero elements")
    .def_property_readonly("local_mat", [](shared_ptr<BaseMatrix> & mat) { return mat; })
    .def_property_readonly ("comm", [](const BaseVector & self) { return self.GetCommunicator(); })
    
    .def("GetMemoryUsage", [] (const BaseMatrix & self)
         {
           py::list ret;
           for (auto & mu : self.GetMemoryUsage())
             ret.append (py::cast (mu));
           return ret;
         }, "memory held by the operator, one entry per storage block")
    .def("GetOperatorInfo", [] (BaseMatrix & self)
         {
           stringstream str;
           self.PrintOperatorInfo(str);
           return str.str();
         })

    .def("__stats__", [](BaseMatrix &self, bool total) {
      return self.GetStats(total);
    }, py::arg("total")=true, "return loads[bytes] / stores[bytes] / flops")
    
    .def("CreateMatrix", [] ( BaseMatrix & self)
         { return self.CreateMatrix(); }, "Create matrix of same dimension and same sparsestructure" )

    
    .def("CreateRowVector", [] ( BaseMatrix & self)
        { return shared_ptr<BaseVector>(self.CreateRowVector()); } )
    .def("CreateColVector", [] ( BaseMatrix & self)
        { return shared_ptr<BaseVector>(self.CreateColVector()); } )
    .def("CreateRowVector", [] ( BaseMatrix & self, const BaseVector & like)
        { return shared_ptr<BaseVector>(self.CreateRowVectorFor(like)); }, py::arg("like"),
         "row vector, open axes (scalar, device, ...) taken from the given vector")
    .def("CreateColVector", [] ( BaseMatrix & self, const BaseVector & like)
        { return shared_ptr<BaseVector>(self.CreateColVectorFor(like)); }, py::arg("like"),
         "col vector, open axes (scalar, device, ...) taken from the given vector")
    .def("RowFormat", &BaseMatrix::RowFormat, "what the operator knows about its row vectors")
    .def("ColFormat", &BaseMatrix::ColFormat, "what the operator knows about its col vectors")
    .def("CreateVector", [] ( BaseMatrix & self, bool colvec)
        {
          if (colvec)
            return shared_ptr<BaseVector>(self.CreateColVector());
          else
            return shared_ptr<BaseVector>(self.CreateRowVector());
        }, py::arg("colvector")=false )
    
    .def("AsVector", [] (shared_ptr<BM> m)
                                      {
                                        return shared_ptr<BaseVector> (&m->AsVector(), [m](BaseVector*) { });
                                      }, "Interprets the matrix values as a vector")

    .def("Mult",         [](BaseMatrix &m, BaseVector &x, BaseVector &y) { m.CheckFormats(x, y); m.Mult(x, y); }, py::call_guard<py::gil_scoped_release>(), py::arg("x"), py::arg("y"))
    .def("MultAdd",      [](BaseMatrix &m, double s, BaseVector &x, BaseVector &y) { m.CheckFormats(x, y); m.MultAdd (s, x, y); }, py::arg("value"), py::arg("x"), py::arg("y"), py::call_guard<py::gil_scoped_release>())
    .def("MultTrans",    [](BaseMatrix &m, double s, BaseVector &x, BaseVector &y) { m.CheckFormats(x, y, true); y=0; m.MultTransAdd (1.0, x, y); }, py::arg("value"), py::arg("x"), py::arg("y"), py::call_guard<py::gil_scoped_release>())
    .def("MultTransAdd",  [](BaseMatrix &m, double s, BaseVector &x, BaseVector &y) { m.CheckFormats(x, y, true); m.MultTransAdd (s, x, y); }, py::arg("value"), py::arg("x"), py::arg("y"), py::call_guard<py::gil_scoped_release>())
    .def("MultScale",    [](BaseMatrix &m, double s, BaseVector &x, BaseVector &y)
          {
              m.CheckFormats(x, y);
              m.Mult (x,y);
              if(s!=1.0)
                  y *= s;
          }, py::arg("value"), py::arg("x"), py::arg("y") , py::call_guard<py::gil_scoped_release>())
    .def("MultAdd",      [](BaseMatrix &m, Complex s, BaseVector &x, BaseVector &y) { m.CheckFormats(x, y, false, s.imag() != 0); m.MultAdd (s, x, y); }, py::arg("value"), py::arg("x"), py::arg("y"), py::call_guard<py::gil_scoped_release>())
    .def("MultTrans",    [](BaseMatrix &m, Complex s, BaseVector &x, BaseVector &y) { m.CheckFormats(x, y, true); y=0; m.MultTransAdd (1.0, x, y); }, py::arg("value"), py::arg("x"), py::arg("y"), py::call_guard<py::gil_scoped_release>())
    .def("MultTransAdd",  [](BaseMatrix &m, Complex s, BaseVector &x, BaseVector &y) { m.CheckFormats(x, y, true, s.imag() != 0); m.MultTransAdd (s, x, y); }, py::arg("value"), py::arg("x"), py::arg("y"), py::call_guard<py::gil_scoped_release>())
    .def("MultScale",    [](BaseMatrix &m, Complex s, BaseVector &x, BaseVector &y)
          {
              m.CheckFormats(x, y, false, s.imag() != 0);
              m.Mult (x,y);
              if(s!=1.0)
                  y *= s;
          }, py::arg("value"), py::arg("x"), py::arg("y"), py::call_guard<py::gil_scoped_release>() )

    .def("__iadd__", [] (BM &m, BM &m2) { 
        m.AsVector()+=m2.AsVector();
      }, py::arg("mat"), py::call_guard<py::gil_scoped_release>())

    .def("GetInverseType", &BM::GetInverseType)
    .def("SetInverseType", &BM::SetInverseType)
    .def("Inverse", [](BM &m, shared_ptr<BitArray> freedofs,
                       std::variant<std::monostate,string,py::object> inverse, std::optional<Flags> flags)
    {
      if (m.Height() != m.Width())
        throw py::value_error("Inverse: matrix is not square");
      if (freedofs && freedofs->Size() < m.Height())
        throw py::value_error("freedofs size is " + ToString(freedofs->Size()) + ", needs at least " + ToString(m.Height()));
      if (string * invstr = get_if<string>(&inverse))
        if (*invstr != "")
          {
            m.SetInverseType(*invstr);
            m.SetInverseCreator(nullptr);
          }

      if (py::object * invobj = get_if<py::object>(&inverse))
        {
          // stored in the matrix, which may be deleted without holding the gil
          shared_ptr<py::object> pyfunc;
          {
            py::gil_scoped_acquire acq;   // refcount of the copy
            pyfunc = shared_ptr<py::object>(new py::object(*invobj),
                                            [](py::object * f) { py::gil_scoped_acquire acq; delete f; });
          }
          BaseMatrix::T_INVCREATOR func =
            [pyfunc](shared_ptr<BaseMatrix> mat, shared_ptr<BitArray> subset, shared_ptr<const Array<int>>) -> shared_ptr<BaseMatrix>
            {
              py::gil_scoped_acquire acq;
              py::object inv = (*pyfunc)(py::cast(mat), py::cast(subset));
              return py::cast<shared_ptr<BaseMatrix>> (inv);
            };
          m.SetInverseCreator(func);
        }
      
      if (flags)
        m.SetInverseFlags (*flags);
      return m.InverseMatrix(freedofs);
    }
      ,"Inverse", py::arg("freedofs")=nullptr, py::arg("inverse")=nullopt, py::arg("flags")=nullopt,
      docu_string(R"raw_string(Calculate inverse of sparse matrix
Parameters:

freedofs : BitArray
  If set, invert only the rows/columns the matrix defined by the bit array, otherwise invert the whole matrix

inverse : string
  Solver to use, allowed values are:
    sparsecholesky - internal solver of NGSolve for symmetric matrices
    umfpack        - solver by Suitesparse/UMFPACK (if NGSolve was configured with USE_UMFPACK=ON)
    pardiso        - Intel MKL PARDISO, linked at compile-time (USE_MKL=ON), otherwise libmkl_rt
                     from the mkl pip package or the library search path is loaded at run-time.

flags : dict
  Options of the solver. For sparsecholesky (ordering of saddle point matrices):
    late     - "zero" (default): dofs with zero diagonal are eliminated after their neighbours,
               "nonpos": also dofs with negative diagonal (real matrices), "off": no constraints
    densefac - rows with more than densefac*sqrt(n) entries (NumberSpace dofs) are not ordered
               but eliminated at the end (default 10, 0 switches it off)
    lastdofs - list of dofs to be eliminated at the end
    waitfrac - wait only for this fraction of the neighbours (less fill, heuristic, default 1)
)raw_string"), py::call_guard<py::gil_scoped_release>())
    // .def("Inverse", [](BM &m)  { return m.InverseMatrix(); })

    .def_property_readonly("T", [](shared_ptr<BM> m)->shared_ptr<BaseMatrix>
                           { return TransposeOperator (m); }, "Return transpose of matrix")
    .def_property_readonly("H", [](shared_ptr<BM> m)->shared_ptr<BaseMatrix> { return make_shared<ConjTrans> (m); }, "Return conjugate transpose of matrix (WIP, only partially supported)")
    /*
    .def("__matmul__", [](shared_ptr<BM> ma, shared_ptr<EmbeddingTranspose> mb)->shared_ptr<BaseMatrix>
         { return make_shared<EmbeddedTransposeMatrix> (mb->Width(), mb->GetRange(), ma); }, py::arg("mat"))
    .def("__matmul__", [](shared_ptr<BM> ma, shared_ptr<BM> mb)->shared_ptr<BaseMatrix>
         { return make_shared<ProductMatrix> (ma, mb); }, py::arg("mat"))
    */
    .def("__matmul__", [](shared_ptr<BM> ma, shared_ptr<BM> mb)->shared_ptr<BaseMatrix>
         { return ComposeOperators (ma, mb); }, py::arg("mat"))
    
    .def("__add__", [](shared_ptr<BM> ma, shared_ptr<BM> mb)->shared_ptr<BaseMatrix>
         { return AddOperators (ma, mb, 1, 1); }, py::arg("mat"))
    // { return make_shared<SumMatrix> (ma, mb, 1, 1); }, py::arg("mat"))
    .def("__radd__", [](shared_ptr<BM> ma, int i) {
        if (i != 0) throw Exception("can only add integer 0 to BaseMatrix (for Python sum(list))");
        return ma; })
    .def("__sub__", [](shared_ptr<BM> ma, shared_ptr<BM> mb)->shared_ptr<BaseMatrix>
         { return AddOperators (ma, mb, 1, -1); }, py::arg("mat"))        
    // { return make_shared<SumMatrix> (ma, mb, 1, -1); }, py::arg("mat"))
    .def("__rmul__", [](shared_ptr<BM> ma, double a)->shared_ptr<BaseMatrix>
         { return make_shared<VScaleMatrix<double>> (ma, a); }, py::arg("value"))
    .def("__rmul__", [](shared_ptr<BM> ma, Complex a)->shared_ptr<BaseMatrix>
         { return make_shared<VScaleMatrix<Complex>> (ma, a); }, py::arg("value"))
    .def("__neg__", [](shared_ptr<BM> ma)->shared_ptr<BaseMatrix>
         { return make_shared<VScaleMatrix<double>> (ma, -1); })
    .def("__mul__", [](shared_ptr<BaseMatrix> m, shared_ptr<BaseVector> v)
         { return DynamicVectorExpression(make_shared<DynamicMatVecExpression>(m,v)); })
    // TODO: solve complex problem
    .def("__mul__", [](shared_ptr<BaseMatrix> mat, shared_ptr<MultiVector> x)
         -> shared_ptr<MultiVectorExpr>
         {
           return make_shared<MatMultiVecExpr> (mat, x); 
         })

    // to be used as scipy.LinearOperator
    .def_property_readonly ("shape", [](shared_ptr<BM> mat)
      { return tuple(mat->Height(), mat->Width()); })
    .def_property_readonly("dtype", [](shared_ptr<BM> mat)
      { return mat->IsComplex() ? py::dtype::of<Complex>() : py::dtype::of<double>(); })
    .def("matvec", [](shared_ptr<BM> mat, shared_ptr<BaseVector> x) -> shared_ptr<BaseVector>
         {
           mat->CheckFormats(*x, nullptr);
           return mat->Evaluate(*x);
           /*
           shared_ptr<BaseVector> y = mat->CreateColVector();
           *y = *mat * *x;
           return y;
           */
         })
    .def("rmatvec", [](shared_ptr<BM> mat, shared_ptr<BaseVector> x) -> shared_ptr<BaseVector>
         {
           mat->CheckFormats(*x, nullptr, true);
           return mat->EvaluateTrans(*x);
           /*
           shared_ptr<BaseVector> y = mat->CreateRowVector();
           // *y = *mat * *x;
           mat->MultTrans(*x,*y);
           return y;
           */
         })

    .def("ToDense", [](BM & m)
         {
           if (!m.IsComplex())
             return py::cast(m.ToDense<double>());
           else
             return py::cast(m.ToDense<Complex>());
         })

    .def("CreateSparseMatrix", [](BM & m)
    {
      return m.CreateSparseMatrix();
    })

    .def("__timing__", &BaseMatrix::Timing, py::arg("runs")=10)
    .def("Update", [](BM &m) { m.Update(); }, py::call_guard<py::gil_scoped_release>(), "Update matrix")
    .def("CreateDeviceMatrix",
         [] (shared_ptr<BaseMatrix> self, bool fp32) -> shared_ptr<BaseMatrix>
         {
           if (!fp32) return self->CreateDeviceMatrix();
           if (auto p = dynamic_pointer_cast<SparseMatrixSymmetric<double>> (self))
             return make_shared<DeviceSparseMatrix<float>> (*p, true);
           if (auto p = dynamic_pointer_cast<SparseMatrix<double>> (self))
             return make_shared<DeviceSparseMatrix<float>> (*p);
           if (dynamic_pointer_cast<SparseMatrix<float>> (self))
             return self->CreateDeviceMatrix();
           if (auto p = dynamic_pointer_cast<BlockJacobiPrecondSymmetric<double>> (self))
             return make_shared<DeviceBlockJacobi<float>> (*p);
           if (auto p = dynamic_pointer_cast<BlockJacobiPrecond<double>> (self))
             return make_shared<DeviceBlockJacobi<float>> (*p);
           if (dynamic_pointer_cast<PermutationMatrix> (self))
             return self->CreateDeviceMatrix();
           throw Exception ("CreateDeviceMatrix(fp32=True) is only implemented for "
                            "sparse matrices and block smoothers, got "
                            + string(typeid(*self).name()));
         }, py::arg("fp32")=false,
         "matrix on the device; fp32 uploads sparse values and block-Jacobi inverses in single precision")
    ;

  /*
    Device scalars in python. Arithmetic builds an expression, assigned
    to a scalar with  alpha.data = wd / as_s  - one kernel, no host
    round-trip. Get() reads the value back and waits for the queue.
  */
  using ngs_gpu::KernelArg;
  struct PyDevScalExpr
  {
    string type;    // "double" or "float"
    std::function<void(string & code, string & params, std::vector<KernelArg> & args)> emit;
  };
  py::class_<PyDevScalExpr> (m, "DeviceScalarExpr", "expression of device scalars, evaluated on assignment");

  auto bind_devicescalar = [&m] (auto proto, const char * name, const char * doc)
  {
    typedef decltype(proto) T;
    typedef DeviceScalar<T> DS;
    const string tname = DevScalTypeName<T>();

    // leaf and constant expressions of this precision
    auto leaf = [tname] (shared_ptr<DS> s) -> PyDevScalExpr
    {
      return { tname, [s, tname] (string & code, string & params, std::vector<KernelArg> & args)
        {
          auto nm = "s" + ToString(args.size());
          params += ", GLOBAL_IN(" + tname + "," + nm + ")";
          code += nm + "[0]";
          args.push_back (s->DevArg());
        } };
    };
    auto constant = [tname] (double v) -> PyDevScalExpr
    {
      return { tname, [v, tname] (string & code, string & params, std::vector<KernelArg> & args)
        {
          auto nm = "s" + ToString(args.size());
          params += ", VALUE(" + tname + "," + nm + ")";
          code += nm;
          if (tname == "double") args.push_back (KernelArg(double(v)));
          else args.push_back (KernelArg(float(v)));
        } };
    };
    auto assign = [tname] (DS & self, const PyDevScalExpr & e)
    {
      if (e.type != tname)
        throw Exception("DeviceScalar: expression of another precision");
      std::vector<KernelArg> args;
      string body = "s0[0] = ", params = ", GLOBAL(" + tname + ",s0)";
      args.push_back (self.DevArg());
      e.emit (body, params, args);
      body += ";";
      EvalScalarExpr (params, body, args);
    };

    py::class_<DS, shared_ptr<DS>, BaseScalar> (m, name, doc)
      .def(py::init<double>(), py::arg("value")=0.0)
      .def("Get", [] (DS & self) { return self.GetD(); }, "value on the host, waits for the queue")
      .def("Set", [] (DS & self, double v) { self.Set(v); })
      .def("__float__", [] (DS & self) { return self.GetD(); })
      .def("__repr__", [] (DS & self) { return string(DevScalTypeName<T>()) + " device scalar " + ToString(self.GetD()); })
      .def_property("data", [] (DS & self) { return self.GetD(); },
                    [assign, leaf] (shared_ptr<DS> self, py::object rhs)
                    {
                      if (py::isinstance<PyDevScalExpr>(rhs))
                        assign (*self, py::cast<PyDevScalExpr>(rhs));
                      else if (py::isinstance<DS>(rhs))
                        assign (*self, leaf (py::cast<shared_ptr<DS>>(rhs)));
                      else
                        self->Set (py::cast<double>(rhs));
                    }, "assign an expression, a device scalar or a number")
      .def("expr", [leaf] (shared_ptr<DS> self) { return leaf(self); })
      ;

    // operators: any combination of scalar, expression and number
    auto is_operand = [] (py::object o)
    {
      return py::isinstance<PyDevScalExpr>(o) || py::isinstance<DS>(o) ||
        py::isinstance<py::float_>(o) || py::isinstance<py::int_>(o);
    };
    auto to_expr = [leaf, constant] (py::object o) -> PyDevScalExpr
    {
      if (py::isinstance<PyDevScalExpr>(o)) return py::cast<PyDevScalExpr>(o);
      if (py::isinstance<DS>(o)) return leaf (py::cast<shared_ptr<DS>>(o));
      return constant (py::cast<double>(o));
    };
    auto binop = [to_expr, is_operand, tname] (char op, py::object a, py::object b) -> py::object
    {
      if (!is_operand(a) || !is_operand(b))   // e.g. scalar * vector: let the vector handle it
        return py::reinterpret_borrow<py::object>(Py_NotImplemented);
      auto ea = to_expr(a), eb = to_expr(b);
      if (ea.type != tname || eb.type != tname)
        throw Exception("DeviceScalar: expression mixes precisions");
      return py::cast (PyDevScalExpr{ tname, [ea, eb, op] (string & code, string & params, std::vector<KernelArg> & args)
        { code += "("; ea.emit (code, params, args); code += op; eb.emit (code, params, args); code += ")"; } });
    };
    auto func = [to_expr] (const char * f, py::object a) -> PyDevScalExpr
    {
      auto ea = to_expr(a);
      return { ea.type, [ea, f] (string & code, string & params, std::vector<KernelArg> & args)
        { code += string(f) + "("; ea.emit (code, params, args); code += ")"; } };
    };

    auto cls = py::cast<py::object>(m.attr(name));
    for (auto [pyname, op, reflected] : { std::tuple{"__add__",'+',false}, std::tuple{"__radd__",'+',true},
                                          std::tuple{"__sub__",'-',false}, std::tuple{"__rsub__",'-',true},
                                          std::tuple{"__mul__",'*',false}, std::tuple{"__rmul__",'*',true},
                                          std::tuple{"__truediv__",'/',false}, std::tuple{"__rtruediv__",'/',true} })
      {
        char c = op; bool r = reflected;
        cls.attr(pyname) = py::cpp_function ([binop, c, r] (py::object self, py::object other)
                                             { return r ? binop (c, other, self) : binop (c, self, other); },
                                             py::is_method(cls));
      }
    cls.attr("__neg__") = py::cpp_function ([func] (py::object self) { return func ("-", self); }, py::is_method(cls));
    cls.attr("Sqrt") = py::cpp_function ([func] (py::object self) { return func ("sqrt", self); }, py::is_method(cls));

    // the same operators on expressions of this precision
    auto ecls = py::cast<py::object>(m.attr("DeviceScalarExpr"));
    if (!py::hasattr(ecls, "__add__"))
      {
        for (auto [pyname, op, reflected] : { std::tuple{"__add__",'+',false}, std::tuple{"__radd__",'+',true},
                                              std::tuple{"__sub__",'-',false}, std::tuple{"__rsub__",'-',true},
                                              std::tuple{"__mul__",'*',false}, std::tuple{"__rmul__",'*',true},
                                              std::tuple{"__truediv__",'/',false}, std::tuple{"__rtruediv__",'/',true} })
          {
            char c = op; bool r = reflected;
            ecls.attr(pyname) = py::cpp_function ([c, r] (py::object self, py::object other) -> py::object
              {
                if (!(py::isinstance<PyDevScalExpr>(other) || py::isinstance<DeviceScalar<double>>(other) ||
                      py::isinstance<DeviceScalar<float>>(other) || py::isinstance<py::float_>(other) ||
                      py::isinstance<py::int_>(other)))
                  return py::reinterpret_borrow<py::object>(Py_NotImplemented);
                // resolve the precision from the expression operand
                auto e = py::cast<PyDevScalExpr>(self);
                auto conv = [&e] (py::object o) -> PyDevScalExpr
                {
                  if (py::isinstance<PyDevScalExpr>(o)) return py::cast<PyDevScalExpr>(o);
                  if (e.type == "double")
                    if (py::isinstance<DeviceScalar<double>>(o))
                      return py::cast<PyDevScalExpr>(o.attr("expr")());
                  if (e.type == "float")
                    if (py::isinstance<DeviceScalar<float>>(o))
                      return py::cast<PyDevScalExpr>(o.attr("expr")());
                  double v = py::cast<double>(o); string t = e.type;
                  return { t, [v, t] (string & code, string & params, std::vector<KernelArg> & args)
                    {
                      auto nm = "s" + ToString(args.size());
                      params += ", VALUE(" + t + "," + nm + ")";
                      code += nm;
                      if (t == "double") args.push_back (KernelArg(double(v)));
                      else args.push_back (KernelArg(float(v)));
                    } };
                };
                PyDevScalExpr ea = e, eb = conv(other);
                if (ea.type != eb.type) throw Exception("DeviceScalar: expression mixes precisions");
                if (r) std::swap (ea, eb);
                return py::cast (PyDevScalExpr{ ea.type, [ea, eb, c] (string & code, string & params, std::vector<KernelArg> & args)
                  { code += "("; ea.emit (code, params, args); code += c; eb.emit (code, params, args); code += ")"; } });
              }, py::is_method(ecls));
          }
        ecls.attr("__neg__") = py::cpp_function ([] (py::object self)
          {
            auto ea = py::cast<PyDevScalExpr>(self);
            return PyDevScalExpr{ ea.type, [ea] (string & code, string & params, std::vector<KernelArg> & args)
              { code += "-("; ea.emit (code, params, args); code += ")"; } };
          }, py::is_method(ecls));
        ecls.attr("Sqrt") = py::cpp_function ([] (py::object self)
          {
            auto ea = py::cast<PyDevScalExpr>(self);
            return PyDevScalExpr{ ea.type, [ea] (string & code, string & params, std::vector<KernelArg> & args)
              { code += "sqrt("; ea.emit (code, params, args); code += ")"; } };
          }, py::is_method(ecls));
      }
  };
  bind_devicescalar (double(), "DeviceScalarD", "scalar on the gpu, fp64");
  bind_devicescalar (float(), "DeviceScalarF", "scalar on the gpu, fp32");

  auto bind_devicevector = [&m] (auto proto, const char * name, const char * doc)
  {
    typedef DeviceVector<decltype(proto)> DV;
    py::class_<DV, shared_ptr<DV>, BaseVector> (m, name, doc)
      .def(py::init<size_t>(), py::arg("size"))
      .def(py::init<const BaseVector&>(), py::arg("vec"))
      .def("D2H", [] (DV & self)
           {
             // a copy in host-visible memory
             auto tmp = make_shared<DV> (self.Size(), MemType::Shared);
             tmp->Set (1.0, self);
             return tmp;
           }, "copy into a host-visible device vector")
      .def("WaitUntilCompleted", [] (DV & self) { self.GetQueue()->Finish(); },
           "wait until all queued kernels writing this vector are done")
      .def_property_readonly("memtype", [] (DV & self) { return self.GetMemType(); })
      .def_property_readonly("__cuda_array_interface__", [] (DV & self)
           {
             // the consumer may write through the pointer: device made current,
             // host copy invalidated, queued kernels finished
             typedef decltype(proto) T;
             auto buf = self.DevBufferRW();
             auto ptr = buf->DevicePtr();
             if (!ptr) throw Exception("__cuda_array_interface__: not a cuda vector");
             self.GetQueue()->Finish();
             py::dict cai;
             cai["version"] = 3;
             cai["shape"] = py::make_tuple(self.Size());
             cai["typestr"] = py::dtype::of<T>().attr("str");
             cai["data"] = py::make_tuple(ptr + self.DevOffset()*sizeof(T), false);
             cai["strides"] = py::none();
             return cai;
           }, "cuda array interface (cuda backend only), for cupy, numba, torch")
      ;
  };
  bind_devicevector (double(), "DeviceVectorD", "vector on the gpu, fp64");
  bind_devicevector (float(), "DeviceVectorF", "vector on the gpu, fp32");
  bind_devicevector (Complex(), "DeviceVectorC", "vector on the gpu, complex fp64");

  py::class_<DeviceSparseMatrix<double>, shared_ptr<DeviceSparseMatrix<double>>, BaseMatrix>
    (m, "DeviceSparseMatrixD", "csr matrix on the gpu, fp64");
  py::class_<DeviceSparseMatrix<float>, shared_ptr<DeviceSparseMatrix<float>>, BaseMatrix>
    (m, "DeviceSparseMatrixF", "csr matrix on the gpu, fp32");
  py::class_<DeviceBlockJacobi<double>, shared_ptr<DeviceBlockJacobi<double>>, BaseMatrix>
    (m, "DeviceBlockJacobiD", "block-Jacobi preconditioner on the gpu, fp64");
  py::class_<DeviceBlockJacobi<float>, shared_ptr<DeviceBlockJacobi<float>>, BaseMatrix>
    (m, "DeviceBlockJacobiF", "block-Jacobi preconditioner on the gpu, fp32");
  py::class_<DeviceDiagonalMatrix<double>, shared_ptr<DeviceDiagonalMatrix<double>>, BaseMatrix>
    (m, "DeviceDiagonalMatrixD", "diagonal matrix on the gpu, fp64");
  py::class_<DeviceDiagonalMatrix<float>, shared_ptr<DeviceDiagonalMatrix<float>>, BaseMatrix>
    (m, "DeviceDiagonalMatrixF", "diagonal matrix on the gpu, fp32");
  // explicit constructors from a host factorization, to choose the precision
  auto chol_of = [] (shared_ptr<BaseMatrix> mat) -> const SparseCholeskyTM<double> &
  {
    auto p = dynamic_pointer_cast<SparseCholeskyTM<double>> (mat);
    if (!p) throw Exception("DeviceSparseCholesky: expected a SparseCholesky factorization");
    return *p;
  };
  py::class_<DeviceSparseCholesky<double>, shared_ptr<DeviceSparseCholesky<double>>, BaseMatrix>
    (m, "DeviceSparseCholeskyD", "sparse Cholesky solver on the gpu, fp64")
    .def(py::init([chol_of] (shared_ptr<BaseMatrix> mat)
                  { return make_shared<DeviceSparseCholesky<double>> (chol_of(mat)); }), py::arg("factorization"));
  py::class_<DeviceSparseCholesky<float>, shared_ptr<DeviceSparseCholesky<float>>, BaseMatrix>
    (m, "DeviceSparseCholeskyF", "sparse Cholesky solver on the gpu, fp32")
    .def(py::init([chol_of] (shared_ptr<BaseMatrix> mat)
                  { return make_shared<DeviceSparseCholesky<float>> (chol_of(mat)); }), py::arg("factorization"));

  py::class_<BaseSparseMatrix, shared_ptr<BaseSparseMatrix>, BaseMatrix>
    (m, "BaseSparseMatrix", "sparse matrix of any type")
    .def_property("inverse_flags",
                  [](BaseSparseMatrix & self) { return self.GetInverseFlags(); },
                  [](BaseSparseMatrix & self, const Flags & flags) { self.SetInverseFlags(flags); },
                  "flags passed to the inverse (direct solver) created for this matrix")
    
    .def("CreateSmoother", [](shared_ptr<BaseSparseMatrix> m, shared_ptr<BitArray> ba,
                              bool GS) 
         {
           if (ba && ba->Size() < m->Height())
             throw py::value_error("freedofs size is " + ToString(ba->Size()) + ", needs at least " + ToString(m->Height()));
           if (GS) {
             auto pre = make_shared<SymmetricGaussSeidelPrecond>(m, ba);
             py::gil_scoped_acquire acq;
             return py::cast(pre);
           }
           else {
             auto pre = m->CreateJacobiPrecond(ba);
             py::gil_scoped_acquire acq;
             return py::cast(pre);
           }
         },
         py::call_guard<py::gil_scoped_release>(),
         py::arg("freedofs") = shared_ptr<BitArray>(),
         py::arg("GS") = false)
    
    .def("CreateBlockSmoother", [](shared_ptr<BaseSparseMatrix> m, py::object blocks, bool parallel,
                                   bool GS) 
         {
           shared_ptr<Table<int>> blocktable;
           if (py::extract<shared_ptr<Table<int>>>(blocks).check())
             {
               blocktable = py::extract<shared_ptr<Table<int>>>(blocks)();
             }
           else
           {
             size_t size = py::len(blocks);
           
             Array<int> cnt(size);
             size_t i = 0;
             for (auto block : blocks)
               cnt[i++] = py::len(block);
           
             i = 0;
             blocktable = make_shared<Table<int>>(cnt);
             for (auto block : blocks)
               {
                 auto row = (*blocktable)[i++];
                 size_t j = 0;
                 for (auto val : block)
                   row[j++] = val.cast<int>();
               }
           }
           if (m->Height() != m->Width())
             throw py::value_error("CreateBlockSmoother: matrix is not square");
           for (size_t i = 0; i < blocktable->Size(); i++)
             for (auto dof : (*blocktable)[i])
               PyCheckIndex(dof, m->Height(), "dof number");
           if (GS)
             return py::cast(make_shared<SymmetricBlockGaussSeidelPrecond>(m, blocktable));  
           else
             return py::cast(m->CreateBlockJacobiPrecond (blocktable, nullptr, parallel));
         }, py::arg("blocks"), py::arg("parallel")=false,
         py::arg("GS")=false)
    .def("DeleteZeroElements", [](shared_ptr<BaseSparseMatrix> m, double tol)
         {
           return m -> DeleteZeroElements(tol);
         })
     ;
  
  py::class_<S_BaseMatrix<double>, shared_ptr<S_BaseMatrix<double>>, BaseMatrix>
    (m, "S_BaseMatrixD", "base sparse matrix");
  py::class_<S_BaseMatrix<Complex>, shared_ptr<S_BaseMatrix<Complex>>, BaseMatrix>
    (m, "S_BaseMatrixC", "base sparse matrix");

  py::class_<CumulationOperator, shared_ptr<CumulationOperator>, BaseMatrix> (m, "CumulationOperator")
    .def(py::init<shared_ptr<ParallelDofs>>())
    ;

  py::class_<SumMatrix, shared_ptr<SumMatrix>, BaseMatrix> (m, "SumMatrix")
    .def_property_readonly("matA",  &SumMatrix::SPtrA)
    .def_property_readonly("matB",  &SumMatrix::SPtrB)
    ;
  py::class_<ProductMatrix, shared_ptr<ProductMatrix>, BaseMatrix> (m, "ProductMatrix")
    .def_property_readonly("matA",  &ProductMatrix::SPtrA)
    .def_property_readonly("matB",  &ProductMatrix::SPtrB)
    ;
  py::class_<VScaleMatrix<double>, shared_ptr<VScaleMatrix<double>>, BaseMatrix> (m, "ScaleMatrix")
    .def_property_readonly("mat",  &VScaleMatrix<double>::SPtrMat)
    ;
  py::class_<Transpose, shared_ptr<Transpose>, BaseMatrix> (m, "TransposeMatrix")
    .def_property_readonly("mat",  &Transpose::SPtrMat)
    ;

  
  py::class_<LoggingMatrix, shared_ptr<LoggingMatrix>, BaseMatrix> (m, "LoggingMatrix")
    .def(py::init<shared_ptr<BaseMatrix>,string,string,optional<NgMPI_Comm>>(),
         py::arg("mat"), py::arg("label"), py::arg("logfile")="stdout", py::arg("comm")=std::nullopt)
    ;
  
  py::class_<ConstantElementByElementMatrix<>, shared_ptr<ConstantElementByElementMatrix<>>, BaseMatrix>
    (m, "ConstEBEMatrix")
    .def(py::init<> ([] (size_t h, size_t w, Matrix<> mat,
                         py::list pycdofs, py::list pyrdofs)
                     {
                       auto rdofs = makeCTable<int> (pyrdofs);
                       auto cdofs = makeCTable<int> (pycdofs);
                       PyCheckSize(cdofs.Size(), rdofs.Size(), "number of col_ind rows");
                       for (size_t i = 0; i < cdofs.Size(); i++)
                         {
                           PyCheckSize(cdofs[i].Size(), mat.Height(), "col_ind row length");
                           for (auto dof : cdofs[i]) PyCheckIndex(dof, h, "col_ind dof number");
                         }
                       for (size_t i = 0; i < rdofs.Size(); i++)
                         {
                           PyCheckSize(rdofs[i].Size(), mat.Width(), "row_ind row length");
                           for (auto dof : rdofs[i]) PyCheckIndex(dof, w, "row_ind dof number");
                         }
                       
                       return make_shared<ConstantElementByElementMatrix<double>> (h, w, mat,
                                                                           std::move(cdofs), std::move(rdofs));
                     }),
         py::arg("h"), py::arg("w"), py::arg("matrix"),
         py::arg("col_ind"), py::arg("row_ind"))
    .def_property_readonly("mat", &ConstantElementByElementMatrix<>::GetMatrix)
    .def_property_readonly("row_ind", &ConstantElementByElementMatrix<>::GetRowDNums)
    .def_property_readonly("col_ind", &ConstantElementByElementMatrix<>::GetColDNums)
    ;

  m.def("ChebyshevIteration", [](shared_ptr<BaseMatrix> mat, shared_ptr<BaseMatrix> pre,
				 int steps, double lambda_min, double lambda_max)
	-> shared_ptr<BaseMatrix> {
	  struct HoldCheb : ChebyshevIteration
	  {
	    shared_ptr<BaseMatrix> hmat, hpre;
	    HoldCheb (shared_ptr<BaseMatrix> m, shared_ptr<BaseMatrix> p, int st)
	      : ChebyshevIteration(*m, *p, st), hmat(m), hpre(p) { }
	  };
	  auto cheb = make_shared<HoldCheb>(mat, pre, steps);
	  cheb->SetBounds(lambda_min, lambda_max);
	  return cheb;
	}, py::arg("mat"), py::arg("pre"),
	py::arg("steps") = 3, py::arg("lam_min") = 1, py::arg("lam_max") = 1);
  
  py::class_<BlockMatrix, BaseMatrix, shared_ptr<BlockMatrix>> (m, "BlockMatrix")
    .def(py::init<> ([] (vector<vector<OptPtr<BaseMatrix>>> mats)
                     {
                       Array<Array<shared_ptr<BaseMatrix>>> m2;
                       for (auto mrow : mats)
                         {
                           Array<shared_ptr<BaseMatrix>> mrow2;
                           for (auto m : mrow) mrow2 += m;
                           m2 += mrow2;
                         }
                       return make_shared<BlockMatrix> (m2);
                     }), py::arg("mats"), "Make BlockMatrix with given array of matrices")
    .def("__getitem__", [](BlockMatrix & self, py::tuple inds) { 
        if (py::len(inds) != 2)
          throw Exception ("BlockMatrix needs two indices to access block");

        int row = PyCheckIndex(inds[0].cast<int>(), self.BlockRows(), "block row");
        int col = PyCheckIndex(inds[1].cast<int>(), self.BlockCols(), "block column");
        return self(row,col); 
      }, py::arg("inds"), "Return value at given position")
    .def_property_readonly("row_nblocks", [](BlockMatrix & mat) { return mat.BlockRows(); })
    .def_property_readonly("col_nblocks", [](BlockMatrix & mat) { return mat.BlockCols(); })
    ;

  py::class_<DynamicVectorExpression> (m, "DynamicVectorExpression")
    .def(py::init<shared_ptr<BaseVector>>())
    .def(py::init([] (py::array_t<double> bvec)
                  {
                    auto vec = bvec. template unchecked<1>();
                    shared_ptr<BaseVector> bv = make_shared<VFlatVector<const double>> (vec.size(), &vec(0));
                    return DynamicVectorExpression(bv);
                  }), py::keep_alive<1,2>())
    .def(py::init([] (py::array_t<Complex> bvec)
                  {
                    auto vec = bvec. template unchecked<1>();
                    shared_ptr<BaseVector> bv = make_shared<VFlatVector<const Complex>> (vec.size(), &vec(0));
                    return DynamicVectorExpression(bv);
                  }), py::keep_alive<1,2>())
    .def(py::self+py::self)
    .def(py::self-py::self)
    .def("__neg__", [] (DynamicVectorExpression a) { return (-1.0)*a; })    
    .def(double()*py::self)
    .def("__rmul__", [] (DynamicVectorExpression a, Complex scal) { return scal*a; })

    /*
      // crashing, why ? 
    .def("InnerProduct", [](DynamicVectorExpression a, py::args la, py::kwargs kw)
         { auto evalv = a.Evaluate();
           reeturn py::cast(evalv).attr("InnerProduct")(la, kw);
         })
    */
    // only the real case, for the moment ..
    .def("InnerProduct", [](DynamicVectorExpression v1, BaseVector & v2)
         { auto v = v1.Evaluate();
           return InnerProduct<double> (v, v2); })
    .def("Norm", [](DynamicVectorExpression v1)
         { return v1.Evaluate().L2Norm(); })
    .def("Evaluate", [](DynamicVectorExpression expr)
         {
           return shared_ptr<BaseVector> (expr.Evaluate());
         }, "create vector and evaluate expression into it")
    .def("CreateVector", [](DynamicVectorExpression expr)
         {
           return shared_ptr<BaseVector> (expr.CreateVector());
         }, "create vector")
  ;

  py::implicitly_convertible<BaseVector, DynamicVectorExpression>();
  py::implicitly_convertible<DynamicVectorExpression, BaseVector>();
  py::implicitly_convertible<py::array_t<double>, DynamicVectorExpression>();
  py::implicitly_convertible<py::array_t<double>, BaseVector>();
  py::implicitly_convertible<py::array_t<Complex>, DynamicVectorExpression>();
  py::implicitly_convertible<py::array_t<Complex>, BaseVector>();
  
#ifndef PARALLEL

  m.def("ParallelMatrix", [](py::object mat, py::object row_pardofs, py::object col_pardofs, py::object op) {
      throw Exception("Sorry, ParallelMatrix only available in MPI version!");
    }, py::arg("mat")=py::none(), py::arg("row_pardofs")=py::none(), py::arg("col_pardofs")=py::none(), py::arg("op")=py::none());
  m.def("ParallelMatrix", [](py::object mat, py::object pardofs, py::object op) {
      throw Exception("Sorry, ParallelMatrix only available in MPI version!");
    }, py::arg("mat")=py::none(), py::arg("pardofs")=py::none(), py::arg("op")=py::none());
    
#else
  
  auto parmat = py::class_<ParallelMatrix, shared_ptr<ParallelMatrix>, BaseMatrix>
    (m, "ParallelMatrix", "MPI-distributed matrix");

  py::enum_<PARALLEL_OP>(parmat, "PARALLEL_OP", "enum of possible parallel ops")
    .value("C2C", C2C)
    .value("C2D", C2D)
    .value("D2C", D2C)
    .value("D2D", D2D)
    .export_values()
    ;

  parmat.def(py::init<shared_ptr<BaseMatrix>, shared_ptr<ParallelDofs>, PARALLEL_OP>(),
	     py::arg("mat"), py::arg("pardofs"), py::arg("op")=C2D)
    .def(py::init<shared_ptr<BaseMatrix>, shared_ptr<ParallelDofs>, shared_ptr<ParallelDofs>, PARALLEL_OP>(),
	 py::arg("mat"), py::arg("row_pardofs"), py::arg("col_pardofs"), py::arg("op")=C2D)
    .def_property_readonly("row_pardofs", [](ParallelMatrix & mat) { return mat.GetRowParallelDofs(); })
    .def_property_readonly("col_pardofs", [](ParallelMatrix & mat) { return mat.GetColParallelDofs(); })
    .def_property_readonly("local_mat", [](ParallelMatrix & mat) { return mat.GetMatrix(); })
    .def_property_readonly("op_type", [](ParallelMatrix & mat) { return mat.GetOpType(); })
    ;


  py::class_<FETI_Jump_Matrix, shared_ptr<FETI_Jump_Matrix>, BaseMatrix>
    (m, "FETI_Jump", "B-matrix of the FETI-system")
    .def(py::init<shared_ptr<ParallelDofs>>(),
	 py::arg("pardofs"))
    .def(py::init<shared_ptr<ParallelDofs>, shared_ptr<ParallelDofs>>(),
	 py::arg("pardofs"), py::arg("u_pardofs"))
    .def_property_readonly("row_pardofs", [](FETI_Jump_Matrix & mat) { return mat.GetRowParallelDofs(); })
    .def_property_readonly("col_pardofs", [](FETI_Jump_Matrix & mat) { return mat.GetColParallelDofs(); })
    ;
#endif
  

  
  ExportSparseMatrix<double>(m);
  ExportSparseMatrix<float>(m);
  ExportSparseMatrix<Complex>(m);
  Iterate<MAX_SYS_DIM> ([&] (auto NM)
  {
    constexpr int N = NM+1;
    if constexpr (N >= 2 && N <= 3)
      {
        ExportSparseMatrix<Mat<N,N,double>>(m);
        ExportSparseMatrix<Mat<N,N,Complex>>(m);
      }
  });


  py::class_<SparseMatrixDynamic<double>, shared_ptr<SparseMatrixDynamic<double>>, BaseMatrix>
    (m, "SparseMatrixDynamic")
    .def(py::init([] (const BaseMatrix & mat) -> shared_ptr<SparseMatrixDynamic<double>>
                  {
                    if (auto ptr = dynamic_cast<const SparseMatrix<double>*> (&mat); ptr)
                      return make_shared<SparseMatrixDynamic<double>> (*ptr);
                    shared_ptr<SparseMatrixDynamic<double>> res;
                    Iterate<MAX_SYS_DIM> ([&] (auto NM)
                    {
                      constexpr int N = NM+1;
                      if constexpr (N >= 2)
                        if (auto ptr = dynamic_cast<const SparseMatrix<Mat<N,N>>*> (&mat); ptr)
                          res = make_shared<SparseMatrixDynamic<double>> (*ptr);
                    });
                    if (res) return res;
                    return nullptr;
                  })
         )
         ;


  py::class_<SparseMatrixVariableBlocks<double>, shared_ptr<SparseMatrixVariableBlocks<double>>, BaseMatrix>
    (m, "SparseMatrixVariableBlocks")
    .def(py::init([] (const BaseMatrix & mat)
                  {
                    if (auto ptr = dynamic_cast<const SparseMatrix<double>*> (&mat); ptr)
                      return make_shared<SparseMatrixVariableBlocks<double>> (*ptr);
                    throw Exception("cannot create SparseMatrixVariableBlocks");
                  }))
    ;

  
  py::class_<BaseBlockJacobiPrecond, shared_ptr<BaseBlockJacobiPrecond>, BaseMatrix>
    (m, "BlockSmoother",
     "block Jacobi and block Gauss-Seidel smoothing")
    .def("Smooth", [](BaseBlockJacobiPrecond & self, BaseVector & x, const BaseVector & b, int steps)
         { self.CheckFormats(b, x); self.GSSmooth(x, b, steps); }, py::call_guard<py::gil_scoped_release>(),
         py::arg("x"), py::arg("b"), py::arg("steps")=1,
         "performs steps block-Gauss-Seidel iterations for the linear system A x = b")
    .def("SmoothBack", [](BaseBlockJacobiPrecond & self, BaseVector & x, const BaseVector & b, int steps)
         { self.CheckFormats(b, x); self.GSSmoothBack(x, b, steps); },
         py::arg("x"), py::arg("b"), py::arg("steps")=1, py::call_guard<py::gil_scoped_release>(),
         "performs steps block-Gauss-Seidel iterations for the linear system A x = b in reverse order")
    ;

  py::class_<BaseJacobiPrecond, shared_ptr<BaseJacobiPrecond>, BaseMatrix>
    (m, "Smoother",
     "Jacobi and Gauss-Seidel smoothing")
    .def("Smooth", [&](BaseJacobiPrecond & jac, BaseVector & x, BaseVector & b, int steps)
    { jac.CheckFormats(b, x); jac.GSSmooth (x, b, steps); }, py::call_guard<py::gil_scoped_release>(),
      py::arg("x"), py::arg("b"), py::arg("steps")=1, 
         "performs one step Gauss-Seidel iteration for the linear system A x = b")
    .def("SmoothBack", [](BaseJacobiPrecond & jac, BaseVector & x, const BaseVector & b, int steps)
         { jac.CheckFormats(b, x); jac.GSSmoothBack (x, b, steps); },
         py::arg("x"), py::arg("b"), py::arg("steps")=1,
         py::call_guard<py::gil_scoped_release>(),
         "performs one step Gauss-Seidel iteration for the linear system A x = b in reverse order")
    ;

  py::class_<SymmetricBlockGaussSeidelPrecond, shared_ptr<SymmetricBlockGaussSeidelPrecond>, BaseMatrix>
    (m, "SymmetricBlockGaussSeidelPreconditioner");

  py::class_<BaseMSMPrecond, shared_ptr<BaseMSMPrecond>, BaseMatrix>
    (m, "MSMPrecond", "smoother with forward and backward sweeps")
    .def("Smooth", [](BaseMSMPrecond & self, BaseVector & x, const BaseVector & b, int steps)
         { self.CheckFormats(b, x); self.Smooth(x, b, steps); }, py::call_guard<py::gil_scoped_release>(),
         py::arg("x"), py::arg("b"), py::arg("steps")=1)
    .def("SmoothBack", [](BaseMSMPrecond & self, BaseVector & x, const BaseVector & b, int steps)
         { self.CheckFormats(b, x); self.SmoothBack(x, b, steps); }, py::call_guard<py::gil_scoped_release>(),
         py::arg("x"), py::arg("b"), py::arg("steps")=1)
    ;
  py::class_<DeviceBlockGaussSeidel<double>, shared_ptr<DeviceBlockGaussSeidel<double>>, BaseMSMPrecond>
    (m, "DeviceBlockGaussSeidelD", "block Gauss-Seidel on the gpu, fp64");
  py::class_<DeviceBlockGaussSeidel<float>, shared_ptr<DeviceBlockGaussSeidel<float>>, BaseMSMPrecond>
    (m, "DeviceBlockGaussSeidelF", "block Gauss-Seidel on the gpu, fp32");
  py::class_<SymmetricGaussSeidelPrecond, shared_ptr<SymmetricGaussSeidelPrecond>, BaseMatrix>
    (m, "SymmetricGaussSeidelPreconditioner");
  
  py::class_<SparseFactorization, shared_ptr<SparseFactorization>, BaseMatrix>
    sparse_fact_cls(m, "SparseFactorization");
  sparse_fact_cls
    .def("Smooth", [] (SparseFactorization & self, BaseVector & u, BaseVector & y)
         {
           self.CheckFormats(y, u);
           self.Smooth (u, y /* this is not needed */, y);
         }, py::call_guard<py::gil_scoped_release>(),
         "perform smoothing step (needs non-symmetric storage so symmetric sparse matrix)")
    ;

  {
    struct CreatorClass {
      py::object cls;
      py::kwargs kwargs;
    };
    
    py::class_<CreatorClass> (m, "SparseFactorizationCreator")
      .def("__call__", [](CreatorClass & c, shared_ptr<BaseMatrix> mat, shared_ptr<BitArray> freedofs) {
        return c.cls.attr("Create")(mat, freedofs);
      });
    
    auto creator = py::cpp_function ([](py::object cls, py::kwargs kwargs) {
      return CreatorClass { cls, kwargs };
    });

    
    sparse_fact_cls.attr("Creator") =
      py::reinterpret_borrow<py::object>(PyClassMethod_New(creator.ptr()));
  }

  

  class SparseFactorizationInterfaceTrampoline
      : public SparseFactorizationInterface,
        public py::trampoline_self_life_support {
  public:
    using SparseFactorizationInterface::SparseFactorizationInterface;
    virtual void Analyze() override {
      pybind11::gil_scoped_acquire gil;
      if( const auto overload = pybind11::get_overload(this, "Analyze"); overload) 
        overload();
      else
        SparseFactorizationInterface::Analyze();
    }
    virtual void Factor() override {
      pybind11::gil_scoped_acquire gil;
      if( const auto overload = pybind11::get_overload(this, "Factor"); overload) 
        overload();
      else
        SparseFactorizationInterface::Factor();
    }
    virtual void Solve(const BaseVector &rhs,
                       BaseVector &solution) const override {
      pybind11::gil_scoped_acquire gil;
      if( const auto overload = pybind11::get_overload(this, "Solve"); overload)
        overload(rhs.shared_from_this(), solution.shared_from_this());
      else
        throw Exception("Solve not overloaded in Python");
    }
    virtual void SolveTrans(const BaseVector &rhs,
                            BaseVector &solution) const override {
      pybind11::gil_scoped_acquire gil;
      if( const auto overload = pybind11::get_overload(this, "SolveTrans"); overload)
        overload(rhs.shared_from_this(), solution.shared_from_this());
      else
        SparseFactorizationInterface::SolveTrans(rhs, solution);
    }
    virtual void SolveConjTrans(const BaseVector &rhs,
                                BaseVector &solution) const override {
      pybind11::gil_scoped_acquire gil;
      if( const auto overload = pybind11::get_overload(this, "SolveConjTrans"); overload)
        overload(rhs.shared_from_this(), solution.shared_from_this());
      else
        SparseFactorizationInterface::SolveConjTrans(rhs, solution);
    }

    virtual ~SparseFactorizationInterfaceTrampoline() {}
  };


  py::class_<SparseFactorizationInterface, BaseMatrix, py::smart_holder,
             SparseFactorizationInterfaceTrampoline>(
      m, "SparseFactorizationInterface", py::dynamic_attr())
      .def("GetInnerMatrix", &SparseFactorizationInterface::GetInnerMatrix)
      .def(py::init([](shared_ptr<BaseSparseMatrix> mat,
                       shared_ptr<BitArray> inner = nullptr) {
             return make_shared<SparseFactorizationInterfaceTrampoline>(mat,
                                                                        inner);
           }),
           py::arg("mat"), py::arg("freedofs") = nullptr) //,
      .def("Update", &SparseFactorizationInterface::Update)
      .def("Analyze", &SparseFactorizationInterface::Analyze)
      .def("Factor", &SparseFactorizationInterface::Factor)
      .def_property_readonly("is_symmetric_storage", &SparseFactorizationInterface::IsSymmetricStorage)
      .def_property_readonly("is_symmetric", &SparseFactorizationInterface::IsSymmetric)
      .def_property_readonly("is_spd", &SparseFactorizationInterface::IsSPD)
      .def_property_readonly("is_complex_matrix", &SparseFactorizationInterface::IsComplexMatrix,
                             "complex matrix entries, is_complex is also set for a real matrix on complex vectors")
      ;

  m.def("RegisterInverseType", [](const string &name, py::object creator) {
    // released at interpreter exit, before the static registry dies
    struct Holder { py::object obj; };
    static vector<shared_ptr<Holder>> holders;
    static bool atexit_set = false;
    if (!atexit_set)
      {
        atexit_set = true;
        py::module_::import("atexit").attr("register")
          (py::cpp_function([]() { for (auto & h : holders) h->obj = py::object(); }));
      }
    auto holder = make_shared<Holder>();
    holder->obj = creator;
    holders.push_back(holder);
    BaseMatrix::RegisterInverseCreator(
        name, [holder](shared_ptr<BaseMatrix> mat, shared_ptr<BitArray> freedofs,
                  shared_ptr<const Array<int>> cluster) {
          py::gil_scoped_acquire gil;
          if (!holder->obj)
            throw Exception("inverse type creator is no longer available");
          py::object obj = holder->obj(mat);
          if (!py::isinstance<SparseFactorizationInterface>(obj))
            throw Exception("inverse type creator must return a SparseFactorizationInterface");
          auto sf = py::cast<shared_ptr<SparseFactorizationInterface>>(obj);
          sf->SetSubset(freedofs, cluster);
          sf->Update();
          return sf;
        });
  });

  m.def("IsMatrixSymmetric", IsMatrixSymmetric, py::arg("mat"), py::arg("tol")=0.0, "Check if sparse matrix is symmetric with given tolerance");
  m.def("ExtractTri", ExtractTri, py::arg("mat"), py::arg("lower")=true, "Extract lower or upper triangular part of matrix");

  
  py::class_<BaseSparseCholesky, shared_ptr<BaseSparseCholesky>, SparseFactorization> (m, "SparseCholesky")
    .def_static("Create", [](shared_ptr<BaseSparseMatrix> mat, shared_ptr<BitArray> freedofs) {
      return BaseSparseCholesky::Create(mat, freedofs);
    });

  
  py::class_<SparseCholesky<double>, shared_ptr<SparseCholesky<double>>, SparseFactorization> (m, "SparseCholesky_d")
    .def(NGSPickle<SparseCholesky<double>>());

  py::class_<SparseCholesky<Complex>, shared_ptr<SparseCholesky<Complex>>, SparseFactorization> (m, "SparseCholesky_c")
    .def(NGSPickle<SparseCholesky<Complex>>());

  
  
  py::class_<Projector, shared_ptr<Projector>, BaseMatrix> (m, "Projector")
    .def(py::init<shared_ptr<BitArray>,bool>(),
         py::arg("mask").none(false), py::arg("range"),
         "Linear operator projecting to true/false bits of BitArray mask, depending on argument range")
    .def("Project", [](const Projector & proj, shared_ptr<BaseVector> v)
         {
           PyCheckSize(v->Size(), proj.Mask()->Size(), "vector size");
           proj.Project(*v);
           return v;
         },
         "project vector inline")
    .def("Project", [](const Projector & proj, shared_ptr<MultiVector> mv)
         {
           for (auto i : Range(*mv))
             PyCheckSize((*mv)[i]->Size(), proj.Mask()->Size(), "vector size");
           for (auto i : Range(*mv))
             proj.Project(*(*mv)[i]);
           return mv;
         },
         "project vector inline")
    /*
    .def("CreateSparseMatrix", [](const Projector & proj)
         {
           Array<int> indi(proj.Height()), indj(proj.Width());
           Array<double> vals(proj.Height());
           for (int i : Range(proj.Height()))
             {
               indi[i] = i;
               indj[i] = i;
             }
           auto mask = proj.Mask();
           if (proj.KeepValues())
             {
               vals = false;
               for (int i : Range(proj.Height()))
                 if ( (*mask)[i] ) vals[i] = true;
             }
           else
             {
               vals = false;
               for (int i : Range(proj.Height()))
                 if ( !(*mask)[i] ) vals[i] = true;
             }
           return SparseMatrix<double>::CreateFromCOO (indi, indj, vals, proj.Height(), proj.Height());           
         },
         "create a spasre matrix from projector")
    */
    ;
  
  py::class_<ngla::IdentityMatrix, shared_ptr<ngla::IdentityMatrix>, BaseMatrix> (m, "IdentityMatrix")
    .def(py::init<>())
    .def(py::init([](size_t size, bool is_complex)
                  {
                    PyCheckDim(size, "size");
                    return make_shared<ngla::IdentityMatrix>(size, is_complex);
                  }),
         py::arg("size"), py::arg("complex")=false)
    ;

  py::class_<ngla::DiagonalMatrix<>, shared_ptr<ngla::DiagonalMatrix<>>, BaseMatrix> (m, "DiagonalMatrix")
    .def(py::init([](shared_ptr<BaseVector> vec)
                  {
                    auto dvec = dynamic_pointer_cast<VVector<double>>(vec);
                    if (!dvec) throw py::type_error("DiagonalMatrix: expected a real VVector");
                    return make_shared<DiagonalMatrix<double>> (dvec);
                  }))
    ;

  py::class_<Real2ComplexMatrix<double,Complex>, shared_ptr<Real2ComplexMatrix<double,Complex>>,
             BaseMatrix> (m, "Real2ComplexMatrix")
    .def(py::init<shared_ptr<BaseMatrix>>())
    ;
  
  py::class_<PermutationMatrix, shared_ptr<PermutationMatrix>, BaseMatrix> (m, "PermutationMatrix")
    .def(py::init([](size_t w, std::vector<size_t> ind)
                  {
                    for (auto i : ind)
                      if (i != size_t(-1))   // row without source, stays zero
                        PyCheckIndex(i, w, "index");
                    Array<size_t> inda(ind.size());
                    for (size_t i = 0; i < inda.Size(); i++)
                      inda[i] = ind[i];
                    return make_shared<PermutationMatrix> (w, std::move(inda)); 
                  }),
         py::arg("w"), py::arg("ind"))
    ;
  
  py::class_<Embedding, shared_ptr<Embedding>, BaseMatrix> (m, "Embedding")
    .def(py::init([](size_t height, IntRange range, bool is_complex)
                  {
                    PyCheckRange(range, height);
                    return make_shared<Embedding>(height, range, is_complex);
                  }),
         py::arg("height"), py::arg("range"), py::arg("complex")=false,
         "Linear operator embedding a shorter vector into a longer vector")
    /*
    .def_property_readonly("T", [](shared_ptr<Embedding> m)->shared_ptr<EmbeddingTranspose>
                           { return make_shared<EmbeddingTranspose> (m->Height(), m->GetRange()); }, "Return transpose of matrix")
    */
    /*
    .def("__matmul__", [](shared_ptr<Embedding> ma, shared_ptr<BM> mb)->shared_ptr<BaseMatrix>
         { return make_shared<EmbeddedMatrix> (ma->Height(), ma->GetRange(), mb); }, py::arg("mat"))
    */
    .def("__matmul__", [](shared_ptr<Embedding> ma, shared_ptr<BM> mb)
         { return ComposeOperators(ma, mb); }, py::arg("mat"))
    
    ;
  
  py::class_<EmbeddingTranspose, shared_ptr<EmbeddingTranspose>, BaseMatrix> (m, "EmbeddingTranspose")
    /*
    .def("__rmatmul__", [](shared_ptr<EmbeddingTranspose> ma, shared_ptr<BM> mb)->shared_ptr<BaseMatrix>
         { return make_shared<EmbeddedTransposeMatrix> (ma->Width(), ma->GetRange(), mb); }, py::arg("mat"))
    */
    .def("__rmatmul__", [](shared_ptr<EmbeddingTranspose> ma, shared_ptr<BM> mb)
         { return ComposeOperators(mb, ma); }, py::arg("mat"))
    
    ;
    
  py::class_<KrylovSpaceSolver, shared_ptr<KrylovSpaceSolver>, BaseMatrix> (m, "KrylovSpaceSolver")
    .def("GetSteps", &KrylovSpaceSolver::GetSteps)
    .def_property("tol", &KrylovSpaceSolver::GetPrecision, &KrylovSpaceSolver::SetPrecision)
    .def_property("maxsteps", &KrylovSpaceSolver::GetMaxSteps, &KrylovSpaceSolver::SetMaxSteps)
    .def("SetAbsolutePrecision", &KrylovSpaceSolver::SetAbsolutePrecision)
    ;

  m.def("CGSolver", [](shared_ptr<BaseMatrix> mat, OptPtr<BaseMatrix> pre,
                       bool iscomplex, bool printrates,
                       double precision, int maxsteps, bool conjugate, optional<int> maxiter)
        {
          shared_ptr<KrylovSpaceSolver> solver;
          if(mat->IsComplex()) iscomplex = true;
          if (maxiter) maxsteps = *maxiter;
          
          if (iscomplex)
            {
              if(conjugate)
                solver = make_shared<CGSolver<ComplexConjugate>>(mat, pre);
              else
                solver = make_shared<CGSolver<Complex>> (mat, pre);
            }
          else
            solver = make_shared<CGSolver<double>> (mat, pre);
          solver->SetPrecision(precision);
          solver->SetMaxSteps(maxsteps);
          solver->SetPrintRates (printrates);
          return solver;
        },
        py::arg("mat"), py::arg("pre"), py::arg("complex") = false, py::arg("printrates")=true,
        py::arg("precision")=1e-8, py::arg("maxsteps")=200, py::arg("conjugate")=false, py::arg("maxiter")=nullopt,
        docu_string(R"raw_string(
A CG Solver.

Parameters:

mat : ngsolve.la.BaseMatrix
  input matrix 

pre : ngsolve.la.BaseMatrix
  input preconditioner matrix

complex : bool
  input complex, if not set it is deduced from matrix type

printrates : bool
  input printrates

precision : float
  input requested precision. CGSolver stops if precision is reached.

maxsteps : int
  input maximal steps. CGSolver stops after this steps.

)raw_string"))
    ;

  m.def("GMRESSolver", [](shared_ptr<BaseMatrix> mat, OptPtr<BaseMatrix> pre,
                          bool printrates, 
                          double precision, int maxsteps)
        {
          shared_ptr<KrylovSpaceSolver> solver;
          if (!mat->IsComplex())
            solver = make_shared<GMRESSolver<double>> (mat, pre);
          else
            solver = make_shared<GMRESSolver<Complex>> (mat, pre);                                            
          solver->SetPrecision(precision);
          solver->SetMaxSteps(maxsteps);
          solver->SetPrintRates (printrates);
          return shared_ptr<KrylovSpaceSolver>(solver);
        },
        py::arg("mat"), py::arg("pre"), py::arg("printrates")=true,
        py::arg("precision")=1e-8, py::arg("maxsteps")=200, docu_string(R"raw_string(
A General Minimal Residuum (GMRES) Solver.

Parameters:

mat : ngsolve.la.BaseMatrix
  input matrix 

pre : ngsolve.la.BaseMatrix
  input preconditioner matrix

printrates : bool
  input printrates

precision : float
  input requested precision. GMRESSolver stops if precision is reached.

maxsteps : int
  input maximal steps. GMRESSolver stops after this steps.

)raw_string"))
    ;

  m.def("EigenValues_Preconditioner", [](const BaseMatrix & mat, const BaseMatrix & pre, double tol) {
      EigenSystem eigen(mat, pre);
      eigen.SetPrecision(tol);
      eigen.Calc();
      Vector<double> ev(eigen.NumEigenValues());
      for (size_t i = 0; i < ev.Size(); i++)
        ev[i] = eigen.EigenValue(i+1);
      return ev;
    },
    py::arg("mat"), py::arg("pre"), py::arg("tol")=1e-10,
    "Calculate eigenvalues of pre * mat, where pre and mat are positive definite matrices.\n"
    "The typical usecase of this function is to calculate the condition number of a preconditioner."
    "It uses the Lanczos algorithm and bisection for the tridiagonal matrix"
    );
  
  py::class_<QMRSolver<double>, shared_ptr<QMRSolver<double>>, BaseMatrix> (m, "QMRSolverD")
    ;
  py::class_<QMRSolver<Complex>, shared_ptr<QMRSolver<Complex>>, BaseMatrix> (m, "QMRSolverC")
    ;

  m.def("QMRSolver", [](shared_ptr<BaseMatrix> mat, OptPtr<BaseMatrix> pre,
                        bool printrates, 
                        double precision, int maxsteps)
        {
          shared_ptr<KrylovSpaceSolver> solver;
          if (!mat->IsComplex())
            solver = make_shared<QMRSolver<double>> (mat, pre);
          else
            solver = make_shared<QMRSolver<Complex>> (mat, pre);                                            
          solver->SetPrecision(precision);
          solver->SetMaxSteps(maxsteps);
          solver->SetPrintRates (printrates);
          return solver;
        },
        py::arg("mat"), py::arg("pre"), py::arg("printrates")=true,
        py::arg("precision")=1e-8, py::arg("maxsteps")=200, docu_string(R"raw_string(
A Quasi Minimal Residuum (QMR) Solver.

Parameters:

mat : ngsolve.la.BaseMatrix
  input matrix 

pre : ngsolve.la.BaseMatrix
  input preconditioner matrix

printrates : bool
  input printrates

precision : float
  input requested precision. QMRSolver stops if precision is reached.

maxsteps : int
  input maximal steps. QMRSolver stops after this steps.

)raw_string"))
    ;
  
  m.def("ArnoldiSolver", [](shared_ptr<BaseMatrix> mata, shared_ptr<BaseMatrix> matm,
                            shared_ptr<BitArray> freedofs,
                            py::list vecs, Complex shift,
                            optional<string> inverse)
        {
          if (py::len(vecs) > mata->Height())
            throw Exception ("number of eigenvectors to compute "+ToString(py::len(vecs))
                             + " is greater than matrix dimension "
                             + ToString(mata->Height()));
          int nev = py::len(vecs);
          py::gil_scoped_release release_gil;
          if (mata->IsComplex())
            {
              Arnoldi<Complex> arnoldi (mata, matm, freedofs);
              arnoldi.SetShift (shift);
              arnoldi.SetInverseType (inverse);
              Array<shared_ptr<BaseVector>> evecs(nev);
                                                  
              Array<Complex> lam(nev);
              arnoldi.Calc (2*nev+1, lam, nev, evecs, 0);

              {
                py::gil_scoped_acquire acq;
                for (int i = 0; i < nev; i++)
                  vecs[i].cast<BaseVector&>() = *evecs[i];
              }
              
              Vector<Complex> vlam(nev);
              for (int i = 0; i < nev; i++)
                vlam(i) = lam[i];
              return vlam;
            }
          else
            {
              Arnoldi<double> arnoldi (mata, matm, freedofs);
              if (shift.imag())
                throw Exception("Only real shifts allowed for real arnoldi");
              arnoldi.SetShift (shift.real());
              arnoldi.SetInverseType (inverse);
              
              Array<shared_ptr<BaseVector>> evecs(nev);
              
              Array<Complex> lam(nev);
              arnoldi.Calc (2*nev+1, lam, nev, evecs, 0);

              {
                py::gil_scoped_acquire acq;
                for (int i = 0; i < nev; i++)
                  vecs[i].cast<BaseVector&>() = *evecs[i];
              }
              
              Vector<Complex> vlam(nev);
              for (int i = 0; i < nev; i++)
                vlam(i) = lam[i];
              return vlam;
            }
        },
        py::arg("mata"), py::arg("matm"), py::arg("freedofs"), py::arg("vecs"), py::arg("shift")=DummyArgument(), py::arg("inverse")=nullopt,
        docu_string(R"raw_string(
Shift-and-invert Arnoldi eigenvalue solver

Solves the generalized linear EVP A*u = M*lam*u using an Arnoldi iteration for the 
shifted EVP (A-shift*M)^(-1)*M*u = lam*u with a Krylow space of dimension 2*len(vecs)+1.
len(vecs) eigenpairs with the closest eigenvalues to the shift are returned.

Parameters:

mata : ngsolve.la.BaseMatrix
  matrix A

matm : ngsolve.la.BaseMatrix
  matrix M

freedofs : nsolve.ngstd.BitArray
  correct degrees of freedom

vecs : list
  list of BaseVectors for writing eigenvectors

shift : object
  complex or real shift
)raw_string"));
  
  

  m.def("DoArchive" , [](shared_ptr<Archive> & arch, BaseMatrix & mat)
                                         { cout << "output basematrix" << endl;
                                           mat.DoArchive(*arch); return arch; });

  m.def("_GetMKLFunctions", []() -> py::object {
#ifdef USE_MKL
    py::dict funcs;
    funcs["pardiso"] = reinterpret_cast<size_t>(&pardiso);
    funcs["mkl_free_buffers"] = reinterpret_cast<size_t>(&MKL_Free_Buffers);
    funcs["mkl_set_num_threads_local"] = reinterpret_cast<size_t>(&MKL_Set_Num_Threads_Local);
    funcs["int_size"] = sizeof(MKL_INT);
    return funcs;
#else // USE_MKL
    return py::none();
#endif // USE_MKL
  }, "Addresses of the MKL functions linked into NGSolve (None without USE_MKL), used by ngsolve.solvers.mkl_pardiso");

  m.def("GetAvailableSolvers", []() {
    py::set solvers;
#ifdef USE_MUMPS
    solvers.add("mumps");
#endif // USE_MUMPS
#ifdef USE_UMFPACK
    solvers.add("umfpack");
#endif // USE_UMFPACK
    solvers.add("sparsecholesky");
    for(auto i : Range(BaseMatrix::invcreators.Size())){
        solvers.add(BaseMatrix::invcreators.GetName(i));
    }
    return py::list(solvers);
  });
}


#endif // NGS_PYTHON
