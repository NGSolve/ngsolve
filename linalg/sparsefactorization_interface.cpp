#include "sparsefactorization_interface.hpp"
#include <la.hpp>
#include <pybind11/pytypes.h>

namespace ngla {


bool IsMatrixSymmetric(shared_ptr<const BaseSparseMatrix> mat, double tol)
{
    static Timer timer("IsMatrixSymmetric");
    RegionTimer rt(timer);
    if(mat->Height() != mat->Width())
        return false;

    auto p_real = dynamic_pointer_cast<const SparseMatrix<double>>(mat);
    auto p_complex = dynamic_pointer_cast<const SparseMatrix<Complex>>(mat);

    if(!p_real && !p_complex)
        return false;

    auto is_close = [tol](auto a, auto b) {
        auto diff = std::abs(a-b);
        return diff <= tol * std::max(1.0, std::max(std::abs(a), std::abs(b)));
    };

    // Symmetric storage represents the other triangle implicitly.
    if(dynamic_cast<const SparseMatrixSymmetric<double>*>(mat.get()) ||
       dynamic_cast<const SparseMatrixSymmetric<Complex>*>(mat.get()))
        return true;

    auto first = mat->GetFirstArray();
    auto cols = mat->GetColIndices();

    for(auto irow : Range(mat->Height()))
    {
        for(auto i : Range(first[irow], first[irow+1]))
        {
            auto icol = cols[i];
            if(icol == irow)
                continue;
            // Const sparse access returns zero for a missing transpose entry.
            if(p_complex && !is_close(p_complex->GetValues()[i], (*p_complex)(icol, irow)))
                return false;
            if(p_real && !is_close(p_real->GetValues()[i], (*p_real)(icol, irow)))
                return false;
        }
    }
    return true;
}


shared_ptr<BaseSparseMatrix> ExtractTri(shared_ptr<const BaseSparseMatrix> mat, bool lower)
{
    static Timer timer("ExtractTri");
    RegionTimer rt(timer);
    auto p_mat = dynamic_pointer_cast<const MatrixGraph>(mat);
    auto p_real = dynamic_pointer_cast<const SparseMatrix<double>>(mat);
    auto p_complex = dynamic_pointer_cast<const SparseMatrix<Complex>>(mat);

    if(!p_real && !p_complex)
        throw Exception("ExtractTri: matrix not derived from SparseMatrix");

    Array<int> rowi, coli;
    Array<double> vals_real;
    Array<Complex> vals_complex;

    auto first = mat->GetFirstArray();
    auto cols = mat->GetColIndices();

    for(auto irow : Range(mat->Height()))
    {
        for(auto i : Range(first[irow], first[irow+1]))
        {
            auto icol = cols[i];
            if(lower ? icol > irow : icol < irow)
                continue;

            rowi.Append(irow);
            coli.Append(icol);
            if(p_complex)
                vals_complex.Append(p_complex->GetValues()[i]);
            else
                vals_real.Append(p_real->GetValues()[i]);
        }
    }

    if(p_complex)
        return SparseMatrix<Complex>::CreateFromCOO(rowi, coli, vals_complex, mat->Height(), mat->Width());
    else
        return SparseMatrix<double>::CreateFromCOO(rowi, coli, vals_real, mat->Height(), mat->Width());
}

SparseFactorizationInterface::SparseFactorizationInterface(
    shared_ptr<const BaseMatrix> m, shared_ptr<BitArray> inner_dofs,
    shared_ptr<const Array<int>> cluster)
    : SparseFactorization(dynamic_pointer_cast<const BaseSparseMatrix>(m),
                          inner_dofs, cluster)
{
  width = m->Width();
  height = m->Height();
  row_format = m->ColFormat();
  col_format = m->RowFormat();

  is_complex = m->AsVector().IsComplex();
  complex_vectors = m->IsComplex() && !is_complex;
  map_inner_dofs.Init(inner, cluster, height);
}

void SparseFactorizationInterface::SetSubset(shared_ptr<BitArray> inner, shared_ptr<const Array<int>> cluster) {
    SparseFactorization::SetSubset(inner, cluster);
    map_inner_dofs.Init(inner, cluster, height);
}

void SparseFactorizationInterface::Update() {
  auto m = LockedMatrix();

  shared_ptr<const MatrixGraph> p_mat = nullptr;

  auto [entry_h, entry_w] = m->EntrySizes();
  if (entry_h != entry_w)
    throw Exception("SparseFactorizationInterface: non-square matrix entries");

  if (entry_h > 1) {
    // blocked matrix - always copied out into scalar storage
    if (map_inner_dofs.bs != entry_h)
      map_inner_dofs.Init(inner, cluster, m->Height(), entry_h);

    shared_ptr<const BaseSparseMatrix> scalar_mat;
    Switch<MAX_SYS_DIM>(entry_h - 1, [&](auto HM) {
      constexpr int N = HM + 1;
      if constexpr (N > 1) {
        auto cached = dynamic_pointer_cast<SparseMatrix<double>>(
            const_pointer_cast<BaseSparseMatrix>(inner_mat));
        auto cached_c = dynamic_pointer_cast<SparseMatrix<Complex>>(
            const_pointer_cast<BaseSparseMatrix>(inner_mat));
        if (auto A = dynamic_pointer_cast<const SparseMatrix<Mat<N, N, double>>>(m))
          scalar_mat = map_inner_dofs.ProjectMatrixBlocked<N, double>(A, cached);
        else if (auto AC = dynamic_pointer_cast<const SparseMatrix<Mat<N, N, Complex>>>(m))
          scalar_mat = map_inner_dofs.ProjectMatrixBlocked<N, Complex>(AC, cached_c);
      }
    });

    if (!scalar_mat)
      throw Exception("SparseFactorizationInterface: cannot expand matrix with entry size " +
                      ToString(entry_h));

    inner_mat = scalar_mat;
    is_symmetric_storage = false;
    if (is_symmetric.IsMaybeFalse())
      is_symmetric = IsMatrixSymmetric(inner_mat);
    p_mat = dynamic_pointer_cast<const MatrixGraph>(scalar_mat);
  }
  else if (is_complex) {
    shared_ptr<const SparseMatrix<Complex>> p_sparse_mat =
        dynamic_pointer_cast<const SparseMatrix<Complex>>(m);

    if (p_sparse_mat == nullptr) {
      throw Exception(
          "SparseFactorizationInterface: Input matrix not derived from "
          "SparseMatrix<Complex>");
    }

    if (dynamic_cast<const SparseMatrixSymmetric<Complex> *>(m.get())) {
      is_symmetric_storage = true;
      is_symmetric = true;
    }

    if (map_inner_dofs) {
      auto cached = dynamic_pointer_cast<SparseMatrix<Complex>>(
          const_pointer_cast<BaseSparseMatrix>(inner_mat));
      p_sparse_mat = map_inner_dofs.ProjectMatrix(p_sparse_mat, cached);
    }

    inner_mat = p_sparse_mat;
    p_mat = dynamic_pointer_cast<const MatrixGraph>(p_sparse_mat);
  } else {
    shared_ptr<const SparseMatrix<double>> p_sparse_mat =
        dynamic_pointer_cast<const SparseMatrix<double>>(m);

    if (p_sparse_mat == nullptr) {
      throw Exception(
          "SparseFactorizationInterface: Input matrix not derived from "
          "ScparseMatrixTM<double>");
    }

    if (dynamic_cast<const SparseMatrixSymmetric<double> *>(m.get())) {
      is_symmetric_storage = true;
      is_symmetric = true;
    }

    if (map_inner_dofs) {
      auto cached = dynamic_pointer_cast<SparseMatrix<double>>(
          const_pointer_cast<BaseSparseMatrix>(inner_mat));
      p_sparse_mat = map_inner_dofs.ProjectMatrix(p_sparse_mat, cached);
    }

    inner_mat = p_sparse_mat;

    if(is_symmetric.IsMaybeFalse())
        is_symmetric = IsMatrixSymmetric(inner_mat);

    p_mat = dynamic_pointer_cast<const MatrixGraph>(p_sparse_mat);
  }

  auto &mat = *p_mat;

  inner_height = mat.Height();
  inner_width = mat.Width();

  // not from inner_mat, a real matrix may have complex vectors
  if (is_complex) {
    inner_rhs = make_shared<VVector<Complex>>(inner_height);
    inner_solution = make_shared<VVector<Complex>>(inner_width);
  } else {
    inner_rhs = make_shared<VVector<double>>(inner_height);
    inner_solution = make_shared<VVector<double>>(inner_width);
  }

  if (inner_height == 0)  // all dofs eliminated, nothing to factor
    return;

  if (!is_analyzed) {
    Analyze();
    is_analyzed = true;
  }
  Factor();
}

void SparseFactorizationInterface::CheckReady(const BaseVector &x,
                                              const BaseVector &y) const {
  if (!inner_rhs || !inner_solution)
    throw Exception(GetName(*this) + ": factorization not computed, call Update() first");
  if (!is_complex && !complex_vectors && (x.IsComplex() || y.IsComplex()))
    throw Exception(GetName(*this) + ": real factorization applied to complex vectors");
}

void SparseFactorizationInterface::ApplyReal(bool trans, double s,
                                             FlatVector<double> x,
                                             FlatVector<double> y) const {
  if (map_inner_dofs)
    map_inner_dofs.Project(inner_rhs->FV<double>(), x);
  else
    inner_rhs->FV<double>() = x;

  if (trans && !is_symmetric.IsTrue())
    SolveTrans(*inner_rhs, *inner_solution);
  else
    Solve(*inner_rhs, *inner_solution);

  if (map_inner_dofs)
    map_inner_dofs.EmbedAdd(y, inner_solution->FV<double>(), s);
  else
    y += s * inner_solution->FV<double>();
}

void SparseFactorizationInterface::ApplyComplexVector(bool trans, Complex s,
                                              const BaseVector &x,
                                              BaseVector &y) const {
  auto fx = x.FV<Complex>();
  auto fy = y.FV<Complex>();
  Vector<double> part(fx.Size()), res(fy.Size());
  for (int k : Range(2)) {
    for (size_t i : Range(fx))
      part[i] = k == 0 ? fx[i].real() : fx[i].imag();
    res = 0.0;
    ApplyReal(trans, 1.0, part, res);
    Complex sk = k == 0 ? s : Complex(0, 1) * s;
    for (size_t i : Range(fy))
      fy[i] += sk * res[i];
  }
}

void SparseFactorizationInterface::MultAdd(double s, const BaseVector &x,
                                           BaseVector &y) const {
  CheckReady(x, y);
  if (inner_height == 0)
    return;
  if (is_complex)
    return MultAdd(Complex(s), x, y);
  if (x.IsComplex())
    return ApplyComplexVector(false, s, x, y);
  ApplyReal(false, s, x.FV<double>(), y.FV<double>());
}

void SparseFactorizationInterface::MultAdd(Complex s, const BaseVector &x,
                                           BaseVector &y) const {
  CheckReady(x, y);
  if (inner_height == 0)
    return;
  if (!is_complex) {
    if (x.IsComplex())
      return ApplyComplexVector(false, s, x, y);
    if (s.imag() != 0)
      throw Exception(GetName(*this) + ": complex factor for real vectors");
    return ApplyReal(false, s.real(), x.FV<double>(), y.FV<double>());
  }
  if (map_inner_dofs)
    map_inner_dofs.Project(inner_rhs->FV<Complex>(), x.FV<Complex>());
  else
    inner_rhs->FV<Complex>() = x.FV<Complex>();

  Solve(*inner_rhs, *inner_solution);

  if (map_inner_dofs)
    map_inner_dofs.EmbedAdd(y.FV<Complex>(), inner_solution->FV<Complex>(), s);
  else
    y.FV<Complex>() += s * inner_solution->FV<Complex>();
}

void SparseFactorizationInterface::MultTransAdd(double s, const BaseVector &x,
                                                BaseVector &y) const {
  CheckReady(x, y);
  if (inner_height == 0)
    return;
  if (is_complex)
    return MultTransAdd(Complex(s), x, y);
  if (x.IsComplex())
    return ApplyComplexVector(true, s, x, y);
  ApplyReal(true, s, x.FV<double>(), y.FV<double>());
}

void SparseFactorizationInterface::MultTransAdd(Complex s, const BaseVector &x,
                                                BaseVector &y) const {
  CheckReady(x, y);
  if (inner_height == 0)
    return;
  if (!is_complex) {
    if (x.IsComplex())
      return ApplyComplexVector(true, s, x, y);
    if (s.imag() != 0)
      throw Exception(GetName(*this) + ": complex factor for real vectors");
    return ApplyReal(true, s.real(), x.FV<double>(), y.FV<double>());
  }
  if (is_symmetric.IsTrue())
    return MultAdd(s, x, y);

  if (map_inner_dofs)
    map_inner_dofs.Project(inner_rhs->FV<Complex>(), x.FV<Complex>());
  else
    inner_rhs->FV<Complex>() = x.FV<Complex>();

  SolveTrans(*inner_rhs, *inner_solution);

  if (map_inner_dofs)
    map_inner_dofs.EmbedAdd(y.FV<Complex>(), inner_solution->FV<Complex>(), s);
  else
    y.FV<Complex>() += s * inner_solution->FV<Complex>();
}

void SparseFactorizationInterface::MultConjTransAdd(Complex s,
                                                    const BaseVector &x,
                                                    BaseVector &y) const {
  CheckReady(x, y);
  if (inner_height == 0)
    return;
  if (!is_complex)
    return MultTransAdd(s, x, y);

  if (map_inner_dofs)
    map_inner_dofs.Project(inner_rhs->FV<Complex>(), x.FV<Complex>());
  else
    inner_rhs->FV<Complex>() = x.FV<Complex>();

  SolveConjTrans(*inner_rhs, *inner_solution);

  if (map_inner_dofs)
    map_inner_dofs.EmbedAdd(y.FV<Complex>(), inner_solution->FV<Complex>(), s);
  else
    y.FV<Complex>() += s * inner_solution->FV<Complex>();
}

void SparseFactorizationInterface::SolveTrans(const BaseVector &rhs,
                                              BaseVector &solution) const {
  if (is_symmetric.IsTrue()) {
    Solve(rhs, solution);
    return;
  }
  throw Exception(
      string("SparseFactorizationInterface: transposed solve (SolveTrans) not "
             "implemented for (maybe) non-symmetric direct solver, type=") +
      typeid(*this).name());
}

void SparseFactorizationInterface::SolveConjTrans(const BaseVector &rhs,
                                                  BaseVector &solution) const {
  if (!is_complex) {
    SolveTrans(rhs, solution);
    return;
  }

  auto tmp = rhs.CreateVector();
  tmp.FV<Complex>() = Conj(rhs.FV<Complex>());
  SolveTrans(*tmp, solution);
  solution.FV<Complex>() = Conj(solution.FV<Complex>());
}

} // namespace ngla
