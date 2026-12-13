/*********************************************************************/
/* File:   diffop.cpp                                                */
/* Author: Start                                                     */
/* Date:   24. Nov. 2009                                             */
/*********************************************************************/


 
#include "diffop_impl.hpp"
#include "coefficient.hpp"
#include <core/register_archive.hpp>



namespace ngfem
{

  string DifferentialOperator :: Name() const
  { return Demangle(typeid(*this).name()); }  

  void DifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    throw Exception (string("Error: DifferentialOperator::CalcMatrix called for base class, type = ")
                     + typeid(*this).name());
  }

  void DifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<Complex,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    throw Exception (string("Error: DifferentialOperator::CalcMatrix<Complex> called for base class, type = ")
                     + typeid(*this).name());
  }

  void DifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const BaseMappedIntegrationRule & mir,
              BareSliceMatrix<double,ColMajor> mat,   
              LocalHeap & lh) const
  {
    int dim = Dim(); 
    for (int i = 0; i < mir.Size(); i++)
      CalcMatrix (fel, mir[i], mat.Rows(i*dim, (i+1)*dim), lh);
  }

  void DifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const BaseMappedIntegrationRule & mir,
              BareSliceMatrix<Complex,ColMajor> mat,   
              LocalHeap & lh) const
  {
    int dim = Dim(); 
    for (int i = 0; i < mir.Size(); i++)
      CalcMatrix (fel, mir[i], mat.Rows(i*dim, (i+1)*dim), lh);
  }
  
  void DifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<double>> mat) const
  {
    throw ExceptionNOSIMD(string("Error: DifferentialOperator::CalcMatrix does not support SIMD, type = ")
                          + typeid(*this).name());
    
  }
  
  void DifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<Complex>> mat) const
  {
    throw ExceptionNOSIMD(string("Error: DifferentialOperator::CalcMatrix does not support SIMD<Complex>, type = ")
                          + typeid(*this).name());
    
  }


  void DifferentialOperator ::
  CalcMatrixVS (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              SliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    if (!vsembedding)
      {
        CalcMatrix (fel, mip, mat, lh);
        return;
      }
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> full(Dim(), fel.GetNDof(), lh);
    CalcMatrix (fel, mip, full, lh);
    mat = vsembedding_pinv * full;
  }

  void DifferentialOperator :: SetVectorSpaceEmbedding (Matrix<> emb)
  {
    vsembedding = emb;
    vsdim = emb.Width();
    Matrix<> ete = Trans(emb) * emb;
    CalcInverse (ete);
    vsembedding_pinv = ete * Trans(emb);
  }

  void DifferentialOperator ::
  CalcMatrixVS (const FiniteElement & fel,
                const SIMD_BaseMappedIntegrationRule & mir,
                BareSliceMatrix<SIMD<double>> mat) const
  {
    if (!vsembedding)
      {
        CalcMatrix (fel, mir, mat);
        return;
      }
    size_t nd = fel.GetNDof(), np = mir.Size();
    MatrixMem<512, SIMD<double>> full(nd*Dim(), np);
    CalcMatrix (fel, mir, full);
    for (size_t i = 0; i < nd; i++)
      for (int v = 0; v < vsdim; v++)
        {
          auto row = mat.Row(i*vsdim+v).Range(np);
          row = SIMD<double>(0.0);
          for (int k = 0; k < dim; k++)
            if (double c = vsembedding_pinv(v,k); c != 0)
              row += c * full.Row(i*dim+k);
        }
  }


  
  void DifferentialOperator ::
  CalcLinearizedMatrix (const FiniteElement & fel,
                        const BaseMappedIntegrationRule & mir,
                        BareSliceVector<double> x,
                        SliceMatrix<double,ColMajor> mat,   
                        LocalHeap & lh) const
  {
    CalcMatrix (fel, mir, mat, lh);
  }

  void DifferentialOperator ::
  CalcLinearizedMatrix (const FiniteElement & fel,
                        const SIMD_BaseMappedIntegrationRule & mir,
                        BareSliceVector<double> x,
                        BareSliceMatrix<SIMD<double>> mat) const
  {
    if (IsNonlinear())
      throw ExceptionNOSIMD(string("CalcLinearizedMatrix(SIMD) not overloaded, type = ") + typeid(*this).name());
    CalcMatrix (fel, mir, mat);
  }

  void DifferentialOperator ::
  AddLinearizedTrans (const FiniteElement & fel,
                      const SIMD_BaseMappedIntegrationRule & mir,
                      BareSliceVector<double> elveclin,
                      BareSliceMatrix<SIMD<double>> flux,
                      BareSliceVector<double> x,
                      LocalHeap & lh) const
  {
    if (!IsNonlinear())
      {
        AddTrans (fel, mir, flux, x);
        return;
      }

    HeapReset hr(lh);
    size_t ndof = fel.GetNDof();
    int dim = Dim();
    FlatMatrix<SIMD<double>> bmat(ndof*dim, mir.Size(), lh);
    CalcLinearizedMatrix (fel, mir, elveclin, bmat);
    for (size_t i = 0; i < ndof; i++)
      {
        SIMD<double> sum = 0.0;
        for (int k = 0; k < dim; k++)
          for (size_t j = 0; j < mir.Size(); j++)
            sum += bmat(i*dim+k, j) * flux(k, j);
        x(i) += HSum(sum);
      }
  }

  void DifferentialOperator ::
  CalcHessianAdd (const FiniteElement & fel,
                  const SIMD_BaseMappedIntegrationRule & mir,
                  BareSliceMatrix<SIMD<double>> wprime,
                  BareSliceVector<> elvecu,
                  SliceMatrix<> hessian,   
                  LocalHeap & lh) const
  {
    if (IsNonlinear())
      throw ExceptionNOSIMD(string("CalcHessianAdd(SIMD) not overloaded, type = ") + typeid(*this).name());
  }
  
  void DifferentialOperator ::
  Apply (const FiniteElement & fel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<double> x, 
         FlatVector<double> flux,
         LocalHeap & lh) const
  {
#ifndef FASTCOMPILE    
    static int cnt = 0;
    if (cnt < 3)
      {
        cnt++;
        cout << "called base class apply, type = " << typeid(*this).name() << endl;
      }
#endif
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> mat(VSDim(), fel.GetNDof(), lh);
    if (auto vsemb = GetVSEmbedding(); vsemb)
      {
        CalcMatrixVS (fel, mip, mat, lh);
        FlatVector<double> flux1(VSDim(), lh);
        flux1 = mat * x;
        flux = *vsemb * flux1;
      }
    else
      {
        CalcMatrix (fel, mip, mat, lh);        
        flux = mat * x;
      }
  }

  void DifferentialOperator ::
  Apply (const FiniteElement & fel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<float> x, 
         FlatVector<float> flux,
         LocalHeap & lh) const
  {
    HeapReset hr(lh);
    FlatVector<double> dx(fel.GetNDof(), lh);
    FlatVector<double> dflux(flux.Size(), lh);
    dx = x;
    Apply (fel, mip, dx, dflux, lh);
    flux = dflux;
  }

  
  void DifferentialOperator ::
  Apply (const FiniteElement & fel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<Complex> x, 
         FlatVector<Complex> flux,
         LocalHeap & lh) const
  {
#ifndef FASTCOMPILE
    static int cnt = 0;
    if (cnt < 3)
      {
        cnt++;
        cout << "called base class apply, complex, type = " << typeid(*this).name() << endl;
      }
#endif
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> mat(Dim(), fel.GetNDof(), lh);
    CalcMatrix (fel, mip, mat, lh);
    flux = mat * x;
  }
  
  void DifferentialOperator ::
  Apply (const FiniteElement & fel,
         const BaseMappedIntegrationRule & mir,
         BareSliceVector<double> x, 
         BareSliceMatrix<double> flux,
         LocalHeap & lh) const
  {
    for (int i = 0; i < mir.Size(); i++)
      Apply (fel, mir[i], x, flux.Row(i).Range(0,dim), lh);
  }
  
  void DifferentialOperator ::
  Apply (const FiniteElement & fel,
         const BaseMappedIntegrationRule & mir,
         BareSliceVector<Complex> x, 
         BareSliceMatrix<Complex> flux,
         LocalHeap & lh) const
  {
    for (int i = 0; i < mir.Size(); i++)
      Apply (fel, mir[i], x, flux.Row(i).Range(0,dim), lh);
  }

  void DifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const SIMD_BaseMappedIntegrationRule & bmir,
         BareSliceVector<double> x, 
         BareSliceMatrix<SIMD<double>> flux) const
  {
    throw ExceptionNOSIMD (string("DifferentialOperator :: Apply ( ... SIMD ... ) not overloaded for class ")
                           + typeid(*this).name());
  }
  
  void DifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const SIMD_BaseMappedIntegrationRule & bmir,
         BareSliceVector<Complex> x, 
         BareSliceMatrix<SIMD<Complex>> flux) const
  {
    throw ExceptionNOSIMD (string("DifferentialOperator :: Apply ( ... SIMD<Complex> ... ) not overloaded for class ")
                           + typeid(*this).name());
  }
  
  
  void DifferentialOperator ::
  ApplyTrans (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<double> flux,
              BareSliceVector<double> x, 
              LocalHeap & lh) const 
  {
#ifndef FASTCOMPILE
    static int cnt = 0;
    if (cnt < 3)
      {
        cnt++;    
        cout << "called base class apply trans, type = " << typeid(*this).name() << endl;
      }
#endif
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> mat(Dim(), fel.GetNDof(), lh);
    CalcMatrix (fel, mip, mat, lh);
    x.Range(0,fel.GetNDof()) = Trans(mat) * flux;
  }
  
  
  void DifferentialOperator ::
  ApplyTrans (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<Complex> flux,
              BareSliceVector<Complex> x, 
              LocalHeap & lh) const 
  {
#ifndef FASTCOMPILE
    static int cnt = 0;
    if (cnt < 3)
      {
        cnt++;    
        cout << "called base class apply trans complex, type = " << typeid(*this).name() << endl;
      }
#endif
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> mat(Dim(), fel.GetNDof(), lh);
    CalcMatrix (fel, mip, mat, lh);
    x.Range(0,fel.GetNDof()) = Trans(mat) * flux;
  }
  
  
  void DifferentialOperator ::
  ApplyTrans (const FiniteElement & fel,
              const BaseMappedIntegrationRule & mir,
              FlatMatrix<double> flux,
              BareSliceVector<double> x, 
              LocalHeap & lh) const 
  {
    HeapReset hr(lh);
    size_t nd = fel.GetNDof() * BlockDim();
    FlatVector<double> hx(nd, lh);
    x.Range(0,nd) = 0.0;
    for (int i = 0; i < mir.Size(); i++)
      {
        ApplyTrans (fel, mir[i], flux.Row(i), hx, lh);
        x.Range(0,nd) += hx;
      }
  }
  
  void DifferentialOperator ::
  ApplyTrans (const FiniteElement & fel,
              const BaseMappedIntegrationRule & mir,
              FlatMatrix<Complex> flux,
              BareSliceVector<Complex> x, 
              LocalHeap & lh) const 
  {
    HeapReset hr(lh);
    size_t nd = fel.GetNDof() * BlockDim();
    FlatVector<Complex> hx(nd, lh);
    x.Range(0,nd) = 0.0;
    for (int i = 0; i < mir.Size(); i++)
      {
        ApplyTrans (fel, mir[i], flux.Row(i), hx, lh);
        x.Range(0,nd) += hx;
      }
  }

  void DifferentialOperator ::
  AddTrans (const FiniteElement & bfel,
            const SIMD_BaseMappedIntegrationRule & bmir,
            BareSliceMatrix<SIMD<double>> flux,
            BareSliceVector<double> x) const
  {
    throw ExceptionNOSIMD (string("DifferentialOperator :: AddTrans ( ... SIMD ... ) not overloaded for class ") + typeid(*this).name());
  }

  void DifferentialOperator ::
  AddTrans (const FiniteElement & bfel,
            const SIMD_BaseMappedIntegrationRule & bmir,
            BareSliceMatrix<SIMD<Complex>> flux,
            BareSliceVector<Complex> x) const
  {
    throw ExceptionNOSIMD (string("DifferentialOperator :: AddTrans ( ... SIMD<Complex> ... ) not overloaded for class ") + typeid(*this).name());
  }

  int DifferentialOperator :: DimRef() const
  {
    throw Exception (string("DiffOp::DimRef - not overloaded, type = ") + typeid(*this).name() );    
  }
  
  void DifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const IntegrationPoint & ip,
              BareSliceMatrix<double,ColMajor> mat,
              LocalHeap & lh) const
  {
    throw Exception (string("DiffOp::CalcMatrix - Refelement not overloaded, type = ") + typeid(*this).name() );
  }
  
  void DifferentialOperator ::
  CalcTransformationMatrix (const BaseMappedIntegrationPoint & mip,
                            SliceMatrix<double> trans,
                            LocalHeap & lh) const
  {
    throw Exception (string("DiffOp::CalcTransformationMatrix not overloaded, type = ") + typeid(*this).name() );    
  }

  string DifferentialOperator ::
  GenerateTransformationCode (string invar, string outvar, bool trans, bool curved) const
  {
    throw Exception (string("DiffOp::GetTransofmrationCode not overloaded, type = ") + typeid(*this).name() );    
  }

  
  shared_ptr<CoefficientFunction>
  DifferentialOperator :: DiffShape (shared_ptr<CoefficientFunction> proxy,
                                     shared_ptr<CoefficientFunction> dir,
                                     bool Eulerian) const
  {
    throw Exception (string("shape derivative not implemented for DifferentialOperator")+typeid(*this).name());
  }

  

  list<tuple<string,double>> DifferentialOperator ::
  Timing (const FiniteElement & fel, const BaseMappedIntegrationRule & mir) const
  {
    list<tuple<string,double>> timings;
    LocalHeap lh(100000000);
    Matrix<double,ColMajor> bmat(mir.Size()*Dim(), fel.GetNDof());
    Vector<> coefs(fel.GetNDof());
    Matrix<> values(mir.Size(), Dim());
    
    SIMD_IntegrationRule simd_ir(mir.IR());
    auto & simd_mir = mir.GetTransformation()(simd_ir, lh);
    Matrix<SIMD<double>> simd_bmat(Dim()*fel.GetNDof(), simd_mir.Size());
    Matrix<SIMD<double>> simd_values(Dim(), mir.Size());
    
    double time;
    constexpr size_t steps = 1000;

    time = RunTiming([&]() {
        for (size_t i = 0; i < steps; i++)
          this -> CalcMatrix (fel, mir, bmat, lh);
      });
    timings.push_back(make_tuple("CalcBMatrix", time/steps*1e9/(bmat.Height()*bmat.Width())));
    coefs = 1;
    time = RunTiming([&]() {
        for (size_t i = 0; i < steps; i++)
          this -> Apply (fel, mir, coefs, values, lh);
      });
    timings.push_back(make_tuple("Appy", time/steps*1e9/(bmat.Height()*bmat.Width())));
    values = 1;
    time = RunTiming([&]() {
        for (size_t i = 0; i < steps; i++)
          this -> ApplyTrans (fel, mir, values, coefs, lh);
      });
    timings.push_back(make_tuple("AppyTrans", time/steps*1e9/(bmat.Height()*bmat.Width())));
    try
      {
        time = RunTiming([&]() {
            for (size_t i = 0; i < steps; i++)
              this -> CalcMatrix (fel, simd_mir, simd_bmat);
          });
        timings.push_back(make_tuple("SIMD - CalcBMatrix", time/steps*1e9/(bmat.Height()*bmat.Width())));
      }
    catch (const ExceptionNOSIMD& e) { ; }


    coefs = 1;
    try
      {
        time = RunTiming([&]() {
            for (size_t i = 0; i < steps; i++)
              this -> Apply (fel, simd_mir, coefs, simd_values);
          });
        timings.push_back(make_tuple("SIMD - Appy", time/steps*1e9/(bmat.Height()*bmat.Width())));
      }
    catch (const ExceptionNOSIMD& e) { ; }

    simd_values = SIMD<double> (1.0);
    coefs = 0.0;
    try
      {
        time = RunTiming([&]() {
            for (size_t i = 0; i < steps; i++)
              this -> AddTrans (fel, simd_mir, simd_values, coefs);
          });
        timings.push_back(make_tuple("SIMD - AppyTrans", time/steps*1e9/(bmat.Height()*bmat.Width())));
      }
    catch (const ExceptionNOSIMD& e) { ; }



    
    return timings;
  }


  BlockDifferentialOperator :: ~BlockDifferentialOperator ()  { ; }


  void BlockDifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> mat1(diffop->Dim(), fel.GetNDof(), lh);
    diffop->CalcMatrix (fel, mip, mat1, lh);
    mat.AddSize(Dim(), mat1.Width()*dim) = 0;
    
    if (comp == -1)
      for (int i = 0; i < mat1.Height(); i++)
        for (int j = 0; j < mat1.Width(); j++)
          for (int k = 0; k < dim; k++)
            mat(dim*i+k, dim*j+k) = mat1(i,j);
    else
      for (int i = 0; i < mat1.Height(); i++)
        for (int j = 0; j < mat1.Width(); j++)
          mat(dim*i+comp, dim*j+comp) = mat1(i,j);
  }
  
  void BlockDifferentialOperator ::
  CalcMatrix (const FiniteElement & fel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<double>> mat) const
  {
    diffop->CalcMatrix(fel, mir, mat.RowSlice(0, dim*dim));
    
    size_t hdim = dim;   // how many copies
    size_t dim_diffop = diffop->Dim();
    size_t hdim2 = hdim*hdim;
    size_t dim_dim_do = hdim*dim_diffop;
    size_t dim2_dim_do = hdim2*dim_diffop;

    STACK_ARRAY(SIMD<double>, hval, dim_diffop);
    
    size_t nip = mir.Size();
    if (comp == -1) 
      for (size_t i = 0; i < fel.GetNDof(); i++)
        {
          auto mati = mat.Rows(dim2_dim_do*IntRange(i,i+1));
          for (size_t j = 0; j < nip; j++)
            {
              auto col = mati.Col(j);

              for (size_t l = 0; l < dim_diffop; l++)
                hval[l] = col(l*hdim2);
              
              col.Range(0,dim2_dim_do) = 0;
            
              for (size_t l = 0; l < dim_diffop; l++)
                col.Slice(l*hdim, dim_dim_do+1).Range(0,hdim) = hval[l];
            }
        }
    else
      throw ExceptionNOSIMD("BlockDifferentialOperator::CalcMatrix does not support SIMD");
  }
  

  void BlockDifferentialOperator ::
  Apply (const FiniteElement & fel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<double> x, 
         FlatVector<double> flux,
         LocalHeap & lh) const
  {
    HeapReset hr(lh);
    // FlatVector<> hx(fel.GetNDof(), lh);
    FlatVector<> hflux(diffop->Dim(), lh);
    
    if (comp == -1)
      {
        for (int k = 0; k < dim; k++)
          {
            // hx = x.Slice(k, dim);
            diffop->Apply(fel, mip, x.Slice(k,dim), hflux, lh);
            flux.Slice(k,dim) = hflux;
          }
      }
    else
      {
        // hx = x.Slice(comp, dim);
        diffop->Apply(fel, mip, x.Slice(comp,dim), hflux, lh);
        flux.Slice(comp,dim) = hflux;
      }
  }


  void BlockDifferentialOperator ::
  Apply (const FiniteElement & fel,
         const SIMD_BaseMappedIntegrationRule & mir,
         BareSliceVector<double> x, 
         BareSliceMatrix<SIMD<double>> flux) const
  // LocalHeap & lh) const
  {
    if (comp == -1)
      for (int k = 0; k < dim; k++)
        diffop->Apply(fel, mir, x.Slice(k, dim), flux.RowSlice(k,dim));
    else
      diffop->Apply(fel, mir, x.Slice(comp, dim), flux.RowSlice(comp,dim));
  }
  
  
  void BlockDifferentialOperator ::
  ApplyTrans (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<double> flux,
              BareSliceVector<double> x, 
              LocalHeap & lh) const
  {
    HeapReset hr(lh);
    // auto x = bx.Range(0,dim*fel.GetNDof());
    // FlatVector<> hx(fel.GetNDof(), lh);
    FlatVector<> hflux(diffop->Dim(), lh);
    
    if (comp == -1)
      {
        for (int k = 0; k < dim; k++)
          {
            hflux = flux.Slice(k, dim);
            diffop->ApplyTrans(fel, mip, hflux, x.Slice(k,dim), lh);
            // x.Slice(k,dim) = hx;
          }
      }
    else
      {
        x.Range(0,dim*fel.GetNDof()) = 0.0;
        hflux = flux.Slice(comp, dim);
        diffop->ApplyTrans(fel, mip, hflux, x.Slice(comp,dim), lh);
        // x.Slice(comp,dim) = hx;
      }
  }

  void BlockDifferentialOperator ::
  ApplyTrans (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<Complex> flux,
              BareSliceVector<Complex> x, 
              LocalHeap & lh) const
  {
    HeapReset hr(lh);
    // auto x = bx;
    // FlatVector<Complex> hx(fel.GetNDof(), lh);
    FlatVector<Complex> hflux(diffop->Dim(), lh);
    
    if (comp == -1)
      {
        for (int k = 0; k < dim; k++)
          {
            hflux = flux.Slice(k, dim);
            diffop->ApplyTrans(fel, mip, hflux, x.Slice(k,dim), lh);
            // x.Slice(k,dim) = hx;
          }
      }
    else
      {
        hflux = flux.Slice(comp, dim);
        x.Range(0,dim*fel.GetNDof()) = 0.0;
        diffop->ApplyTrans(fel, mip, hflux, x.Slice(comp,dim), lh);
        // x.Slice(comp,dim) = hx;
      }
  }

  void BlockDifferentialOperator ::
  ApplyTrans (const FiniteElement & fel,
	      const BaseMappedIntegrationRule & mir,
	      FlatMatrix<double> flux,
	      BareSliceVector<double> x, 
	      LocalHeap & lh) const
  {
    HeapReset hr(lh);
    FlatMatrix<double> hflux(flux.Height(), diffop->Dim(), lh);
    for (auto k : (comp == -1) ? Range(0, dim) : Range(comp, comp+1)) {
      for (auto l : Range(diffop->Dim()))
	{ hflux.Col(l) = flux.Col(dim * l + k); }
      diffop->ApplyTrans(fel, mir, hflux, x.Slice(k,dim), lh);
    }
  }

  void BlockDifferentialOperator ::
  ApplyTrans (const FiniteElement & fel,
	      const BaseMappedIntegrationRule & mir,
	      FlatMatrix<Complex> flux,
	      BareSliceVector<Complex> x, 
	      LocalHeap & lh) const
  {
    HeapReset hr(lh);
    FlatMatrix<Complex> hflux(flux.Height(), diffop->Dim(), lh);
    for (auto k : (comp == -1) ? Range(0, dim) : Range(comp, comp+1)) {
      for (auto l : Range(diffop->Dim()))
	{ hflux.Col(l) = flux.Col(dim * l + k); }
      diffop->ApplyTrans(fel, mir, hflux, x.Slice(k,dim), lh);
    }
  }

  void BlockDifferentialOperator ::
  AddTrans (const FiniteElement & fel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<double>> flux,
            BareSliceVector<double> x) const
  {
    if (comp == -1)
      for (size_t k = 0; k < dim; k++)
        diffop->AddTrans(fel, mir, flux.RowSlice(k,dim), x.Slice(k,dim));
    else
      diffop->AddTrans(fel, mir, flux.RowSlice(comp,dim), x.Slice(comp,dim));
  }

  void BlockDifferentialOperator ::
  AddTrans (const FiniteElement & fel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<Complex>> flux,
            BareSliceVector<Complex> x) const
  {
    if (comp == -1)
      for (size_t k = 0; k < dim; k++)
        diffop->AddTrans(fel, mir, flux.RowSlice(k,dim), x.Slice(k,dim));
    else
      diffop->AddTrans(fel, mir, flux.RowSlice(comp,dim), x.Slice(comp,dim));
  }


  shared_ptr<CoefficientFunction> BlockDifferentialOperator ::
  DiffShape (shared_ptr<CoefficientFunction> proxy,
             shared_ptr<CoefficientFunction> dir,
             bool Eulerian) const 
  {
    // assume it's a grad ...
    // return (-1)*dir->Operator("grad") * proxy;
    return diffop->DiffShape(proxy, dir, Eulerian);
  }








  BlockDifferentialOperatorTrans :: ~BlockDifferentialOperatorTrans ()  { ; }


  void BlockDifferentialOperatorTrans ::
  CalcMatrix (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> mat1(diffop->Dim(), fel.GetNDof(), lh);
    diffop->CalcMatrix (fel, mip, mat1, lh);
    mat.AddSize(Dim(), dim * fel.GetNDof()) = 0;
    
    if (comp == -1)
      for (int i = 0; i < mat1.Height(); i++)
        for (int j = 0; j < mat1.Width(); j++)
          for (int k = 0; k < dim; k++)
            // mat(dim*i+k, dim*j+k) = mat1(i,j);
            mat(k*mat1.Height()+i, dim*j+k) = mat1(i,j);
    else
      for (int i = 0; i < mat1.Height(); i++)
        for (int j = 0; j < mat1.Width(); j++)
          // mat(dim*i+comp, dim*j+comp) = mat1(i,j);
          mat(comp*mat1.Height()+i, dim*j+comp) = mat1(i,j);
  }
  
  void BlockDifferentialOperatorTrans ::
  CalcMatrix (const FiniteElement & fel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<double>> mat) const
  {
    diffop->CalcMatrix(fel, mir, mat.RowSlice(0, dim*dim));
    
    size_t hdim = dim;   // how many copies
    size_t dim_diffop = diffop->Dim();
    size_t hdim2 = hdim*hdim;
    // size_t dim_dim_do = hdim*dim_diffop;
    size_t dim2_dim_do = hdim2*dim_diffop;

    STACK_ARRAY(SIMD<double>, hval, dim_diffop);

    size_t nip = mir.Size();
    if (comp == -1) 
      for (size_t i = 0; i < fel.GetNDof(); i++)
        {
          auto mati = mat.Rows(dim2_dim_do*IntRange(i,i+1));
          for (size_t j = 0; j < nip; j++)
            {
              auto col = mati.Col(j);

              for (size_t l = 0; l < dim_diffop; l++)
                hval[l] = col(l*hdim2);
              
              col.Range(0,dim2_dim_do) = 0;
              for (size_t l = 0; l < dim_diffop; l++)
                col.Slice(l, dim_diffop*(dim+1)).Range(0,hdim) = hval[l];
            }
        }
    else
      throw ExceptionNOSIMD("BlockDifferentialOperatorTrans::CalcMatrix does not support SIMD");
  }
  

  void BlockDifferentialOperatorTrans ::
  Apply (const FiniteElement & fel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<double> x, 
         FlatVector<double> flux,
         LocalHeap & lh) const
  {
    // HeapReset hr(lh);
    // FlatVector<> hx(fel.GetNDof(), lh);
    // FlatVector<> hflux(diffop->Dim(), lh);
    
    if (comp == -1)
      {
        for (int k = 0; k < dim; k++)
          {
            // hx = x.Slice(k, dim);
            diffop->Apply(fel, mip, x.Slice(k,dim), flux.Range(diffop->Dim()*IntRange(k,k+1)), lh);
            // flux.Slice(k,dim) = hflux;
          }
      }
    else
      {
        // hx = x.Slice(comp, dim);
        diffop->Apply(fel, mip, x.Slice(comp,dim), flux.Range(diffop->Dim()*IntRange(comp,comp+1)), lh);
        // flux.Slice(comp,dim) = hflux;
      }
  }


  void BlockDifferentialOperatorTrans ::
  Apply (const FiniteElement & fel,
         const SIMD_BaseMappedIntegrationRule & mir,
         BareSliceVector<double> x, 
         BareSliceMatrix<SIMD<double>> flux) const
  {
    if (comp == -1)
      for (int k = 0; k < dim; k++)
        // diffop->Apply(fel, mir, x.Slice(k, dim), flux.RowSlice(k,dim));
        diffop->Apply(fel, mir, x.Slice(k, dim), flux.Rows(diffop->Dim()*IntRange(k,k+1)));
    else
      // diffop->Apply(fel, mir, x.Slice(comp, dim), flux.RowSlice(comp,dim));
      diffop->Apply(fel, mir, x.Slice(comp, dim), flux.Rows(diffop->Dim()*IntRange(comp,comp+1)));
  }
  
  
  void BlockDifferentialOperatorTrans ::
  ApplyTrans (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<double> flux,
              BareSliceVector<double> bx, 
              LocalHeap & lh) const
  {
    // HeapReset hr(lh);
    auto x = bx.Range(0,fel.GetNDof()*dim);
    // FlatVector<> hx(fel.GetNDof(), lh);
    // FlatVector<> hflux(diffop->Dim(), lh);
    
    if (comp == -1)
      {
        for (int k = 0; k < dim; k++)
          {
            // hflux = flux.Slice(k, dim);
            diffop->ApplyTrans(fel, mip, flux.Range(diffop->Dim()*IntRange(k,k+1)), x.Slice(k,dim), lh);
            // x.Slice(k,dim) = hx;
          }
      }
    else
      {
        // hflux = flux.Slice(comp, dim);
        x = 0.0;
        diffop->ApplyTrans(fel, mip, flux.Range(diffop->Dim()*IntRange(comp,comp+1)), x.Slice(comp,dim), lh);
        // x.Slice(comp,dim) = hx;
      }
  }

  void BlockDifferentialOperatorTrans ::
  ApplyTrans (const FiniteElement & fel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<Complex> flux,
              BareSliceVector<Complex> bx, 
              LocalHeap & lh) const
  {
    // HeapReset hr(lh);
    auto x = bx.Range(0,dim*fel.GetNDof());
    // FlatVector<Complex> hx(fel.GetNDof(), lh);
    // FlatVector<Complex> hflux(diffop->Dim(), lh);
    
    if (comp == -1)
      {
        for (int k = 0; k < dim; k++)
          {
            // hflux = flux.Slice(k, dim);
            diffop->ApplyTrans(fel, mip, flux.Range(diffop->Dim()*IntRange(k,k+1)), x.Slice(k,dim), lh);
            // x.Slice(k,dim) = hx;
          }
      }
    else
      {
        // hflux = flux.Slice(comp, dim);
        x = 0.0;
        diffop->ApplyTrans(fel, mip, flux.Range(diffop->Dim()*IntRange(comp,comp+1)), x.Slice(comp,dim), lh);
        // x.Slice(comp,dim) = hx;
      }
  }

    
  void BlockDifferentialOperatorTrans ::
  AddTrans (const FiniteElement & fel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<double>> flux,
            BareSliceVector<double> x) const
  {
    if (comp == -1)
      for (size_t k = 0; k < dim; k++)
        diffop->AddTrans(fel, mir, flux.Rows(diffop->Dim()*IntRange(k,k+1)), x.Slice(k,dim));
    else
      diffop->AddTrans(fel, mir, flux.Rows(diffop->Dim()*IntRange(comp,comp+1)), x.Slice(comp,dim));
  }

  void BlockDifferentialOperatorTrans ::
  AddTrans (const FiniteElement & fel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<Complex>> flux,
            BareSliceVector<Complex> x) const
  {
    if (comp == -1)
      for (size_t k = 0; k < dim; k++)
        diffop->AddTrans(fel, mir, flux.Rows(diffop->Dim()*IntRange(k,k+1)), x.Slice(k,dim));
    else
      diffop->AddTrans(fel, mir, flux.Rows(diffop->Dim()*IntRange(comp,comp+1)), x.Slice(comp,dim));
  }


  shared_ptr<CoefficientFunction> BlockDifferentialOperatorTrans ::
  DiffShape (shared_ptr<CoefficientFunction> proxy,
             shared_ptr<CoefficientFunction> dir,
             bool Eulerian) const 
  {
    return TransposeCF (diffop->DiffShape(TransposeCF(proxy), dir, Eulerian));
  }









  VectorDifferentialOperator :: ~VectorDifferentialOperator ()  { ; }

  void VectorDifferentialOperator :: CheckElement (const FiniteElement& bfel) const
    {
      const auto * vfel = dynamic_cast<const VectorFiniteElement*> (&bfel);
      if (!vfel)
        throw Exception (string("VectorDifferentialOperator: expected VectorFiniteElement, got ") + Demangle(typeid(bfel).name()));
      auto & fel = (*vfel)[0];
      diffop->CheckElement(fel);
    }

  void VectorDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];

    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();

    mat.AddSize(Dim(), bfel.GetNDof()) = 0.0;
    diffop->CalcMatrix (fel, mip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 1; i < dim; i++)
      mat.Rows(i*dimi, (i+1)*dimi).Cols(i*ndi, (i+1)*ndi) = mat.Rows(dimi).Cols(ndi);
  }
  
  void VectorDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<double>> bmat) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel);
    auto & feli = fel[0]; 

    size_t ndi = feli.GetNDof();
    size_t dimi = diffop->Dim();

    auto mat = bmat.AddSize(dimi*dim*bfel.GetNDof(), mir.Size());
    mat = 0.0;

    diffop->CalcMatrix (feli, mir, mat.Rows(dimi*ndi));

    FlatTensor<3,SIMD<double>,1> tens1(ndi, tuple(dimi,bmat.Dist()), mir.Size(), bmat.Data());    
    FlatTensor<5,SIMD<double>,1> tens(dim, ndi, dim, tuple(dimi,bmat.Dist()), mir.Size(), bmat.Data());

    for (int i = 1; i < dim; i++)
      tens(i,STAR,i,STAR,STAR) = tens1;
    if (dim > 1)
      for (int j = feli.GetNDof()-1; j >= 1; j--)
        {
          tens(0,j,0,STAR,STAR) = tens1(j,STAR,STAR);
          tens1(j,STAR,STAR) = 0.0;
        }
    
    /*
    for (int i = 1; i < dim; i++)
      {
        auto mati = mat.Rows(dim*dimi*fel.GetRange(i));
        for (int j = 0; j < feli.GetNDof(); j++)
          mati.Rows(j*dim*dimi+i*dimi, j*dim*dimi+(i+1)*dimi)
            = mat.Rows(j*dimi, (j+1)*dimi);
      }
    for (int j = feli.GetNDof()-1; j >= 0; j--)
      mat.Rows(j*dim*dimi, j*dim*dimi+dimi) = mat.Rows(j*dimi, (j+1)*dimi);
    for (int j = feli.GetNDof()-1; j >= 0; j--)
      mat.Rows(j*dim*dimi+dimi, (j+1)*dim*dimi) = 0.0;
    */
    //    throw ExceptionNOSIMD("VectorDifferentialOperator::CalcMatrix not yet tested for SIMD support");
  }
  
  void VectorDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const IntegrationPoint & ip,
              BareSliceMatrix<double,ColMajor> mat,
              LocalHeap & lh) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];

    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->DimRef();

    mat.AddSize(DimRef(), bfel.GetNDof()) = 0.0;
    diffop->CalcMatrix (fel, ip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 1; i < dim; i++)
      mat.Rows(i*dimi, (i+1)*dimi).Cols(i*ndi, (i+1)*ndi) = mat.Rows(dimi).Cols(ndi);
  }

  int VectorDifferentialOperator :: DimRef() const
  {
    return dim*diffop->DimRef();
  }
  
  void VectorDifferentialOperator ::
  CalcTransformationMatrix (const BaseMappedIntegrationPoint & mip,
                            SliceMatrix<double> trans,
                            LocalHeap & lh) const
  {
    size_t dimi = diffop->Dim();
    size_t dimiref = diffop->DimRef();    
    
    trans = 0;
    for (int i = 0; i < dim; i++)
      diffop->CalcTransformationMatrix (mip, trans.Rows(i*dimi, (i+1)*dimi).Cols(i*dimiref, (i+1)*dimiref), lh);
  }

  void VectorDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<double> x, 
         FlatVector<double> flux,
         LocalHeap & lh) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();    

    for (int k = 0; k < dim; k++)
      diffop->Apply(fel, mip, x.Range(ndi*k, ndi*(k+1)), flux.Range(k*dimi, (k+1)*dimi), lh);
  }


  void VectorDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const SIMD_BaseMappedIntegrationRule & mir,
         BareSliceVector<double> x, 
         BareSliceMatrix<SIMD<double>> flux) const
  {
    // cout << "VectorDifferentialOperator, Apply" << endl;
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();    

    for (int k = 0; k < dim; k++)
      diffop->Apply(fel, mir, x.Range(k*ndi, (k+1)*ndi), flux.Rows(k*dimi, (k+1)*dimi));
  }
  
  
  void VectorDifferentialOperator ::
  ApplyTrans (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<double> flux,
              BareSliceVector<double> x, 
              LocalHeap & lh) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();    

    for (int k = 0; k < dim; k++)
      diffop->ApplyTrans(fel, mip, flux.Range(k*dimi, (k+1)*dimi), x.Range(k*ndi, (k+1)*ndi), lh);
  }

  void VectorDifferentialOperator ::
  ApplyTrans (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<Complex> flux,
              BareSliceVector<Complex> x, 
              LocalHeap & lh) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();    

    for (int k = 0; k < dim; k++)
      diffop->ApplyTrans(fel, mip, flux.Range(k*dimi, (k+1)*dimi), x.Range(k*ndi, (k+1)*ndi), lh);
  }

    
  void VectorDifferentialOperator ::
  AddTrans (const FiniteElement & bfel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<double>> flux,
            BareSliceVector<double> x) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();
    
    for (size_t k = 0; k < dim; k++)
      diffop->AddTrans(fel, mir, flux.Rows(k*dimi, (k+1)*dimi), x.Range(k*ndi, (k+1)*ndi));
  }

  void VectorDifferentialOperator ::
  AddTrans (const FiniteElement & bfel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<Complex>> flux,
            BareSliceVector<Complex> x) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();
    
    for (size_t k = 0; k < dim; k++)
      diffop->AddTrans(fel, mir, flux.Rows(k*dimi, (k+1)*dimi), x.Range(k*ndi, (k+1)*ndi));
  }

  
  shared_ptr<CoefficientFunction> VectorDifferentialOperator ::
  DiffShape (shared_ptr<CoefficientFunction> proxy,
             shared_ptr<CoefficientFunction> dir,
             bool Eulerian) const 
  {
    try
      {
        return diffop->DiffShape(proxy, dir, Eulerian);
      }
    catch (const Exception & e)
      {
        cout << "component could not compute shape deriv for vectorial cf" << endl;
      }
    
    int ddim = diffop->Dim();
    Array<shared_ptr<CoefficientFunction>> proxys(dim);
    
    for (int i = 0; i < dim; i++)
      {
        Array<shared_ptr<CoefficientFunction>> tmp(ddim);
        for(int j = 0; j < diffop->Dim(); j++)
            tmp[j] = MakeComponentCoefficientFunction(proxy,i*ddim+j);
        proxys[i] = MakeVectorialCoefficientFunction(std::move(tmp));
        if (diffop->Dimensions().Size() > 1)
          proxys[i] = proxys[i]->Reshape(diffop->Dimensions());
      }

    Array<shared_ptr<CoefficientFunction>> cflist(dim);
    for (int i = 0; i < dim; i++)
      cflist[i] = diffop->DiffShape(proxys[i], dir, Eulerian);
    auto result = MakeVectorialCoefficientFunction(std::move(cflist)) -> Reshape(Dimensions());
    //result->SetDimensions( Array({dim,diffop->Dim()}) );

    return result;
  }




  MatrixDifferentialOperator ::
  MatrixDifferentialOperator (shared_ptr<DifferentialOperator> adiffop, 
                              int avdim)
    : DifferentialOperator(sqr(avdim)*adiffop->Dim(), adiffop->BlockDim(),
                           adiffop->VB(), adiffop->DiffOrder()),
        diffop(adiffop), vdim(avdim)
  {
    SetDimensions( Array<int> (Array<int> { vdim, vdim} + diffop->Dimensions()) );
  }
  

  MatrixDifferentialOperator :: ~MatrixDifferentialOperator ()  { ; }

  void MatrixDifferentialOperator :: CheckElement (const FiniteElement& bfel) const
    {
      const auto * vfel = dynamic_cast<const VectorFiniteElement*> (&bfel);
      if (!vfel)
        throw Exception (string("MatrixDifferentialOperator: expected VectorFiniteElement, got ") + Demangle(typeid(bfel).name()));
      auto & fel = (*vfel)[0];
      diffop->CheckElement(fel);
    }

  void MatrixDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];

    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();

    mat.AddSize(Dim(), bfel.GetNDof()) = 0.0;
    diffop->CalcMatrix (fel, mip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 1; i < sqr(vdim); i++)
      mat.Rows(i*dimi, (i+1)*dimi).Cols(i*ndi, (i+1)*ndi) = mat.Rows(dimi).Cols(ndi);
  }


  void MatrixDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<double>> bmat) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();

    bmat.Rows(Dim()*bfel.GetNDof()).Cols(mir.Size()) = 0.0;

    STACK_ARRAY(SIMD<double>, mem, dimi*ndi*mir.Size());
    FlatMatrix<SIMD<double>> smat(dimi*ndi, mir.Size(), &mem[0]);
    FlatTensor<3,SIMD<double>> stens(ndi, dimi, mir.Size(), &mem[0]);    

    diffop->CalcMatrix (fel, mir, smat);
    FlatTensor<5,SIMD<double>,1> tens(sqr(vdim), ndi, sqr(vdim), tuple(dimi,bmat.Dist()), mir.Size(), bmat.Data());

    for (int ii = 0; ii < sqr(vdim); ii++)
      tens(ii,STAR,ii,STAR,STAR) = stens;
  }

  
  void MatrixDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<double> x, 
         FlatVector<double> flux,
         LocalHeap & lh) const
  {
    HeapReset hr(lh);

    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();
    FlatMatrix<double,ColMajor> mat(dimi, ndi, lh);
    diffop->CalcMatrix (fel, mip, mat, lh);

    // for (int j = 0; j < sqr(vdim); j++)
    // flux.Range(j*dimi, (j+1)*dimi) = mat * x.Range(j*ndi, (j+1)*ndi);
    Trans(flux.AsMatrix(sqr(vdim), dimi)) = mat * Trans(x.AsMatrix(sqr(vdim), ndi));
  }
  
  
  void MatrixDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const SIMD_BaseMappedIntegrationRule & mir,
         BareSliceVector<double> x,
         BareSliceMatrix<SIMD<double>> flux) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();

    for (int k = 0; k < sqr(vdim); k++)
      diffop->Apply(fel, mir, x.Range(k*ndi, (k+1)*ndi), flux.Rows(dimi*k,dimi*(k+1)));

    /*
    STACK_ARRAY(SIMD<double>, mem, dimi*sqr(vdim)*mir.Size());
    FlatMatrix<SIMD<double>> hflux(dimi*sqr(vdim), mir.Size(), &mem[0]);

    for (int k = 0; k < sqr(vdim); k++)
      diffop->Apply(fel, mir, x.Range(k*ndi, (k+1)*ndi), hflux.Rows(dimi*k,dimi*(k+1)));


    // for (int i = 0, ii = 0; i < vdim; i++)
    //   for (int j = 0; j < vdim; j++, ii++)
    //    flux.Row(i*vdim+j).Range(0, mir.Size()) = hflux.Row(ii);

    for (int i = 0; i < sqr(vdim)*dimi; i++)
      flux.Row(i).Range(0, mir.Size()) = hflux.Row(i);
    */
  }



  void MatrixDifferentialOperator ::
  AddTrans (const FiniteElement & bfel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<double>> flux,
            BareSliceVector<double> y) const
  {
    auto & fel = static_cast<const VectorFiniteElement&> (bfel)[0];
    size_t ndi = fel.GetNDof();
    size_t dimi = diffop->Dim();

    for (int k = 0; k < sqr(vdim); k++)
      diffop->AddTrans(fel, mir, flux.Rows(dimi*k,dimi*(k+1)), y.Range(k*ndi, (k+1)*ndi));

    
    /*
    STACK_ARRAY(SIMD<double>, mem, dimi*sqr(vdim)*mir.Size());
    FlatMatrix<SIMD<double>> hflux(dimi*sqr(vdim), mir.Size(), &mem[0]);

    hflux = SIMD<double> (0.0);

    for (int i = 0; i < sqr(vdim)*dimi; i++)
      hflux.Row(i) += flux.Row(i).Range(0, mir.Size());

    for (int k = 0; k < sqr(vdim); k++)
      diffop->AddTrans(fel, mir, hflux.Rows(dimi*k,dimi*(k+1)), y.Range(k*ndi, (k+1)*ndi));
    */

    
    // cout << "mat, addtrans, y = " << y.Range(bfel.GetNDof()) << ", flux = " << flux.AddSize(vdim*vdim, mir.Size()) << endl;
  }



  // vector-space B of sym/skew/symdev matrix operators: dof (ii,s) has the scalar value in component ii
  static void CalcScalarBlockVS (const DifferentialOperator & diffop, const FiniteElement & feli,
                                 const SIMD_BaseMappedIntegrationRule & mir, int vsdim,
                                 BareSliceMatrix<SIMD<double>> mat)
  {
    size_t ndi = feli.GetNDof(), np = mir.Size();
    STACK_ARRAY(SIMD<double>, mem, ndi*np);
    FlatMatrix<SIMD<double>> smat(ndi, np, &mem[0]);
    diffop.CalcMatrix (feli, mir, smat);
    for (int ii = 0; ii < vsdim; ii++)
      for (size_t s = 0; s < ndi; s++)
        {
          size_t first = (ii*ndi+s)*vsdim;
          for (int v = 0; v < vsdim; v++)
            if (v == ii)
              mat.Row(first+v).Range(np) = smat.Row(s);
            else
              mat.Row(first+v).Range(np) = SIMD<double>(0.0);
        }
  }

  SymMatrixDifferentialOperator ::
  SymMatrixDifferentialOperator (shared_ptr<DifferentialOperator> adiffop, 
                                 int avdim)
  : DifferentialOperator(sqr(avdim)*adiffop->Dim(), adiffop->BlockDim(),
                         adiffop->VB(), adiffop->DiffOrder()),
      diffop(adiffop), vdim(avdim)
  {
    if (adiffop->Dimensions().Size() == 0)
      {
        SetDimensions ( { avdim, avdim } );
        Matrix<> vsembedding(sqr(vdim), vdim*(vdim+1)/2);
        vsembedding = 0.0;
        for (int i = 0, ii = 0; i < vdim; i++)
          for (int j = 0; j <= i; j++, ii++)
            {
              vsembedding(i*vdim+j, ii) = 1;
              vsembedding(j*vdim+i, ii) = 1;
            }
        SetVectorSpaceEmbedding(vsembedding);
      }
    else
      throw Exception("no matrix-valued of vector-valued possible");
  }


  SymMatrixDifferentialOperator :: ~SymMatrixDifferentialOperator ()  { ; }

  void SymMatrixDifferentialOperator :: CheckElement (const FiniteElement& bfel) const
    {
      const auto * vfel = dynamic_cast<const SymMatrixFiniteElement*> (&bfel);
      if (!vfel)
        throw Exception (string("SymMatrixDifferentialOperator: expected SymMatrixFiniteElement, got ") + Demangle(typeid(bfel).name()));
      auto & fel = (*vfel).ScalFE();
      diffop->CheckElement(fel);
    }
  

  void SymMatrixDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();    

    size_t ndi = fel.GetNDof();
    size_t dimi = 1;  // diffop->Dim();

    mat.AddSize(Dim(), bfel.GetNDof()) = 0.0;
    diffop->CalcMatrix (fel, mip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        if (ii != 0)
          {
            mat.Row(i*vdim+j).Range(ii*ndi, (ii+1)*ndi) = mat.Row(0).Range(ndi);
            mat.Row(j*vdim+i).Range(ii*ndi, (ii+1)*ndi) = mat.Row(0).Range(ndi);
          }
    // cout << "symmat, bmat = " << mat << endl;
  }
  
  void SymMatrixDifferentialOperator ::
  CalcMatrixVS (const FiniteElement & bfel,
                const SIMD_BaseMappedIntegrationRule & mir,
                BareSliceMatrix<SIMD<double>> mat) const
  {
    CalcScalarBlockVS (*diffop, static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE(), mir, VSDim(), mat);
  }

  void SymMatrixDifferentialOperator ::
  CalcMatrixVS (const FiniteElement & bfel,
                const BaseMappedIntegrationPoint & mip,
                SliceMatrix<double,ColMajor> mat, 
                LocalHeap & lh) const 
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();
    size_t dimi = 1;  // diffop->Dim();

    mat = 0.0;
    diffop->CalcMatrix (fel, mip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 1; i < VSDim(); i++)
      mat.Rows(i*dimi, (i+1)*dimi).Cols(i*ndi, (i+1)*ndi) = mat.Rows(dimi).Cols(ndi);

    // cout << "symmat, bmat vs = " << mat << endl;    
  }
  
  void SymMatrixDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<double>> bmat) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel);
    auto & feli = fel.ScalFE();

    size_t ndi = feli.GetNDof();
    // size_t dimi = diffop->Dim();

    auto mat = bmat.AddSize(sqr(vdim)*bfel.GetNDof(), mir.Size());
    mat = 0.0;

    STACK_ARRAY(SIMD<double>, mem, ndi*mir.Size());
    FlatMatrix<SIMD<double>> smat(ndi, mir.Size(), &mem[0]);
    
    diffop->CalcMatrix (feli, mir, smat);
    FlatTensor<4,SIMD<double>> tens(vdim*(vdim+1)/2, ndi, sqr(vdim), mir.Size(), bmat.Data());
    
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        {
          tens(ii,STAR,vdim*i+j,STAR) = smat;
          tens(ii,STAR,vdim*j+i,STAR) = smat;
        }

    // cout << "symmat, SIMD bmat tensor = " << tens << endl;        
  }

  
  void SymMatrixDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const SIMD_BaseMappedIntegrationRule & mir,
         BareSliceVector<double> x, 
         BareSliceMatrix<SIMD<double>> flux) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();

    STACK_ARRAY(SIMD<double>, mem, vdim*(vdim+1)/2*mir.Size());
    FlatMatrix<SIMD<double>> hflux(vdim*(vdim+1)/2, mir.Size(), &mem[0]);
    
    for (int k = 0; k < hflux.Height(); k++)
      diffop->Apply(fel, mir, x.Range(k*ndi, (k+1)*ndi), hflux.Rows(k,k+1));

    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        {
          flux.Row(i*vdim+j).Range(0, mir.Size()) = hflux.Row(ii);
          flux.Row(j*vdim+i).Range(0, mir.Size()) = hflux.Row(ii);
        }
    
    // cout << "symmat, apply, x = " << x.Range(bfel.GetNDof()) << ", y = " << flux.AddSize(vdim*vdim, mir.Size()) << endl;
  }



  void SymMatrixDifferentialOperator ::
  AddTrans (const FiniteElement & bfel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<double>> flux,
            BareSliceVector<double> y) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();

    STACK_ARRAY(SIMD<double>, mem, vdim*(vdim+1)/2*mir.Size());
    FlatMatrix<SIMD<double>> hflux(vdim*(vdim+1)/2, mir.Size(), &mem[0]);
    
    hflux = SIMD<double> (0.0);
    
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        {
          hflux.Row(ii) += flux.Row(i*vdim+j).Range(0, mir.Size());
          if (i != j)
            hflux.Row(ii) += flux.Row(j*vdim+i).Range(0, mir.Size());
        }

    for (int k = 0; k < hflux.Height(); k++)
      diffop->AddTrans(fel, mir, hflux.Rows(k,k+1), y.Range(k*ndi, (k+1)*ndi));
  }



  void SymMatrixDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<double> x, 
         FlatVector<double> flux,
         LocalHeap & lh) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();

    double hval;
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        {
          diffop->Apply (fel, mip, x.Range(ii*ndi, (ii+1)*ndi), FlatVector<double>(1, &hval), lh);
          flux(i*vdim+j) = hval;
          flux(j*vdim+i) = hval;
        }
  }

  void SymMatrixDifferentialOperator ::
  ApplyTrans (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<double> flux,
              BareSliceVector<double> x, 
              LocalHeap & lh) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();

    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        {
          double hval = flux(i*vdim+j);
          if (i != j) hval += flux(j*vdim+i);
          diffop->ApplyTrans (fel, mip, FlatVector<double>(1, &hval), x.Range(ii*ndi, (ii+1)*ndi), lh);
        }
  }


  SkewMatrixDifferentialOperator ::
  SkewMatrixDifferentialOperator (shared_ptr<DifferentialOperator> adiffop, 
                                  int avdim)
    : DifferentialOperator(sqr(avdim)*adiffop->Dim(), adiffop->BlockDim(),
                           adiffop->VB(), adiffop->DiffOrder()),
      diffop(adiffop), vdim(avdim)
  {
    if (adiffop->Dimensions().Size() == 0)
      {
        SetDimensions ( { avdim, avdim } );
        Matrix<> vsembedding(sqr(vdim), vdim*(vdim-1)/2);
        vsembedding = 0.0;
        for (int i = 0, ii = 0; i < vdim; i++)
          for (int j = 0; j < i; j++, ii++)
            {
              vsembedding(i*vdim+j, ii) = 1;
              vsembedding(j*vdim+i, ii) = -1;
            }
        SetVectorSpaceEmbedding(vsembedding);
      }
    else
      throw Exception("no matrix-valued of vector-valued possible");
  }


  SkewMatrixDifferentialOperator :: ~SkewMatrixDifferentialOperator ()  { ; }
  

  void SkewMatrixDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    auto & fel = static_cast<const SkewMatrixFiniteElement&> (bfel).ScalFE();    

    size_t ndi = fel.GetNDof();
    size_t dimi = 1;  // diffop->Dim();

    mat.AddSize(Dim(), bfel.GetNDof()) = 0.0;
    diffop->CalcMatrix (fel, mip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j < i; j++, ii++)
        {
          mat.Row(i*vdim+j).Range(ii*ndi, (ii+1)*ndi) = mat.Row(0).Range(ndi);
          mat.Row(j*vdim+i).Range(ii*ndi, (ii+1)*ndi) = -mat.Row(0).Range(ndi);
        }
    mat.Row(0).Range(ndi) = 0.0;
    // cout << "symmat, bmat = " << mat << endl;
  }
  
  void SkewMatrixDifferentialOperator ::
  CalcMatrixVS (const FiniteElement & bfel,
                const SIMD_BaseMappedIntegrationRule & mir,
                BareSliceMatrix<SIMD<double>> mat) const
  {
    CalcScalarBlockVS (*diffop, static_cast<const SkewMatrixFiniteElement&> (bfel).ScalFE(), mir, VSDim(), mat);
  }

  void SkewMatrixDifferentialOperator ::
  CalcMatrixVS (const FiniteElement & bfel,
                const BaseMappedIntegrationPoint & mip,
                SliceMatrix<double,ColMajor> mat, 
                LocalHeap & lh) const 
  {
    auto & fel = static_cast<const SkewMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();
    size_t dimi = 1;  // diffop->Dim();

    mat = 0.0;
    diffop->CalcMatrix (fel, mip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 1; i < VSDim(); i++)
      mat.Rows(i*dimi, (i+1)*dimi).Cols(i*ndi, (i+1)*ndi) = mat.Rows(dimi).Cols(ndi);

    // cout << "symmat, bmat vs = " << mat << endl;    
  }
  
  void SkewMatrixDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<double>> bmat) const
  {
    auto & fel = static_cast<const SkewMatrixFiniteElement&> (bfel);
    auto & feli = fel.ScalFE();

    size_t ndi = feli.GetNDof();
    // size_t dimi = diffop->Dim();

    auto mat = bmat.AddSize(sqr(vdim)*bfel.GetNDof(), mir.Size());
    mat = 0.0;

    STACK_ARRAY(SIMD<double>, mem, ndi*mir.Size());
    FlatMatrix<SIMD<double>> smat(ndi, mir.Size(), &mem[0]);
    
    diffop->CalcMatrix (feli, mir, smat);
    FlatTensor<4,SIMD<double>> tens(vdim*(vdim-1)/2, ndi, sqr(vdim), mir.Size(), bmat.Data());
    
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j < i; j++, ii++)
        {
          tens(ii,STAR,vdim*i+j,STAR) = smat;
          tens(ii,STAR,vdim*j+i,STAR) = -smat;
        }

    // cout << "symmat, SIMD bmat tensor = " << tens << endl;        
  }

  
  void SkewMatrixDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const SIMD_BaseMappedIntegrationRule & mir,
         BareSliceVector<double> x, 
         BareSliceMatrix<SIMD<double>> flux) const
  {
    auto & fel = static_cast<const SkewMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();

    STACK_ARRAY(SIMD<double>, mem, vdim*(vdim-1)/2*mir.Size());
    FlatMatrix<SIMD<double>> hflux(vdim*(vdim-1)/2, mir.Size(), &mem[0]);
    
    for (int k = 0; k < hflux.Height(); k++)
      diffop->Apply(fel, mir, x.Range(k*ndi, (k+1)*ndi), hflux.Rows(k,k+1));

    flux.AddSize(vdim*vdim, mir.Size()) = 0;
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j < i; j++, ii++)
        {
          flux.Row(i*vdim+j).Range(0, mir.Size()) = hflux.Row(ii);
          flux.Row(j*vdim+i).Range(0, mir.Size()) = -hflux.Row(ii);
        }
  }



  void SkewMatrixDifferentialOperator ::
  AddTrans (const FiniteElement & bfel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<double>> flux,
            BareSliceVector<double> y) const
  {
    auto & fel = static_cast<const SkewMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();

    STACK_ARRAY(SIMD<double>, mem, vdim*(vdim-1)/2*mir.Size());
    FlatMatrix<SIMD<double>> hflux(vdim*(vdim-1)/2, mir.Size(), &mem[0]);
    
    hflux = SIMD<double> (0.0);
    
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j < i; j++, ii++)
        {
          hflux.Row(ii) += flux.Row(i*vdim+j).Range(0, mir.Size());
          hflux.Row(ii) -= flux.Row(j*vdim+i).Range(0, mir.Size());
        }

    for (int k = 0; k < hflux.Height(); k++)
      diffop->AddTrans(fel, mir, hflux.Rows(k,k+1), y.Range(k*ndi, (k+1)*ndi));
  }



  SymDevMatrixDifferentialOperator ::
  SymDevMatrixDifferentialOperator (shared_ptr<DifferentialOperator> adiffop, 
                                 int avdim)
  : DifferentialOperator(sqr(avdim)*adiffop->Dim(), adiffop->BlockDim(),
                         adiffop->VB(), adiffop->DiffOrder()),
      diffop(adiffop), vdim(avdim)
  {
    if (adiffop->Dimensions().Size() == 0)
      {
        SetDimensions ( { avdim, avdim } );
        Matrix<> vsembedding(sqr(vdim), vdim*(vdim+1)/2-1);
        vsembedding = 0.0;
        for (int i = 0, ii = 0; i < vdim; i++)
          for (int j = 0; j <= i; j++, ii++)
            if (ii < vsembedding.Width())
              {
                vsembedding(i*vdim+j, ii) = 1;
                vsembedding(j*vdim+i, ii) = 1;
              }
        for (int i = 0; i < vdim-1; i++)
          vsembedding.Row(vdim*vdim-1) -= vsembedding.Row(i*(vdim+1));
//        cout << "SymDev vsembedding = " << vsembedding << endl;
        SetVectorSpaceEmbedding(vsembedding);
      }
    else
      throw Exception("no matrix-valued of vector-valued possible");
  }


  SymDevMatrixDifferentialOperator :: ~SymDevMatrixDifferentialOperator ()  { ; }
  
  void SymDevMatrixDifferentialOperator :: CheckElement (const FiniteElement& bfel) const
    {
      const auto * vfel = dynamic_cast<const SymMatrixFiniteElement*> (&bfel);
      if (!vfel)
        throw Exception (string("SymDevMatrixDifferentialOperator: expected SymMatrixFiniteElement, got ") + Demangle(typeid(bfel).name()));
      auto & fel = (*vfel).ScalFE();
      diffop->CheckElement(fel);
    }

  void SymDevMatrixDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              BareSliceMatrix<double,ColMajor> mat, 
              LocalHeap & lh) const 
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();    

    size_t ndi = fel.GetNDof();
    size_t dimi = 1;  // diffop->Dim();

    mat.AddSize(Dim(), bfel.GetNDof()) = 0.0;
    diffop->CalcMatrix (fel, mip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        if (ii != 0)
          {
            if (j+1 < vdim)
              {
                mat.Row(i*vdim+j).Range(ii*ndi, (ii+1)*ndi) = mat.Row(0).Range(ndi);
                mat.Row(j*vdim+i).Range(ii*ndi, (ii+1)*ndi) = mat.Row(0).Range(ndi);
              }
            else
              {
                for (int k = 0; k < vdim-1; k++)
                  mat.Row(i*vdim+j).Range(bfel.GetNDof()) -= mat.Row(k*(vdim+1));
              }
          }

//    cout << "SymDevMatrixDifferentialOperator :: CalcMatrix" << endl;
    /*
    cout << "CalcMatrix, mat = " << endl << mat << endl;
    Matrix<double,ColMajor> hmat( (*GetVSEmbedding()).Height(), mat.Width());

    CalcMatrixVS (bfel, mip, hmat, lh);
    Matrix<> m2 =  (*GetVSEmbedding()) * hmat;
    cout << "m2 = " << m2 << endl;
    cout << "DIFF = " << L2Norm(m2-mat) << endl;
    */
  }

  void SymDevMatrixDifferentialOperator ::
  CalcMatrixVS (const FiniteElement & bfel,
                const SIMD_BaseMappedIntegrationRule & mir,
                BareSliceMatrix<SIMD<double>> mat) const
  {
    CalcScalarBlockVS (*diffop, static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE(), mir, VSDim(), mat);
  }

  void SymDevMatrixDifferentialOperator ::
  CalcMatrixVS (const FiniteElement & bfel,
                const BaseMappedIntegrationPoint & mip,
                SliceMatrix<double,ColMajor> mat, 
                LocalHeap & lh) const 
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();
    size_t dimi = 1;  // diffop->Dim();

    mat = 0.0;
    diffop->CalcMatrix (fel, mip, mat.Rows(dimi).Cols(ndi), lh);
    for (int i = 1; i < VSDim(); i++)
      mat.Rows(i*dimi, (i+1)*dimi).Cols(i*ndi, (i+1)*ndi) = mat.Rows(dimi).Cols(ndi);

//    cout << "SymDevMatrixDifferentialOperator :: CalcMatrixVS" << endl;
  }

  void SymDevMatrixDifferentialOperator ::
  CalcMatrix (const FiniteElement & bfel,
              const SIMD_BaseMappedIntegrationRule & mir,
              BareSliceMatrix<SIMD<double>> bmat) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel);
    auto & feli = fel.ScalFE();

    size_t ndi = feli.GetNDof();

    auto mat = bmat.AddSize(sqr(vdim)*bfel.GetNDof(), mir.Size());
    mat = 0.0;

    STACK_ARRAY(SIMD<double>, mem, ndi*mir.Size());
    FlatMatrix<SIMD<double>> smat(ndi, mir.Size(), &mem[0]);

    auto vsdim = [](int n) { return n*(n+1)/2 - 1; };

    diffop->CalcMatrix (feli, mir, smat);
    FlatTensor<4,SIMD<double>> tens(vsdim(vdim), ndi, sqr(vdim), mir.Size(), bmat.Data());

    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        {
          if (j+1 < vdim)
            {
              tens(ii,STAR,vdim*i+j,STAR) = smat;
              tens(ii,STAR,vdim*j+i,STAR) = smat;
            }
          else
            {
              for (int k = 0; k < vdim-1; k++)
                tens(vsdim(k+1),STAR,vdim*i+j,STAR) -= tens(vsdim(k+1),STAR,k*(vdim+1),STAR);
            }
        }

//    cout << "SymDevMatrixDifferentialOperator :: CalcMatrix (SIMD)" << endl;
  }

  void SymDevMatrixDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const BaseMappedIntegrationPoint & mip,
         BareSliceVector<double> x, 
         FlatVector<double> flux,
         LocalHeap & lh) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();
    int vsdim = vdim*(vdim+1)/2-1;

    double hval, trace = 0;
    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        if (ii < vsdim)
          {
            diffop->Apply (fel, mip, x.Range(ii*ndi, (ii+1)*ndi), FlatVector<double>(1, &hval), lh);
            flux(i*vdim+j) = hval;
            flux(j*vdim+i) = hval;
            if (i == j) trace += hval;
          }
    flux(vdim*vdim-1) = -trace;
  }

  void SymDevMatrixDifferentialOperator ::
  ApplyTrans (const FiniteElement & bfel,
              const BaseMappedIntegrationPoint & mip,
              FlatVector<double> flux,
              BareSliceVector<double> x, 
              LocalHeap & lh) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();
    int vsdim = vdim*(vdim+1)/2-1;
    double last = flux(vdim*vdim-1);

    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        if (ii < vsdim)
          {
            double hval = flux(i*vdim+j);
            if (i != j)
              hval += flux(j*vdim+i);
            else
              hval -= last;
            diffop->ApplyTrans (fel, mip, FlatVector<double>(1, &hval), x.Range(ii*ndi, (ii+1)*ndi), lh);
          }
  }

  void SymDevMatrixDifferentialOperator ::
  Apply (const FiniteElement & bfel,
         const SIMD_BaseMappedIntegrationRule & mir,
         BareSliceVector<double> x,
         BareSliceMatrix<SIMD<double>> flux) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();

    auto vsdim = [](int n) { return n*(n+1)/2 - 1; };

    STACK_ARRAY(SIMD<double>, mem, (vsdim(vdim)*mir.Size()));
    FlatMatrix<SIMD<double>> hflux(vsdim(vdim), mir.Size(), &mem[0]);

    for (int k = 0; k < hflux.Height(); k++)
      diffop->Apply(fel, mir, x.Range(k*ndi, (k+1)*ndi), hflux.Rows(k,k+1));

    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        {
          if ((j+1) < vdim)
            {
              flux.Row(i*vdim+j).Range(0, mir.Size()) = hflux.Row(ii);
              flux.Row(j*vdim+i).Range(0, mir.Size()) = hflux.Row(ii);
            }
          else
            {
              flux.Row(vdim*vdim-1).Range(0, mir.Size()) = 0;
              for (int k = 0; k < vdim-1; k++)
                flux.Row(vdim*vdim-1).Range(0, mir.Size()) -= hflux.Row(vsdim(k+1));
            }
        }

//    cout << "SymDevMatrixDifferentialOperator :: Apply (SIMD)" << endl;
  }

  void SymDevMatrixDifferentialOperator ::
  AddTrans (const FiniteElement & bfel,
            const SIMD_BaseMappedIntegrationRule & mir,
            BareSliceMatrix<SIMD<double>> flux,
            BareSliceVector<double> y) const
  {
    auto & fel = static_cast<const SymMatrixFiniteElement&> (bfel).ScalFE();
    size_t ndi = fel.GetNDof();

    auto vsdim = [](int n) { return n*(n+1)/2 - 1; };

    STACK_ARRAY(SIMD<double>, mem, vsdim(vdim)*mir.Size());
    FlatMatrix<SIMD<double>> hflux(vsdim(vdim), mir.Size(), &mem[0]);

    hflux = SIMD<double> (0.0);

    for (int i = 0, ii = 0; i < vdim; i++)
      for (int j = 0; j <= i; j++, ii++)
        {
          if ((j+1) < vdim)
            {
              hflux.Row(ii) += flux.Row(i*vdim+j).Range(0, mir.Size());
              if (i != j)
                hflux.Row(ii) += flux.Row(j*vdim+i).Range(0, mir.Size());
            }
          else
            {
              for (int k = 0; k < vdim-1; k++)
                hflux.Row(vsdim(k+1)) -= flux.Row(j*vdim+i).Range(0, mir.Size());
            }
        }

    for (int k = 0; k < hflux.Height(); k++)
        diffop->AddTrans(fel, mir, hflux.Rows(k,k+1), y.Range(k*ndi, (k+1)*ndi));

//    cout << "SymDevMatrixDifferentialOperator :: AddTrans (SIMD)" << endl;
  }


  static ngcore::RegisterClassForArchive<DifferentialOperator> reg_diffop;

  
  /*
  template class T_DifferentialOperator<DiffOpId<1> >;
  template class T_DifferentialOperator<DiffOpId<2> >;
  template class T_DifferentialOperator<DiffOpId<3> >;

  template class T_DifferentialOperator<DiffOpIdBoundary<1> >;
  template class T_DifferentialOperator<DiffOpIdBoundary<2> >;
  template class T_DifferentialOperator<DiffOpIdBoundary<3> >;


  template class T_DifferentialOperator<DiffOpGradient<1> >;
  template class T_DifferentialOperator<DiffOpGradient<2> >;
  template class T_DifferentialOperator<DiffOpGradient<3> >;

  template class T_DifferentialOperator<DiffOpIdEdge<2> >;
  template class T_DifferentialOperator<DiffOpIdEdge<3> >;

  template class T_DifferentialOperator<DiffOpCurlEdge<2> >;
  template class T_DifferentialOperator<DiffOpCurlEdge<3> >;
  */


}
