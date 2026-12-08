#ifndef FILE_BILINEARFORM
#define FILE_BILINEARFORM

/*********************************************************************/
/* File:   bilinearform.hpp                                          */
/* Author: Joachim Schoeberl                                         */
/* Date:   25. Mar. 2000                                             */
/*********************************************************************/


#include "fespace.hpp"
#include <specialelement.hpp>
#include <sparsematrix.hpp>
#include <elementbyelement.hpp>
#include "specialelementgroup.hpp"

namespace ngcomp
{
  class LinearForm;
  class Preconditioner;



  class MatFreeOptions
  {
  public:
    bool fused = true;            // fused BTDTB into one kernel/operator
    bool generate_code = false;   // generate code
    bool atomic = true;           // use atomic for adding output vector
    bool only_loadstore = false;  // for timing elvec load stores
    bool only_loadstoreB = false; // for timing elvec load stores and mult with B and Bt
    // measured H1o3: best on both apple gpus and cuda (the fused gpu
    // kernel needs multiples of 8 anyway)
    int BS_els = 16;
    int BS_ipts = 8;
    int warps = 4;
    bool timers = false;
    bool nonlinear = false;       // evaluate the form pointwise
    bool fp32 = false;            // single precision

    // additional options for GPU kernels:
    optional<string> write_GPU_kernel;   // if set, dump the generated GPU kernel to this file

    MatFreeOptions() = default;
    MatFreeOptions(bool afused, bool agencode, bool aatomic,
                   bool aonly_loadstore, bool aonly_loadstoreB,
                   int aBS_els, int aBS_ipts, int awarps, bool atimers,
                   bool anonlinear, bool afp32,
                   optional<string> awrite_GPU_kernel)
      : fused(afused), generate_code(agencode), atomic(aatomic),
        only_loadstore(aonly_loadstore), only_loadstoreB(aonly_loadstoreB),
        BS_els(aBS_els), BS_ipts(aBS_ipts), warps(awarps), timers(atimers),
        nonlinear(anonlinear), fp32(afp32),
        write_GPU_kernel(std::move(awrite_GPU_kernel)) { }
  };

  inline ostream & operator<< (ostream &ost, const MatFreeOptions& opts) {
    ost << "fused   = " << opts.fused << endl
        << "gencode = " << opts.generate_code << endl
        << "atomic  = " << opts.atomic << endl
        << "onlye_ls = " << opts.only_loadstore << endl
        << "onlye_lsB = " << opts.only_loadstoreB << endl
        << "nonlinear = " << opts.nonlinear << endl
        << "fp32 = " << opts.fp32 << endl;
    return ost;
  }
    
  
  
  /** 
      A bilinear-form.
      A bilinear-form provides the system matrix. 
      It knows about its definition in terms of integrators.
      In most cases, it is defined on two copies of the same space V,
      but it can also live on V x W.
  */
  class NGS_DLL_HEADER BilinearForm : public NGS_Object
  {
  protected:
    /// Finite element space
    shared_ptr<FESpace> fespace;
    /// Test-space if different from trial-space, otherwise NULL
    shared_ptr<FESpace> fespace2;

    /// don't assemble matrix
    bool nonassemble;
    /// store only diagonal of matrix
    bool diagonal = false;
    /// element-matrix for ref-elements
    bool geom_free = false;
    /// stores geom-free B factors, and D factors in integration points
    bool matrix_free_bdb = false;
    /// stores geom-free B factors, and D factors in integration points, and compiled CF
    bool nonlinear_matrix_free_bdb = false;
    /// options for matrix-free operator applications
    std::optional<MatFreeOptions> matfree_opts;
    /// store matrices on mesh hierarchy
    bool multilevel;
    /// galerkin projection of coarse grid matrices
    bool galerkin;
    /// complex forms are hermitean (non operational)
    bool hermitean;
    /// bilinear form is symmetric
    bool symmetric;
    /// bilinear form is symmetric and positive definite (experimental)
    bool spd;
    /// add epsilon for regularization
    double eps_regularization; 
    /// diagonal value for unused dofs
    double unuseddiag;
    /// check if all dofs declared used are used in assemble
    bool check_unused = true;
    /// dofs touched by assembling, the others get unuseddiag
    BitArray useddof;
    // thread-safe, atomic only for the first hit
    void MarkUsed (DofId d) { if (!useddof.Test(d)) useddof.SetBitAtomic(d); }
    /// low order bilinear-form, 0 if not used
    shared_ptr<BilinearForm> low_order_bilinear_form;

    /// modify linear form due to static condensation
    LinearForm * linearform;

    /// some preconditioners need element matrices 
    Array<Preconditioner*> preconditioners; 

    /// matrices (sparse, application, diagonal, ...)
    Array<shared_ptr<BaseMatrix>> mats;
    size_t graph_timestamp = 0;
    
    /// bilinearform-integrators
    Array<shared_ptr<BilinearFormIntegrator>> parts;
    Array<shared_ptr<BilinearFormIntegrator>> VB_parts[4];

    // loop over facets, VB=0 .. inner facets, VB=1 .. boundary facets
    Array<shared_ptr<FacetBilinearFormIntegrator>> facetwise_skeleton_parts[2];

    // geometry-free parts (only for apply)
    Array<shared_ptr<BilinearFormIntegrator>> geom_free_parts;
    
    // loop over elements
    Array<shared_ptr<FacetBilinearFormIntegrator>> elementwise_skeleton_parts;

    // #ifdef PARALLEL
    Array<shared_ptr<FacetBilinearFormIntegrator> > mpi_facet_parts;
    // #endif

    /// special elements for hacks (used for contact, periodic-boundary-penalty-constraints, ...
    Array<unique_ptr<SpecialElement>> specialelements;
    mutable unique_ptr<Table<int>> special_element_coloring;
    
    size_t specialelements_timestamp = 0;

    Array<shared_ptr<SpecialElementGroup>> se_groups;
    // update the groups, without force only those never updated
    void UpdateSpecialElementGroups (bool force) const;
    // last change of special elements or groups
    size_t SpecialElementsTimeStamp () const;

    
    /*
    Array<BilinearFormIntegrator*> independent_parts;
    Array<bool> independent_parts_deletable;
    Array< Vec<2,int> > independent_meshindex;
    */

    /// does some timing in assemble
    bool timing;
    /// prints assembled matrix to testout
    bool print;
    /// prints element matrices to testout
    bool printelmat;
    /// calculates eigenvalues of element matrices
    bool elmat_ev;
    /// does static condensation of internal dofs
    bool eliminate_internal;
    /// does static condensation of hidden dofs
    bool eliminate_hidden;
    /// keeps matrices for reconstruction of internal dofs
    bool keep_internal;
    /// should A_ii itself be stored?!
    bool store_inner; 
    
    /// precomputes some data for each element
    bool precompute;
    /// precomputed element-wise data
    Array<void*> precomputed_data;
    /// output of norm of matrix entries
    bool checksum;
    ///
    optional<double> delete_zero_elements;
    
    mutable std::map<size_t, Matrix<>> precomputed;

    bool fp32 = false;
    
  public:
    /// generate a bilinear-form
    BilinearForm (shared_ptr<FESpace> afespace,
		  const string & aname, 
		  const Flags & flags);

    /// generate a bilinear-form
    BilinearForm (shared_ptr<FESpace> afespace, 
		  shared_ptr<FESpace> afespace2, 
		  const string & aname,
		  const Flags & flags);
    BilinearForm (const BilinearForm&) = delete;
    BilinearForm& operator= (const BilinearForm&) = delete;
    virtual ~BilinearForm ();
  

    ///
    virtual BilinearForm & AddIntegrator (shared_ptr<BilinearFormIntegrator> bfi);

    BilinearForm & operator+= (shared_ptr<BilinearFormIntegrator> bfi)
    {
      return AddIntegrator(bfi);
    }

    virtual BilinearForm & Add (shared_ptr<SpecialElementGroup> seg)
    {
      se_groups += seg;
      return *this;
    }



    /*
    void AddIndependentIntegrator (BilinearFormIntegrator * bfi,
				   const int master_surface,
				   const int other)
    */
  
    const Array<shared_ptr<BilinearFormIntegrator>> & Integrators() const
    {
      return parts;
    }

    ///
    int NumIntegrators () const 
    {
      return parts.Size(); 
    }

    /*
    int NumIndependentIntegrators(void) const {return independent_parts.Size();}
    */

    /// the i-th integrator
    shared_ptr<BilinearFormIntegrator> GetIntegrator (int i) const { return parts[i]; }

    // const BilinearFormIntegrator * GetIntegrator (int i) const { return parts[i]; }


    /*
    BilinearFormIntegrator * GetIndependentIntegrator (const int i) 
    { return independent_parts[i]; }

    const BilinearFormIntegrator * GetIndependentIntegrator (const int i) const 
    { return independent_parts[i]; }

    int GetIndependentMasterSurfaceIndex(const int i) const
    {
      return independent_meshindex[i](0);
    }
    int GetIndependentOtherIndex(const int i) const
    {
      return independent_meshindex[i](1);
    }
    */

    void AddSpecialElement (unique_ptr<SpecialElement> spel);
    auto & GetSpecialElements() const { return specialelements; }
    void DeleteSpecialElement(size_t index);
    void DeleteSpecialElements();
    Table<int> & SpecialElementColoring() const;
    
    /// for static condensation of internal bubbles
    void SetLinearForm (LinearForm * alf) { linearform = alf; }
    
    /// preconditioner gets element-matrix
    void SetPreconditioner (Preconditioner * pre);

    /// unregister preconditioner
    void UnsetPreconditioner(Preconditioner* pre);

    /// generates matrix graph
    virtual MatrixGraph GetGraph (int level, bool symmetric);

    /// assembles the matrix
    void Assemble (LocalHeap & lh);

    /// re-assembles the matrix.
    /// if reallocate is false, the existing matrix is reused
    void ReAssemble (LocalHeap & lh, bool reallocate = 0);

    /// assembles matrix at linearization point given by lin
    /// needed for Newton's method
    virtual void AssembleLinearization (const BaseVector & lin,
					LocalHeap & lh, 
					bool reallocate = 0) = 0;

    /// applies the matrix without assembling
    void ApplyMatrix (const BaseVector & x,
		      BaseVector & y, LocalHeap & lh) const
    {
      x.Cumulate();
      y = 0;
      AddMatrix (1, x, y, lh);
      y.SetParallelStatus(DISTRIBUTED);
    }

    /// y += val * Mat * x
    virtual void AddMatrix (double val, const BaseVector & x,
			    BaseVector & y, LocalHeap & lh) const = 0;
  
    /// y += val * Mat * x
    virtual void AddMatrix (Complex val, const BaseVector & x,
			    BaseVector & y, LocalHeap & lh) const = 0;

    /// y += val * Mat^T * x
    virtual void AddMatrixTrans (double val, const BaseVector & x,
                                 BaseVector & y, LocalHeap & lh) const = 0;
    
    /// y += val * lin.mat * x
    virtual void ApplyLinearizedMatrixAdd (double val,
					   const BaseVector & lin,
					   const BaseVector & x,
					   BaseVector & y, LocalHeap & lh) const = 0;
    /// y += val * lin.mat * x
    virtual void ApplyLinearizedMatrixAdd (Complex val,
					   const BaseVector & lin,
					   const BaseVector & x,
					   BaseVector & y, LocalHeap & lh) const = 0;

    /// evaulates internal energy (usually  1/2 x^T A x)
    virtual double Energy (const BaseVector & x, LocalHeap & lh) const = 0;

    /// returns the assembled matrix
    const BaseMatrix & GetMatrix () const { CheckMatrix(int(mats.Size())-1); return *mats.Last(); }
    const BaseMatrix & GetMatrix (int level) const { CheckMatrix(level); return *mats[level]; }
    // throws if no matrix is assembled on this level
    void CheckMatrix (int level) const;
    virtual void DeleteMatrix()
    {
      if(mats.Size())
        {
          mats.Last() = nullptr;   // DeleteLast does not destroy the entry
          mats.DeleteLast();
        }
    }
    /// returns the assembled matrix
    shared_ptr<BaseMatrix> GetMatrixPtr () const;

    // operator const BaseMatrix& () const { return GetMatrix(); }

    /// returns the assembled matrix on a given level
    shared_ptr<BaseMatrix> GetMatrixPtr (int level) const { return mats[level]; }

    BaseMatrix & GetMatrix ()  { CheckMatrix(int(mats.Size())-1); return *mats.Last(); }
    BaseMatrix & GetMatrix (int level)  { CheckMatrix(level); return *mats[level]; }

    /// reconstruct internal dofs from static condensation 
    /// -A_ii^{-1} A_ib
    virtual shared_ptr<BaseMatrix> GetHarmonicExtension () const = 0;

    /// modify rhs doue to static condensation.
    /// -A_bi A_ii^{-1} 
    /// stored only for non-symmetric biforms
    virtual shared_ptr<BaseMatrix> GetHarmonicExtensionTrans () const = 0;

    /// returns inverse of A_ii
    virtual shared_ptr<BaseMatrix> GetInnerSolve () const = 0;

    /// returns A_ii
    virtual shared_ptr<BaseMatrix> GetInnerMatrix () const = 0;

    /// is there a low-order biform ?
    bool HasLowOrderBilinearForm () const { return low_order_bilinear_form != NULL; }

    /// returns the low-order biform, if we can provide it ...
    virtual shared_ptr<BilinearForm> GetLowOrderBilinearForm() 
    {
      return low_order_bilinear_form;
    }


    /// use static condensation ?
    bool UsesEliminateInternal () const { return eliminate_internal; }

    /// use static condensation for hidden?
    bool UsesEliminateHidden () const { return eliminate_hidden; }

    /// stores the matrices for reconstructing internal dofs ?
    bool UsesKeepInternal () const { return keep_internal; }

    /// does it store Aii ?
    bool UsesStoreInner () const { return store_inner; }


    /// the finite element space
    // const FESpace & GetFESpace() const { return *fespace; }


    /// uses mixed spaces (non operational)
    bool MixedSpaces () const { return fespace2 != NULL; }
    /// interior skeleton terms need dgjumps on the spaces (matrix graph)
    void CheckDGCoupling () const;
    /// before an assembly loop: integrators are re-checked after a mesh change,
    /// the spaces' dof numbering is checked once per update
    void CheckBeforeAssemble () const;
  private:
    mutable size_t gate_meshstamp = 0;
  public:

    /// returns the second space (form mixed spaces)
    // const FESpace & GetFESpace2() const { return *fespace2; }

    /// the finite element space
    shared_ptr<FESpace> GetFESpace() const { return fespace; }
    /// the finite element test space
    shared_ptr<FESpace> GetFESpace2() const { return fespace2; }
    
    shared_ptr<FESpace> GetTrialSpace() const { return fespace; }
    shared_ptr<FESpace> GetTestSpace() const { return fespace2 ? fespace2 : fespace; }
    shared_ptr<FESpace> GetSpace(TrialOrTest kind) const { return (kind==TRIAL) ? GetTrialSpace() : GetTestSpace(); }
    ///
    int GetNLevels() const { return mats.Size(); }

    /// is the form symmetric ?
    bool IsSymmetric() const { return symmetric; }

    /// is the form symmetric and positive definite ?
    bool IsSPD() const { return spd; }

    ///
    virtual bool SymmetricStorage() const { return false; }

    /// don't assemble the matrix
    void SetNonAssemble (bool na = true) { nonassemble = na; }
    bool NonAssemble() const { return nonassemble; }

    ///
    void SetGalerkin (bool agalerkin = true) { galerkin = agalerkin; }

    ///
    void SetDiagonal (bool adiagonal = true) { diagonal = adiagonal; }

    ///
    void SetSymmetric (bool asymmetric = true) { symmetric = asymmetric; }

    ///
    void SetHermitean (bool ahermitean = true) { hermitean = ahermitean; }

    ///
    void SetMultiLevel (bool amultilevel = 1) { multilevel = amultilevel; }

    ///
    void SetTiming (bool at) { timing = at; }

    void SetEliminateInternal (bool eliminate) 
    { eliminate_internal = eliminate; }

    void SetEliminateHidden (bool eliminate) 
    { eliminate_hidden = eliminate; }

    void SetKeepInternal (bool keep)
    { keep_internal = keep; }

    void SetStoreInner (bool storei) 
    { store_inner = storei; }

    void SetPrint (bool ap);
    void SetPrintElmat (bool ap);
    void SetElmatEigenValues (bool ee);
    void SetCheckUnused (bool b);
    
    /// computes low-order matrices from fines matrix
    void GalerkinProjection ();

    /// reconstruct internal dofs
    virtual void ComputeInternal (BaseVector & u, const BaseVector & f, LocalHeap & lh) const = 0;

    /// modify rhs due to static condensation
    virtual void ModifyRHS (BaseVector & f) const = 0;
  

  
    /// add eps I to the assembled matrix
    void SetEpsRegularization(double val) { eps_regularization = val; }

    /// set matrix diagonal for unused dofs to this value
    void SetUnusedDiag (double val) { unuseddiag = val; }

    /// does it use Galerkin projection ?
    bool UseGalerkin () const { return galerkin; }

    /// biform object
    virtual string GetClassName () const
 override {
      return "BilinearForm";
    }

    /// prints report to file
    virtual void PrintReport (ostream & ost) const override;

    ///
    virtual Array<MemoryUsage> GetMemoryUsage () const override;

    /// creates a compatible vector
    virtual AutoVector CreateRowVector() const;
    virtual AutoVector CreateColVector() const;

    /// frees matrix 
    virtual void CleanUpLevel() { ; }

  protected:
    /// assemble matrix
    virtual void DoAssemble (LocalHeap & lh) = 0;
    void AssembleGF (LocalHeap & lh);
    void AssembleBDB (LocalHeap & lh, bool linear);
    void AssembleBDBFused (LocalHeap & lh, bool linear);    

    /// allocates (sparse) matrix data-structure
    virtual void AllocateMatrix () = 0;
    virtual void AllocateInternalMatrices () = 0;
  };



  


  /**
     We specify the scalar (double or Complex) of the biform.
   */
  template <class SCAL>
  class NGS_DLL_HEADER S_BilinearForm : public BilinearForm
  {
  protected:

    // have parallel wrapper for distributed meshes:
    shared_ptr<BaseMatrix> harmonicext;
    shared_ptr<BaseMatrix> harmonicexttrans; 
    shared_ptr<BaseMatrix> innersolve;
    shared_ptr<BaseMatrix> innermatrix;

    // local operators:
    ElementByElementMatrix<SCAL> *harmonicext_ptr, *harmonicexttrans_ptr, *innersolve_ptr, *innermatrix_ptr;

    // static condensation of the complete element matrix (in place), masks the inner dofs in dnums,
    // stores harmonic extension and inner solve, optionally condenses the linearform
    void CondenseElementMatrix (ElementId ei, FlatArray<DofId> dnums, FlatMatrix<SCAL> elmat,
                                bool condense_rhs, LocalHeap & lh);

    
    //data for mpi-facets; only has data if there are relevant integrators in the BLF!
    mutable bool have_mpi_facet_data = false;
    mutable Array<int> os_per;
    mutable Table<SCAL> send_table;
    mutable Table<SCAL> recv_table;
    
        
  public:
    ///
    using BilinearForm::BilinearForm;
    
    virtual ~S_BilinearForm();

    ///
    void AddMatrix1 (SCAL val, const BaseVector & x,
                    BaseVector & y, LocalHeap & lh) const;

    void AddMatrixGF (SCAL val, const BaseVector & x,
                      BaseVector & y, bool transpose, LocalHeap & lh) const;

    virtual void AddMatrix (double val, const BaseVector & x,
                           BaseVector & y, LocalHeap & lh) const override
    {
      x.Cumulate();
      y.Distribute();

      AddMatrix1 (val, x, y, lh);
    }

    virtual void AddMatrixTP (SCAL val, const BaseVector & x,
                             BaseVector & y, LocalHeap & lh) const;

    virtual void AddMatrix (Complex val, const BaseVector & x,
                           BaseVector & y, LocalHeap & lh) const override
    {
      x.Cumulate();
      y.Distribute();

      // AddMatrix1 (ConvertTo<SCAL> (val), x, y, lh);
      if constexpr (std::is_constructible<SCAL,Complex>())
        AddMatrix1 (SCAL(val), x, y, lh);
      else
        throw Exception("BilinearForm::AddMatrix(complex) called for real BilinearForm");
    }

    virtual void AddMatrixTrans (double val, const BaseVector & x,
                                 BaseVector & y, LocalHeap & lh) const override;

    virtual void LapackEigenSystem(FlatMatrix<SCAL> & elmat, LocalHeap & lh) const;
    // { ; }
  
    void ApplyLinearizedMatrixAdd1 (SCAL val,
				    const BaseVector & lin,
				    const BaseVector & x,
				    BaseVector & y, LocalHeap & lh) const;
  
    virtual void ApplyLinearizedMatrixAdd (double val,
					   const BaseVector & lin,
					   const BaseVector & x,
					   BaseVector & y, LocalHeap & lh) const override
    {
      lin.Cumulate();
      x.Cumulate();
      y.Distribute();

      ApplyLinearizedMatrixAdd1 (val, lin, x, y, lh);
    }
  
    virtual void ApplyLinearizedMatrixAdd (Complex val,
					   const BaseVector & lin,
					   const BaseVector & x,
					   BaseVector & y, LocalHeap & lh) const override
    {
      lin.Cumulate();
      x.Cumulate();
      y.Distribute();

      if constexpr (std::is_constructible<SCAL,Complex>())
        ApplyLinearizedMatrixAdd1 (SCAL(val), lin, x, y, lh);
      else
        throw Exception("BilinearForm::ApplyLinearizedMatrix(complex) called for real BilinearForm");
    }
  

    virtual double Energy (const BaseVector & x, LocalHeap & lh) const override;

    virtual void ComputeInternal (BaseVector & u, const BaseVector & f, LocalHeap & lh) const override;

    virtual void ModifyRHS (BaseVector & fd) const override;

    ///
    virtual void DoAssemble (LocalHeap & lh) override;
    virtual void Assemble_facetwise_skeleton_parts_VOL (size_t & gcnt, LocalHeap & lh, const BaseVector * lin = nullptr);
    ///
    // virtual void DoAssembleIndependent (BitArray & useddof, LocalHeap & lh);
    ///
    virtual void AssembleLinearization (const BaseVector & lin,
					LocalHeap & lh, 
					bool reallocate = 0) override;
    ///
    virtual void AddElementMatrix (FlatArray<int> dnums1,
                                   FlatArray<int> dnums2,
                                   BareSliceMatrix<SCAL> elmat,
				   ElementId id, bool addatomic,
				   LocalHeap & lh) = 0;

    // elmat: the complete element matrix of el in its local basis, call once per element.
    // transform, static condensation, add to matrix and preconditioners, mark used dofs
    void AddElementMatrix (const FESpace::Element & el, FlatMatrix<SCAL> elmat,
                           bool condense_rhs, LocalHeap & lh);

    // mixed forms: elmat (test x trial) in the local bases, transformed and added
    void AddElementMatrix (const FESpace::Element & el_test, const FESpace::Element & el_trial,
                           FlatMatrix<SCAL> elmat, LocalHeap & lh);


    virtual void AddDiagElementMatrix (FlatArray<int> dnums1,
                                       FlatVector<SCAL> diag,
				       bool inner_element, int elnr,
				       LocalHeap & lh);


    shared_ptr<BaseMatrix> GetHarmonicExtension () const override
    { 
      return harmonicext; 
    }
    ///  
    shared_ptr<BaseMatrix> GetHarmonicExtensionTrans () const override
    { 
      return harmonicexttrans; 
    }
    ///  
    shared_ptr<BaseMatrix> GetInnerSolve () const override
    { 
      return innersolve; 
    }
    ///  
    shared_ptr<BaseMatrix> GetInnerMatrix () const override
    { 
      return innermatrix; 
    }

    virtual void AllocateInternalMatrices () override;

    /// also releases the matrices of the static condensation
    void DeleteMatrix () override
    {
      BilinearForm::DeleteMatrix();
      harmonicext = nullptr;
      harmonicexttrans = nullptr;
      innersolve = nullptr;
      innermatrix = nullptr;
      harmonicext_ptr = harmonicexttrans_ptr = innersolve_ptr = innermatrix_ptr = nullptr;
    }
  };



  template <class TM, class TV = typename mat_traits<TM>::TV_COL>
  class NGS_DLL_HEADER T_BilinearForm : public S_BilinearForm<typename mat_traits<TM>::TSCAL>
  {
  public:
    typedef typename mat_traits<TM>::TSCAL TSCAL;
    typedef TV TV_COL;
    typedef SparseMatrix<TM> TMATRIX;
    shared_ptr<TMATRIX> mymatrix;
  protected:

  public:
    using S_BilinearForm<TSCAL> :: S_BilinearForm;
    ///
    virtual ~T_BilinearForm () { };

    ///
    virtual shared_ptr<BilinearForm> GetLowOrderBilinearForm() override;

    virtual void AllocateMatrix () override;
    void DeleteMatrix () override { S_BilinearForm<TSCAL>::DeleteMatrix(); mymatrix = nullptr; }

    ///
    virtual void CleanUpLevel() override;

    ///
    virtual void AddElementMatrix (FlatArray<int> dnums1,
				   FlatArray<int> dnums2,
				   BareSliceMatrix<TSCAL> elmat,
				   ElementId id, bool addatomic, 
				   LocalHeap & lh) override;
  };






  template <class TM, class TV = typename mat_traits<TM>::TV_COL>
  class NGS_DLL_HEADER T_BilinearFormSymmetric : public S_BilinearForm<typename mat_traits<TM>::TSCAL>
  {

  public:
    typedef typename mat_traits<TM>::TSCAL TSCAL;
    typedef TV TV_COL;
    typedef SparseMatrixSymmetric<TM> TMATRIX;
    shared_ptr<TMATRIX> mymatrix;    
  protected:
    

  public:
    T_BilinearFormSymmetric (shared_ptr<FESpace> afespace, const string & aname,
			     const Flags & flags);
    virtual ~T_BilinearFormSymmetric () override;

    virtual void AllocateMatrix () override;
    void DeleteMatrix () override { S_BilinearForm<TSCAL>::DeleteMatrix(); mymatrix = nullptr; }
    virtual void CleanUpLevel() override;
    virtual shared_ptr<BilinearForm> GetLowOrderBilinearForm() override;
    
    virtual void AddElementMatrix (FlatArray<int> dnums1,
				   FlatArray<int> dnums2,
                                   BareSliceMatrix<TSCAL> elmat,
				   ElementId id, bool addatomic, 
				   LocalHeap & lh) override;

    virtual bool SymmetricStorage() const override { return true; }
    virtual void LapackEigenSystem(FlatMatrix<TSCAL> & elmat, LocalHeap & lh) const override;
  };



  template <class TSCAL>
  class NGS_DLL_HEADER T_BilinearFormDynBlocks : public S_BilinearForm<TSCAL>
  {
  public:
    typedef SparseBlockMatrix<TSCAL> TMATRIX;
    shared_ptr<TMATRIX> mymatrix;
    size_t blockheight, blockwidth;
  protected:

  public:
    T_BilinearFormDynBlocks (shared_ptr<FESpace> afespace, 
                             const string & aname, const Flags & flags)
      : S_BilinearForm<TSCAL> (afespace, aname, flags),
      blockheight(afespace->GetDimension()),
      blockwidth(afespace->GetDimension()) { } 
    
    T_BilinearFormDynBlocks (shared_ptr<FESpace> afespace, 
                             shared_ptr<FESpace> afespace2,
                             const string & aname, const Flags & flags)
      : S_BilinearForm<TSCAL> (afespace, afespace2, aname, flags),
      blockheight(afespace2->GetDimension()),
      blockwidth(afespace->GetDimension()) { } 
    
    virtual ~T_BilinearFormDynBlocks () { };

    virtual shared_ptr<BilinearForm> GetLowOrderBilinearForm() override;

    virtual void AllocateMatrix () override;
    void DeleteMatrix () override { S_BilinearForm<TSCAL>::DeleteMatrix(); mymatrix = nullptr; }

    virtual void CleanUpLevel() override;

    virtual void AddElementMatrix (FlatArray<int> dnums1,
				   FlatArray<int> dnums2,
				   BareSliceMatrix<TSCAL> elmat,
				   ElementId id, bool addatomic, 
				   LocalHeap & lh) override;
  };






  

  template <class TSCAL>
  class NGS_DLL_HEADER S_BilinearFormNonAssemble : public S_BilinearForm<TSCAL>
  {
  public:
    S_BilinearFormNonAssemble (shared_ptr<FESpace> afespace, const string & aname,
                               const Flags & flags);
    S_BilinearFormNonAssemble (shared_ptr<FESpace> afespace, shared_ptr<FESpace> afespace2,
                               const string & aname, const Flags & flags);
    // virtual ~T_BilinearFormSymmetric ();

    virtual void AllocateMatrix () override { cout << "S_BilinearFormNonAssemble :: Allocate: nothing to do" << endl; }
    virtual void CleanUpLevel() override { ; } 

    virtual void AddElementMatrix (FlatArray<int> dnums1,
				   FlatArray<int> dnums2,
                                   BareSliceMatrix<TSCAL> elmat,
				   ElementId id, bool addatomic,
				   LocalHeap & lh)
 override {
      throw Exception ("AddElementMatrix for non-assemble biform called");
    }

    virtual bool SymmetricStorage() const override { return true; }

    virtual void LapackEigenSystem(FlatMatrix<TSCAL> & elmat, LocalHeap & lh) const
 override { cout << "no eigensystem available" << endl; }
  };







  class ComponentBilinearForm : public BilinearForm
  {
    shared_ptr<BilinearForm> base_blf;
    int comp; // , ncomp;
  public:
    ComponentBilinearForm (shared_ptr<BilinearForm> abase_blf, int acomp, int ancomp);
    virtual BilinearForm & AddIntegrator (shared_ptr<BilinearFormIntegrator> bfi) override;

    virtual void Assemble (LocalHeap & lh) { cerr << "comp - assemble is illegal" << endl; }

    virtual void AssembleLinearization (const BaseVector & lin,
					LocalHeap & lh, 
					bool reallocate = 0) 
 override { throw Exception ("comp-bf - AssembleLinearization is illegal"); }

    virtual void AddMatrix (double val, const BaseVector & x,
			    BaseVector & y, LocalHeap & lh) const
 override { throw Exception ("comp-bf - AddMatrix is illegal"); }

    virtual void AddMatrix (Complex val, const BaseVector & x,
			    BaseVector & y, LocalHeap & lh) const
 override { throw Exception ("comp-bf - AddMatrix is illegal"); }

    virtual void AddMatrixTrans (double val, const BaseVector & x,
                                 BaseVector & y, LocalHeap & lh) const
 override { throw Exception ("comp-bf - AddMatrixTrans is illegal"); }
    
    virtual void ApplyLinearizedMatrixAdd (double val,
					   const BaseVector & lin,
					   const BaseVector & x,
					   BaseVector & y, LocalHeap & lh) const 
 override { throw Exception ("comp-bf - AddMatrix is illegal"); }

    virtual void ApplyLinearizedMatrixAdd (Complex val,
					   const BaseVector & lin,
					   const BaseVector & x,
					   BaseVector & y, LocalHeap & lh) const 
 override { throw Exception ("comp-bf - AddMatrix is illegal"); }

    virtual shared_ptr<BaseMatrix> GetHarmonicExtension () const 
 override { throw Exception ("comp-bf - GetHarmonicExt is illegal"); }

    virtual shared_ptr<BaseMatrix> GetHarmonicExtensionTrans () const
 override { throw Exception ("comp-bf - GetHarmonicExtTrans is illegal"); } 
    virtual shared_ptr<BaseMatrix> GetInnerSolve () const 
 override { throw Exception ("comp-bf - GetInnerSolve is illegal"); } 
    virtual shared_ptr<BaseMatrix> GetInnerMatrix () const
 override { throw Exception ("comp-bf - GetInnerMatrix is illegal"); } 
    virtual void ComputeInternal (BaseVector & u, const BaseVector & f, LocalHeap & lh) const
 override { throw Exception ("comp-bf - ComputeInternal is illegal"); } 
    virtual void ModifyRHS (BaseVector & f) const 
 override { throw Exception ("comp-bf - ModifyRHS is illegal"); } 
    virtual AutoVector CreateRowVector() const 
 override { throw Exception ("comp-bf - CreateRowVector is illegal"); } 
    virtual AutoVector CreateColVector() const 
 override { throw Exception ("comp-bf - CreateColVector is illegal"); } 
    virtual void DoAssemble (LocalHeap & lh) 
 override { throw Exception ("comp-bf - DoAssemble is illegal"); } 
    virtual void AllocateMatrix ()
 override { throw Exception ("comp-bf - AllocateMatrix is illegal"); } 
    virtual void AllocateInternalMatrices ()
 override { throw Exception ("comp-bf - AllocateInternalMatrices is illegal"); } 
    virtual double Energy (const BaseVector & x, LocalHeap & lh) const 
 override { throw Exception ("comp-bf - Energy is illegal"); } 

    /*
    virtual shared_ptr<BaseVector> GetVectorPtr() const
    { throw Exception ("comp - GetVectorPtr is illegal"); }
    virtual BaseVector & GetVector () const 
    { throw Exception ("comp - GetVector is illegal"); }
    */
  };






  /**
     Allocates a bilinearform.
     Some flags are:
     -symmetric   ... assembles a symmetric matrix
   */
  extern NGS_DLL_HEADER shared_ptr<BilinearForm> CreateBilinearForm (shared_ptr<FESpace> space,
                                                                     const string & name,
                                                                     const Flags & flags);

  extern NGS_DLL_HEADER shared_ptr<BilinearForm> CreateBilinearForm (shared_ptr<FESpace> space,
                                                                     shared_ptr<FESpace> space2,
                                                                     const string & name,
                                                                     const Flags & flags);



  /**
     This objects provide the bilinear-form application as matrix vector product.
     If the bilinearform is indeed non-linear in the first argumen, the operator*
     will perform the non-linear operator application.
   */
  class NGS_DLL_HEADER BilinearFormApplication : public BaseMatrix
  {
  protected:
    ///
    shared_ptr<BilinearForm> bf;
    LocalHeap & lh;
  public:
    ///
    BilinearFormApplication (shared_ptr<BilinearForm> abf, LocalHeap & alh);

    virtual bool IsComplex() const override
    {
      return bf->GetFESpace()->IsComplex();
    }
    
    ///
    virtual void Mult (const BaseVector & v, BaseVector & prod) const override;
    ///
    virtual void MultAdd (double val, const BaseVector & v, BaseVector & prod) const override;
    ///
    virtual void MultAdd (Complex val, const BaseVector & v, BaseVector & prod) const override;
    ///
    virtual void MultTransAdd (double val, const BaseVector & v, BaseVector & prod) const override;
    
    virtual AutoVector CreateVector () const override;
    VecFormat RowFormat () const override;
    VecFormat ColFormat () const override;
    
    ///
    virtual int VHeight() const override
    {
      if (bf->GetFESpace2())
        return bf->GetFESpace2()->GetNDof();         
      return bf->GetFESpace()->GetNDof(); 
    }
    ///
    virtual int VWidth() const override
    {
      return bf->GetFESpace()->GetNDof(); 
    }
  };

  /**
     Applies the matrix-vector product of linearized matrix.
     Linearization point is given in the constructor
   */
  class NGS_DLL_HEADER LinearizedBilinearFormApplication : public BilinearFormApplication 
  {
  protected:
    const BaseVector * veclin;

  public:
    ///
    LinearizedBilinearFormApplication (shared_ptr<BilinearForm> abf,
				       const BaseVector * aveclin,
                                       LocalHeap & alh);

    ///
    virtual void Mult (const BaseVector & v, BaseVector & prod) const override;
    ///
    virtual void MultAdd (double val, const BaseVector & v, BaseVector & prod) const override;
    ///
    virtual void MultAdd (Complex val, const BaseVector & v, BaseVector & prod) const override;
  };


  // template <int DIM_ELEMENT, int DIM_SPACE>
  class ApplyIntegrationPoints : public BaseMatrix
  {
    Array<shared_ptr<CoefficientFunction>> coefs;
    Array<ProxyFunction*> trialproxies;
    Array<CoefficientFunction*> input_coefs;
    Array<int> input_coef_offset;
    int dim_coef = 0;
    Matrix<double> coef_values;
    bool needs_element_index = false;
    Array<int> element_index;

    typedef void (*lib_function)(size_t nip, double * input, size_t dist_input,
                                 double * output, size_t dist_output,
                                 size_t dist, double * points, double * normals,
                                 double * coef_input, int * elidx);

    shared_ptr<SharedLibrary> library;
    lib_function compiled_function = nullptr;
    
    size_t dimx, dimy;
    size_t nip;
    Matrix<double> points;
    Matrix<double> normals;
    
  public:
    ApplyIntegrationPoints (Array<shared_ptr<CoefficientFunction>> acoefs,
                            const Array<ProxyFunction*> & atrialproxies,
                            Matrix<double> apoints, Matrix<double> anormals,
                            size_t adimx, size_t adimy, size_t anip);
    
    VecFormat RowFormat () const override;
    VecFormat ColFormat () const override;
    
    virtual int VHeight() const override { return nip*dimy; }
    virtual int VWidth() const override { return nip*dimx; }
    
    virtual void Mult (const BaseVector & x, BaseVector & y) const override;

    const Array<shared_ptr<CoefficientFunction>> & GetCFs() const { return coefs; } 
    const Array<ProxyFunction*> & GetTrialProxies() const { return trialproxies; }
    size_t GetDimX() const { return dimx; }
    size_t GetDimY() const { return dimy; }
    size_t GetNIP() const { return nip; }

    FlatMatrix<double> GetPoints() const { return points; }
    FlatMatrix<double> GetNormals() const { return normals; }

    const Array<CoefficientFunction*> & GetInputCoefs() const { return input_coefs; }
    const Array<int> & GetInputCoefOffset() const { return input_coef_offset; }
    int GetDimCoef() const { return dim_coef; }
    void SetCoefValues (Matrix<double> acoef_values) { coef_values = std::move(acoef_values); }
    FlatMatrix<double> GetCoefValues() const { return coef_values; }

    bool NeedsElementIndex() const { return needs_element_index; }
    void SetElementIndex (Array<int> aelement_index) { element_index = std::move(aelement_index); }
    FlatArray<int> GetElementIndex() const { return element_index; }
  };


  /*
    forall all el:
    
    val(i,j) = B(k,i,j) * x[dofx[el,k]   ... j ip, i component, k locdofs
    
   */
  
  class MatrixFreeBTDTB : public BaseMatrix
  {
  public:
    shared_ptr<BaseMatrix> CreateDeviceMatrix () const override;

    size_t height, width;
    shared_ptr<CoefficientFunction> cf;   // the form
    // owned copies: the pointers stay valid while cf (the form) is alive,
    // the integrator that handed them over need not be
    Array<ProxyFunction*> trial_proxies;
    Array<ProxyFunction*> test_proxies;

    Array<size_t> elnums;
    Table<DofId> dofx;
    Table<DofId> dofy;
    Tensor<3> Bx;  // locdofs, dim, nip
    Tensor<3> By;  // locdofs, dim, nip
    Vector<> weights;  // ref-element intweights
    Array<shared_ptr<DifferentialOperator>> diffopsx, diffopsy;  // computing T
    Tensor<4> D; // element, dimy, dimx, nip
    Tensor<4> Jacobi; // element, dimr, dims, nip
    // element-boundary integrals: facet of each integration point, and the
    // reference normal per facet (nfacets x dim); both empty for volume integrals
    Array<int> facetnr;
    Matrix<> normals_ref;
    Array<int> domains;
    // element geometry as coefficients of an L2 (Dubiner) basis of order
    // geo_order (1 for straight, the mesh curve order for curved elements):
    // geocoefs(el, node, coordinate), Bgeo(node, refdir, ip) its gradients at
    // the integration points; F = sum_node geocoefs (x) Bgeo
    int geo_order = 1;
    bool affine = true;   // constant Jacobian, no second derivatives of the mapping
    Tensor<3> geocoefs;
    Tensor<3> Bgeo;
    Matrix<> Sgeo;    // (node, ip) basis values, x(ip) = sum_node geocoefs Sgeo
    Tensor<3> DDgeo;  // (node, refdir pair a*dims+b, ip) second derivatives; empty when affine
    MatFreeOptions opts;
    Array<IntRange> ranges_x, ranges_xref, ranges_y, ranges_yref;
    Array<Code> physics;    // code for d_form / d_test
    Array<shared_ptr<CoefficientFunction>> physics_cfs;  // d_form / d_test, host evaluation
    static constexpr int SW = 4*SIMD<double>::Size();    
    shared_ptr<SharedLibrary> library;

    
    typedef void (*lib_function)(double s, FlatVector<> fx, FlatVector<> fy,
                                 FlatTable<int>, FlatTable<int>, FlatTensor<4> Jacobi,
                                 FlatVector<double>, size_t numels);
    
    lib_function compiled_function = nullptr;
    
    // element geometry stored as VectorH1 ? 
    MatrixFreeBTDTB (shared_ptr<CoefficientFunction> aform,
                     const Array<ProxyFunction*>& atrial_proxies,
                     const Array<ProxyFunction*>& atest_proxies,
                     size_t h, size_t w,
                     Array<size_t> _elnums,
                     Table<DofId> _dofx, Table<DofId> _dofy,
                     Tensor<3> _Bx,  // locdofs, dim, nip
                     Tensor<3> _By,  // locdofs, dim, nip
                     // IntegrationRule _ir,
                     Vector<> _weights,  // ref-element intweights
                     Array<shared_ptr<DifferentialOperator>> diffopsx,
                     Array<shared_ptr<DifferentialOperator>> diffopsy,
                     Tensor<4> _D, // element, nip, dimy, dimx;
                     Tensor<4> _Jacobi,
                     MatFreeOptions _opts);

    VecFormat RowFormat () const override;
    VecFormat ColFormat () const override;

    int VHeight() const override { return height; }
    int VWidth() const override { return width; }
    
    virtual void MultAdd (double s, const BaseVector & x, BaseVector & y) const override;
  };
  
}

#endif
