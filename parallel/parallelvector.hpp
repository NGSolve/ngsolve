#ifndef FILE_NGS_PARALLELVECTOR
#define FILE_NGS_PARALLELVECTOR

/* ************************************************************************/
/* File:   parallelvector.hpp                                             */
/* Author: Astrid Sinwel, Joachim Schoeberl                               */
/* Date:   2007,2011                                                      */
/* ************************************************************************/

#include <vvector.hpp>
#include <multivector.hpp>
#include <paralleldofs.hpp>

namespace ngla
{
  
  // parallel part of a distributed vector, T_ParallelBaseVector<BASE> combines it with a BaseVector
  class NGS_DLL_HEADER ParallelBaseVector
  {
  protected:
    mutable PARALLEL_STATUS status;
    shared_ptr<ParallelDofs> paralleldofs;    
    shared_ptr<BaseVector> local_vec;
    
    mutable NgMPI_Requests sreqs;
    mutable NgMPI_Requests rreqs;

  public:
    ParallelBaseVector ()
    { ; }
    virtual ~ParallelBaseVector ()
    { ; }

    virtual PARALLEL_STATUS Status () const { return status; }

    virtual void SetStatus ( PARALLEL_STATUS astatus ) const  
    {
      status = astatus;
    }

    virtual shared_ptr<ParallelDofs> GetParallelDofs () const
    {
      return paralleldofs; 
    }
    
    virtual bool IsParallelVector () const
    {
      return (this->Status() != NOT_PARALLEL);
    }

    void PrintStatus ( ostream & ost ) const;

    virtual BaseVector & GetBaseVector () = 0;
    virtual const BaseVector & GetBaseVector () const = 0;

    // implemented by T_ParallelBaseVector
    virtual shared_ptr<BaseVector> GetLocalVector () const = 0;
    virtual void Cumulate () const = 0;
    virtual void Distribute () const = 0;
    virtual PARALLEL_STATUS GetParallelStatus () const = 0;
    virtual void SetParallelStatus (PARALLEL_STATUS stat) const = 0;

    virtual NgMPI_Request ISend ( int dest ) const = 0;
    virtual NgMPI_Request IRecvVec ( int dest ) = 0;
    virtual void AddRecvValues( int sender ) = 0;
    virtual void SetParallelDofs (shared_ptr<ParallelDofs> aparalleldofs) = 0;
  };


  template <class BASE>
  class NGS_DLL_HEADER T_ParallelBaseVector : public BASE, public ParallelBaseVector
  {
  public:
    using BASE::BASE;
    using BASE::operator=;
    using BASE::SetScalar;
    using BASE::Set;
    using BASE::Add;

    BaseVector & GetBaseVector () override { return *this; }
    const BaseVector & GetBaseVector () const override { return *this; }

    PARALLEL_STATUS GetParallelStatus () const override { return Status(); }
    void SetParallelStatus (PARALLEL_STATUS stat) const override { SetStatus (stat); }
    optional<NgMPI_Comm> GetCommunicator() const override
    {
      if (paralleldofs)
        return paralleldofs->GetCommunicator();
      else
        return nullopt;
    }
    shared_ptr<BaseVector> GetLocalVector () const override
    { return local_vec; }

    BaseVector & SetScalar (double scal) override;
    BaseVector & SetScalar (Complex scal) override;
    void SetZero () override;

    BaseVector & Set (double scal, const BaseVector & v) override;
    BaseVector & Set (Complex scal, const BaseVector & v) override;

    BaseVector & Add (double scal, const BaseVector & v) override;
    BaseVector & Add (Complex scal, const BaseVector & v) override;

    void Cumulate () const override;
    void Distribute () const override = 0;
    NgMPI_Request ISend ( int dest ) const override;
  };

  extern template class T_ParallelBaseVector<BaseVector>;
  extern template class T_ParallelBaseVector<S_BaseVectorPtr<double>>;
  extern template class T_ParallelBaseVector<S_BaseVectorPtr<float>>;
  extern template class T_ParallelBaseVector<S_BaseVectorPtr<Complex>>;


  inline ParallelBaseVector * dynamic_cast_ParallelBaseVector (BaseVector * x)
  {
    // cout << "my dynamic * cast" << endl;
    AutoVector * ax = dynamic_cast<AutoVector*> (x);
    if (ax)
      return dynamic_cast<ParallelBaseVector*> (&**ax);
    return dynamic_cast<ParallelBaseVector*> (x);
  }

  inline const ParallelBaseVector * dynamic_cast_ParallelBaseVector (const BaseVector * x)
  {
    // cout << "my dynamic const * cast" << endl;
    const AutoVector * ax = dynamic_cast<const AutoVector*> (x);
    if (ax)
      { 
        // cout << "is an autovector" << endl; 
        return dynamic_cast<const ParallelBaseVector*> (&**ax);
      }
    return dynamic_cast<const ParallelBaseVector*> (x);
  }

  inline ParallelBaseVector & dynamic_cast_ParallelBaseVector (BaseVector & x)
  {
    // cout << "my dynamic cast" << endl;
    AutoVector * ax = dynamic_cast<AutoVector*> (&x);
    if (ax)
      return dynamic_cast<ParallelBaseVector&> (**ax);
    return dynamic_cast<ParallelBaseVector&> (x);
  }

  inline const ParallelBaseVector & dynamic_cast_ParallelBaseVector (const BaseVector & x)
  {
    // cout << "my dynamic cast" << endl;
    const AutoVector * ax = dynamic_cast<const AutoVector*> (&x);
    if (ax)
      return dynamic_cast<const ParallelBaseVector&> (**ax);
    return dynamic_cast<const ParallelBaseVector&> (x);
  }






  
  template <class SCAL>
  class NGS_DLL_HEADER S_ParallelBaseVectorPtr : public T_ParallelBaseVector<S_BaseVectorPtr<SCAL>>
  {
  protected:
    typedef SCAL TSCAL;
    using ParallelBaseVector :: status;
    using ParallelBaseVector :: paralleldofs;

    using ParallelBaseVector :: sreqs;
    using ParallelBaseVector :: rreqs;

    Table<SCAL> recvvalues;

    using S_BaseVectorPtr<TSCAL> :: pdata;
    using ParallelBaseVector :: local_vec;

  public:
    S_ParallelBaseVectorPtr (int as, int aes, void * adata, shared_ptr<ParallelDofs> apd, PARALLEL_STATUS stat) throw();
    S_ParallelBaseVectorPtr (int as, int aes, shared_ptr<ParallelDofs> apd, PARALLEL_STATUS stat) throw();

    virtual ~S_ParallelBaseVectorPtr ();

    using S_BaseVector<SCAL>::InnerProduct;
    SCAL InnerProduct (const BaseVector & v2, bool conjugate = false) const override;
    virtual void SetParallelDofs (shared_ptr<ParallelDofs> aparalleldofs) override; 

    virtual void Distribute() const override;
    virtual ostream & Print (ostream & ost) const override;
    virtual AutoVector Range (T_Range<size_t> range) const override;
    virtual AutoVector Range (DofRange range) const override;
    
    virtual NgMPI_Request IRecvVec ( int dest ) override;
    // virtual void  RecvVec ( int dest );
    virtual void AddRecvValues( int sender ) override;
    virtual AutoVector CreateVector () const override;
    virtual VecFormat GetFormat () const override
    {
      auto f = BaseVector::GetFormat();
      f.pardofs = paralleldofs;
      f.parstatus = status;
      return f;
    }
    virtual unique_ptr<MultiVector> CreateMultiVector (size_t cnt) const override;
    
    virtual double L2Norm () const override;
  };
 



  template <typename T = double>
  class ParallelVVector : // public VVector<T>, 
			  public S_ParallelBaseVectorPtr<typename mat_traits<T>::TSCAL>
  {
    typedef typename mat_traits<T>::TSCAL TSCAL;
    enum { ES = sizeof(T) / sizeof(TSCAL) };

    using S_BaseVectorPtr<TSCAL> :: pdata;
    using ParallelBaseVector :: local_vec;

  public:
    [[deprecated("too much info, use ParallelVVector(pardofs) instead")]]
    explicit ParallelVVector (int as, shared_ptr<ParallelDofs> aparalleldofs,
			      PARALLEL_STATUS astatus = CUMULATED)
    : S_ParallelBaseVectorPtr<TSCAL> (as, ES, aparalleldofs, astatus)
    { local_vec = make_shared<VFlatVector<T>>(as, (T*)pdata); }

    explicit ParallelVVector (shared_ptr<ParallelDofs> aparalleldofs,
			      PARALLEL_STATUS astatus = CUMULATED)
      : S_ParallelBaseVectorPtr<TSCAL> (aparalleldofs->GetNDofLocal(), ES, aparalleldofs, astatus)
    { local_vec = make_shared<VFlatVector<T>>(aparalleldofs->GetNDofLocal(), (T*)pdata); }


    virtual ~ParallelVVector() throw()
    { ; }
  };


  template <typename T = double>
  class ParallelVFlatVector : public S_ParallelBaseVectorPtr<typename mat_traits<T>::TSCAL>
  {
    typedef typename mat_traits<T>::TSCAL TSCAL;
    enum { ES = sizeof(T) / sizeof(TSCAL) };

    using S_BaseVectorPtr<TSCAL> :: pdata;
    using ParallelBaseVector :: local_vec;

  public:
    explicit ParallelVFlatVector (int as, T * adata, 
				  shared_ptr<ParallelDofs> aparalleldofs, 
				  PARALLEL_STATUS astatus)
    : S_ParallelBaseVectorPtr<TSCAL> (as, ES, (void*)adata, aparalleldofs, astatus)
    { local_vec = make_shared<VFlatVector<T>>(aparalleldofs->GetNDofLocal(), (T*)pdata); }

    explicit ParallelVFlatVector ()
    : S_ParallelBaseVectorPtr<TSCAL> (0, ES, nullptr, nullptr, NOT_PARALLEL)
    { local_vec = make_shared<VFlatVector<T>>(0, nullptr); }

    using BaseVector::FV;

    FlatVector<T> FV () const throw()
    {
      return FlatVector<T> (this->size, (T*)this->pdata);
    }

    T & operator() (size_t i) const
    {
      return static_cast<T*> (static_cast<void*> (this->pdata))[i];
    }
      
    virtual ~ParallelVFlatVector() throw()
    { ; }
  };



  extern AutoVector CreateParallelVector (shared_ptr<ParallelDofs> pardofs, PARALLEL_STATUS status);
  
}

#endif
