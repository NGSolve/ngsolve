#ifndef FILE_HDIVHOFE_
#define FILE_HDIVHOFE_ 

/*********************************************************************/
/* File:   hdivhofe.hpp                                              */
/* Author: A. Becirovic, S. Zaglmayr, J. Schoeberl                   */
/* Date:   15. Feb. 2003                                             */
/*********************************************************************/


#include "thdivfe.hpp"
#include "recursive_pol.hpp"
#include "recursive_pol_trig.hpp"
#include "hdivfe_utils.hpp"
#include "dualinverse.hpp"


namespace ngfem
{

  // interior dof counts, (p0,p1,p2) = order_inner; the facet fns and the div-free
  // part are the same with/without RT, the div part maps onto L2(p-1), with RT onto L2(p)
  namespace hdiv_ndof
  {
    inline int DimP2 (int q) { return q >= 0 ? (q+1)*(q+2)/2 : 0; }
    inline int DimP3 (int q) { return q >= 0 ? (q+1)*(q+2)*(q+3)/6 : 0; }

    template <typename TP>
    inline int DivFree (ELEMENT_TYPE et, TP p)
    {
      switch (et)
        {
        case ET_TRIG: return p[0] > 1 ? p[0]*(p[0]-1)/2 : 0;
        case ET_QUAD: return max(p[0],0) * max(p[1],0);
        case ET_TET: return p[0] > 1 ? p[0]*(p[0]+1)*(p[0]-1)/3 + p[0]*(p[0]-1)/2 : 0;
        case ET_PRISM:
          if (p[0] < 1 || p[2] < 1) return 0;
          return (p[0]-1)*p[0]/2*(p[2]+1) + (DimP2(p[0])-1)*p[2];
        case ET_HEX:
          return 2*p[0]*p[1]*p[2] + p[0]*p[1] + p[0]*p[2] + p[1]*p[2];
        case ET_PYRAMID:
          return p[0] >= 1 ? p[0]*p[0] + 2*( (p[0]-1)*p[0]*(p[0]+1)/3 + p[0] ) : 0;
        default: return 0;
        }
    }

    // = dim L2(q) - 1
    template <typename TP>
    inline int Div (ELEMENT_TYPE et, TP p, bool RT)
    {
      // q = order of the divergence space
      auto q = [&](int i) { return max(int(p[i]) - (RT ? 0 : 1), 0); };
      switch (et)
        {
        case ET_TRIG: return DimP2(q(0))-1;
        case ET_QUAD: return q(0)*q(1) + q(0) + q(1);
        case ET_TET: return DimP3(q(0))-1;
        case ET_PRISM:
          if (p[0] < 1 || p[2] < 1) return 0;
          return DimP2(q(0))*(q(2)+1) - 1;
        case ET_HEX:
          return q(0)*q(1)*q(2) + q(0)*q(1) + q(0)*q(2) + q(1)*q(2) + q(0) + q(1) + q(2);
        case ET_PYRAMID: return (q(0)+1)*(q(0)+2)*(2*q(0)+3)/6 - 1;
        default: return 0;
        }
    }

    template <typename TP>
    inline int Inner (ELEMENT_TYPE et, TP p, bool RT, bool hodivfree)
    {
      return DivFree(et, p) + (hodivfree ? 0 : Div(et, p, RT));
    }

    // per element type flag, e.g. "hexRT"
    inline string RTFlagName (ELEMENT_TYPE et)
    {
      string name = ElementTopology::GetElementName(et);
      std::transform(name.begin(), name.end(), name.begin(), ::tolower);
      return name + "RT";
    }

    // RT per element type: "<et>RT" flag, else "RT" flag,
    // else RT on tensor product elements (quad, prism, hex) only
    inline void SetupRT (const Flags & flags, int order, bool * et_RT)
    {
      xbool rt = flags.GetDefineFlagX("RT");
      for (auto et : { ET_SEGM, ET_TRIG, ET_QUAD, ET_TET, ET_PYRAMID, ET_PRISM, ET_HEX })
        {
          xbool etrt = flags.GetDefineFlagX(RTFlagName(et));
          bool tensor = et == ET_QUAD || et == ET_PRISM || et == ET_HEX;
          et_RT[et] = !etrt.IsMaybe() ? etrt.IsTrue()
            : !rt.IsMaybe() ? rt.IsTrue() : tensor;
          if (order == 0) et_RT[et] = true;
        }
    }
  }

  template <int D>
  class HDivHighOrderNormalFiniteElement : public HDivNormalFiniteElement<D>
  {
  protected:
    IVec<D> order_inner;    
  public:
    ///
    HDivHighOrderNormalFiniteElement ()
      : HDivNormalFiniteElement<D> (-1, -1) { ; } 

    void SetOrderInner (int oi) { order_inner = oi; }
    void SetOrderInner (IVec<D> oi) { order_inner = oi; }
    
    virtual void ComputeNDof () = 0;
  };


  
  template <typename FEL, ELEMENT_TYPE ET>
  class T_HDivHighOrderNormalFiniteElement 
    : public HDivHighOrderNormalFiniteElement<ET_trait<ET>::DIM>,
      public VertexOrientedFE<ET>
  {
  protected:
    typedef T_HDivFiniteElement<HDivHighOrderNormalFiniteElement <ET>, ET >  BASE;    
    enum { DIM = ET_trait<ET>::DIM };
    using VertexOrientedFE<ET>::vnums;
    using VertexOrientedFE<ET>::GetVertexOrientedFace;
  public:
    using VertexOrientedFE<ET>::SetVertexNumbers;    
    T_HDivHighOrderNormalFiniteElement * SetVertexNumbers (FlatArray<int> vnums) override
    { VertexOrientedFE<ELEMENT_TYPE(ET)>::SetVertexNumbers(vnums); return this; }  

    
    T_HDivHighOrderNormalFiniteElement ()
    {
      for (int i = 0; i < ET_trait<ET>::N_VERTEX; i++)
        vnums[i] = i;
    }

    virtual ELEMENT_TYPE ElementType() const override{ return ET; }

    int EdgeOrientation (int enr) const
    {
      const EDGE * edges = ElementTopology::GetEdges (this->ElementType());
      return (vnums[edges[enr][1]] > vnums[edges[enr][0]]) ? 1 : -1;
    }

    virtual void CalcShape (const IntegrationPoint & ip,
                            FlatVector<> shape) const override
    {
      TIP<DIM,double> tip = ip;
      static_cast<const FEL*> (this) -> T_CalcShape (tip, shape);
    }

    virtual void CalcMappedShape (const BaseMappedIntegrationPoint & bmip,
                                  SliceMatrix<> shape) const override
    {
      auto mip = static_cast<const MappedIntegrationPoint<DIM,DIM+1>&>(bmip);
      auto scaled_nv = (1.0/mip.GetJacobiDet())*mip.GetNV();

      TIP<DIM,double> tip = mip.IP();
      static_cast<const FEL*> (this) -> T_CalcShape (tip, SBLambda([&shape, scaled_nv](int nr,auto val)
                                                                   {
                                                                     shape.Row(nr) = val*scaled_nv;
                                                                   }));
                                      
    }


    using HDivNormalFiniteElement<DIM>::CalcMappedShape;
    void CalcMappedShape (const SIMD_BaseMappedIntegrationRule & bmir,
                          BareSliceMatrix<SIMD<double>> shapes) const override

    {
      auto & mir = static_cast<const SIMD_MappedIntegrationRule<DIM,DIM+1>&> (bmir);
      for (size_t i = 0; i < mir.Size(); i++)
        {
          auto shapei = shapes.Col(i);
          auto &mip = mir[i];
          auto scaled_nv = (1.0/mip.GetJacobiDet())*mip.GetNV();

          static_cast<const FEL*> (this) -> T_CalcShape (GetTIP<DIM>(mip.IP()), SBLambda([shapei, scaled_nv](int j, auto val)
          {
            shapei.Range(j*(DIM+1), (j+1)*(DIM+1)) = val*scaled_nv;
          }));
        }
    }

    void CalcDualShape (const SIMD_BaseMappedIntegrationRule & bmir,
                        BareSliceMatrix<SIMD<double>> shapes) const override
      
    {
      auto & mir = static_cast<const SIMD_MappedIntegrationRule<DIM,DIM+1>&> (bmir);
      for (size_t i = 0; i < mir.Size(); i++)
        {
          auto shapei = shapes.Col(i);
          auto &mip = mir[i];
          auto scaled_nv = (1.0/mip.GetJacobiDet())*mip.GetNV();
          auto len2 = L2Norm2(scaled_nv);
          scaled_nv /= len2;

          static_cast<const FEL*> (this) -> T_CalcShape (GetTIP<DIM>(mip.IP()), SBLambda([shapei, scaled_nv](int j, auto val)
          {
            shapei.Range(j*(DIM+1), (j+1)*(DIM+1)) = val*scaled_nv;
          }));
        }
    }

    
    

    virtual void Evaluate (const SIMD_BaseMappedIntegrationRule & bmir,
                           BareSliceVector<> coefs,
                           BareSliceMatrix<SIMD<double>> values) const override
    {
      auto & mir = static_cast<const SIMD_MappedIntegrationRule<DIM,DIM+1>&> (bmir);
      for (size_t i = 0; i < mir.Size(); i++)
        {
          auto & mip = mir[i];

          SIMD<double> sum(0.0);
          TIP<DIM,SIMD<double>> tip = mip.IP().template TIp<DIM>();
          static_cast<const FEL*> (this) ->
            T_CalcShape (tip, SBLambda([&sum, coefs] (size_t nr, SIMD<double> shape)
                                       {
                                         sum += coefs(nr) * shape;
                                       }));

          sum /= mip.GetJacobiDet();
          auto nv = mip.GetNV();
          for (size_t j = 0; j < DIM+1; j++)
            values(j,i) = nv[j] * sum;
        }
    }

    
    virtual void AddTrans (const SIMD_BaseMappedIntegrationRule & bmir,
                           BareSliceMatrix<SIMD<double>> values,
                           BareSliceVector<> coefs) const override
    {
      auto & mir = static_cast<const SIMD_MappedIntegrationRule<DIM,DIM+1>&> (bmir);
      for (size_t i = 0; i < mir.Size(); i++)
        {
          auto & mip = mir[i];
          auto nv = mip.GetNV();
          
          SIMD<double> sum = 0.0;
          for (size_t j = 0; j < DIM+1; j++)
            sum += nv[j] * values(j,i);
          SIMD<double> val = sum / mip.GetJacobiDet();

          TIP<DIM,SIMD<double>> tip = mip.IP().template TIp<DIM>();
          static_cast<const FEL*> (this) ->
            T_CalcShape (tip, SBLambda([val,coefs] (size_t nr, SIMD<double> shape)
                                       {
                                         coefs(nr) += HSum(shape*val);
                                       }));
        }
    }
  };

  

  template <class T_ORTHOPOL = TrigExtensionMonomial>
  class HDivHighOrderNormalSegm : public T_HDivHighOrderNormalFiniteElement<HDivHighOrderNormalSegm<T_ORTHOPOL>,
                                                                            ET_SEGM>
  {
    typedef T_HDivHighOrderNormalFiniteElement<HDivHighOrderNormalSegm<T_ORTHOPOL>, ET_SEGM> BASE;
    using BASE::order_inner;
    using BASE::order;
    using BASE::ndof;
    using BASE::vnums;
    using BASE::GetVertexOrientedFace;    
  public:
    HDivHighOrderNormalSegm (int aorder);
    virtual void ComputeNDof() override;
    /*
    virtual void CalcShape (const IntegrationPoint & ip,
                            FlatVector<> shape) const;
    */
    template<typename Tx, typename TFA>  
    INLINE void T_CalcShape (TIP<1,Tx> ip, TFA & shape) const
    { 
      AutoDiff<1,Tx> x (ip.x, 0);
      AutoDiff<1,Tx> lam[2] = { x, 1-x };
      
      IVec<2> e = ET_trait<ET_SEGM>::GetEdgeSort (0, vnums);	  
      
      shape[0] = -lam[e[0]].DValue(0);
      
      int ii = 1;
      IntLegNoBubble::
        EvalMult (order_inner[0]-1,
                  lam[e[1]]-lam[e[0]], lam[e[0]]*lam[e[1]],
                  SBLambda ([&] (int nr, AutoDiff<1,Tx> val)
                            {
                              shape[ii++] = -val.DValue(0);
                            }));
    }
  };

  template <class T_ORTHOPOL = TrigExtensionMonomial>
  class HDivHighOrderNormalTrig : public T_HDivHighOrderNormalFiniteElement<HDivHighOrderNormalTrig<T_ORTHOPOL>, ET_TRIG>
  {
    typedef T_HDivHighOrderNormalFiniteElement<HDivHighOrderNormalTrig<T_ORTHOPOL>, ET_TRIG> BASE;
    using BASE::order_inner;
    using BASE::order;
    using BASE::ndof;
    using BASE::vnums;
  public:
    HDivHighOrderNormalTrig (int aorder);
    virtual void ComputeNDof() override;
    /*
    virtual void CalcShape (const IntegrationPoint & ip,
                            FlatVector<> shape) const;
    */
    
    template<typename Tx, typename TFA>  
    INLINE void T_CalcShape (TIP<2,Tx> ip, TFA & shape) const
    {
      Tx x = ip.x;
      Tx y = ip.y;

      Tx lami[3];

      lami[0] = x;
      lami[1] = y;
      lami[2] = 1-x-y;
      
      Mat<3,2, Tx> dlami(0.0);
      dlami(0,0) = 1.;
      dlami(1,1) = 1.;
      dlami(2,0) = -1.;
      dlami(2,1) = -1.;

      int ii, is, ie, iop;
      
      int p = order_inner[0];
      ii = 1;
      
      int fav[3];
      for(int i=0;i<3;i++) fav[i] = i;
      
      //Sort vertices first edge op minimal vertex
      double fswap = 1;
      if(vnums[fav[0]] > vnums[fav[1]]) { swap(fav[0],fav[1]); fswap *= -1; }
      if(vnums[fav[1]] > vnums[fav[2]]) { swap(fav[1],fav[2]); fswap *= -1; }
      if(vnums[fav[0]] > vnums[fav[1]]) { swap(fav[0],fav[1]); fswap *= -1; }
      
      is = fav[0]; ie = fav[1]; iop = fav[2];
      
      AutoDiff<2, Tx> ls = lami[is];
      AutoDiff<2, Tx> le = lami[ie];
      AutoDiff<2, Tx> lo = lami[iop];
      
      //AutoDiff<3> lsle = lami[is]*lami[ie];
      for (int j = 0; j < 2; j++)
        {
          ls.DValue(j) = dlami(is,j);
          le.DValue(j) = dlami(ie,j);
          lo.DValue(j) = dlami(iop,j);
        }
      
      Vec<2,Tx> nedelec;
      for (int j = 0; j < 2; j++)
        nedelec(j) = ls.Value()*le.DValue(j) - le.Value()*ls.DValue(j);
      
      // RT_0-normal low order shapes
      shape[0] = Tx(fswap);

      if(p < 1) return;
      
      ArrayMem<AutoDiff<2, Tx>, 20> adpol1(p);
      ArrayMem<AutoDiff<2, Tx>, 20> adpol2(p);
      
      IntLegNoBubble::EvalScaledMult (p-1, le-ls, le+ls, ls*le, adpol1); 

    for (int k = 0; k <= p-1; k++)
      {
        JacobiPolynomialAlpha jac(2*k+3);
	Tx factor = Cross (lo, adpol1[k]).DValue(0);
        jac.EvalMult(p-1-k, 2*lo.Value()-1, factor, shape+ii);
	ii += p-k;
      }

    IntegratedJacobiPolynomialAlpha jac(3);
    jac.EvalMult(p-1, 2*lo-1, lo, adpol2);

    // Typ 2
    Tx curlned;
    curlned = 2.* (ls.DValue(0)*le.DValue(1) - ls.DValue(1)*le.DValue(0));
    for (int k = 0; k <= p-1; k++, ii++)
      shape[ii] = adpol2[k].DValue(0)*nedelec(1) - adpol2[k].DValue(1)*nedelec(0) 
        + adpol2[k].Value()*curlned;
    }
      
  };

  template <class T_ORTHOPOL = TrigExtensionMonomial>
  class HDivHighOrderNormalQuad : public T_HDivHighOrderNormalFiniteElement<HDivHighOrderNormalQuad<T_ORTHOPOL>, ET_QUAD>
  {
    typedef T_HDivHighOrderNormalFiniteElement<HDivHighOrderNormalQuad<T_ORTHOPOL>, ET_QUAD> BASE;
    using BASE::order_inner;
    using BASE::order;
    using BASE::ndof;
    using BASE::GetVertexOrientedFace;    

  public:
    HDivHighOrderNormalQuad (int aorder);
    virtual void ComputeNDof() override;

    template<typename Tx, typename TFA>  
    INLINE void T_CalcShape (TIP<2,Tx> ip, TFA & shape) const
    {
      AutoDiff<2, Tx> x(ip.x, 0), y(ip.y, 1);
      
      AutoDiff<2, Tx> sigma[4] = {(1-x)+(1-y),x+(1-y),x+y,(1-x)+y};
            
      IVec<2> p = order_inner;
      
      ArrayMem<AutoDiff<2, Tx>,20> pol_xi(p[0]+1), pol_eta(p[1]+1);

      IVec<4> f = GetVertexOrientedFace (0);

      AutoDiff<2, Tx> xi  = sigma[f[0]]-sigma[f[1]];
      AutoDiff<2, Tx> eta = sigma[f[0]]-sigma[f[3]];

      shape[0] = -0.25 * Cross(eta, xi).DValue(0);
      size_t ii = 1;
      
      IntLegNoBubble::EvalMult (p[0]-1, xi, 1-xi*xi, pol_xi);
      IntLegNoBubble::EvalMult (p[1]-1, eta, 1-eta*eta, pol_eta);
      
      // Typ 1
      for (int k = 0; k < p[0]; k++)
        for (int l = 0; l < p[1]; l++, ii++)
          shape[ii] = 2.*Cross(pol_eta[l], pol_xi[k]).DValue(0);
      
      //Typ 2
      for (int k = 0; k < p[0]; k++)
        shape[ii++] = -Cross(eta, pol_xi[k]).DValue(0);
      for (int k = 0; k < p[1]; k++)
        shape[ii++] = -Cross(xi, pol_eta[k]).DValue(0);
    }
  };




  template <ELEMENT_TYPE ET> class HDivHighOrderFE_Shape;

  template <ELEMENT_TYPE ET> 
  class NGS_DLL_HEADER HDivHighOrderFE : 
    public T_HDivFiniteElement< HDivHighOrderFE_Shape<ET>, ET > , public ET_trait<ET>, public VertexOrientedFE<ET>
  {
  protected:
    typedef T_HDivFiniteElement< HDivHighOrderFE_Shape<ET>, ET >  BASE;
    using ET_trait<ET>::N_VERTEX;
    using ET_trait<ET>::N_FACET;
    using ET_trait<ET>::DIM;

    typedef IntegratedLegendreMonomialExt T_ORTHOPOL;  

    using HDivFiniteElement<DIM>::ndof;
    using HDivFiniteElement<DIM>::order;

    using VertexOrientedFE<ET>::vnums;
    

    IVec<DIM> order_inner;
    IVec<N_FACET,IVec<DIM-1>> order_facet;  

    bool ho_div_free;
    bool only_ho_div;
    bool RT = false;
    bool biortho = false;  // trig cell, tet cell: Haubold-Beuchler-Schoeberl basis
    std::atomic<double*> * dual_inverse = nullptr;
  public:
    using VertexOrientedFE<ET>::SetVertexNumbers;
    HDivHighOrderFE * SetVertexNumbers (FlatArray<int> vnums) override
    { VertexOrientedFE<ELEMENT_TYPE(ET)>::SetVertexNumbers(vnums); return this; }  
    
    /// minimal constructor, orders will be set later
    HDivHighOrderFE () 
      : ho_div_free(false), only_ho_div(false)
    { ; }
  
    /// builds a functional element of order aorder.
    HDivHighOrderFE (int aorder)
      : ho_div_free(false), only_ho_div(false)
    { 
      for (int i = 0; i < N_VERTEX; i++) vnums[i] = i;

      order_inner = aorder;
      order_facet = IVec<DIM-1>(aorder);

      ComputeNDof();
    }


    void SetOrderInner (IVec<DIM> oi)
    { 
      order_inner = oi; 
    }

    template <typename TA>
    void SetOrderFacet (const TA & oe)
    { 
      for (int i = 0; i < N_FACET; i++) 
        order_facet[i] = oe[i]; 
    }

    void SetHODivFree (bool aho_div_free) 
    { 
      ho_div_free = aho_div_free; 
      only_ho_div = only_ho_div && !ho_div_free;
    };  

    void SetBiortho (bool b) { biortho = b; }

    void SetOnlyHODiv (bool aonly_ho_div) 
    { 
      only_ho_div = aonly_ho_div; 
      ho_div_free = ho_div_free && !only_ho_div;
    };  

    void SetRT (bool aRT) 
    { 
      RT = aRT; 
    };  

    int NormalOrder () const override
    {
      int o = 0;
      for (auto & of : order_facet)
        for (int j = 0; j < DIM-1; j++)
          o = max2(o, int(of[j]));
      return o;
    }
    
    virtual void ComputeNDof();
    virtual ELEMENT_TYPE ElementType() const override { return ET; }
    virtual void GetFacetDofs(int i, Array<int> & dnums) const override;

    /// calc normal components of facet shapes, ip has facet-nr
    virtual void CalcNormalShape (const IntegrationPoint & ip, 
                                  BareSliceVector<> nshape) const override;

    virtual void CalcDualShape (const BaseMappedIntegrationPoint & bmip, BareSliceMatrix<> shape) const override;
    virtual void AddDualTrans (const SIMD_BaseMappedIntegrationRule & bmir, BareSliceMatrix<SIMD<double>> values,
                               BareSliceVector<double> coefs) const override;

    virtual tuple<int,int,int,int> GetNDofVEFC () const override;

    // facet normal moments + commuting cell moments (grad Q + explicit complement),
    // quad, prism, hex, pyramid; trig and tet have their own in HDivHighOrderFE_Shape
    template <typename MIP, typename TFA>
    void CalcDualShape2 (const MIP & mip, TFA & shape) const;

    void SetDualInverse (std::atomic<double*> * slot) { dual_inverse = slot; }

    using BASE::SolveDuality;
    bool SolveDuality (SliceMatrix<> x, LocalHeap & lh) const override
    {
      if (!dual_inverse) return false;
      FlatMatrix<> inv(ndof, ndof, GetDualInverse<ET,DIM> (*this, *dual_inverse, lh));
      HeapReset hr(lh);
      FlatMatrix<> tmp(x.Height(), x.Width(), lh);
      tmp = x;
      if (x.Width() == 1)  // gemv instead of n x 1 gemm
        x.Col(0) = inv * tmp.Col(0);
      else
        x = inv * tmp;
      return true;
    }

    bool SolveDualityTrans (SliceMatrix<> x, LocalHeap & lh) const override
    {
      if (!dual_inverse) return false;
      FlatMatrix<> inv(ndof, ndof, GetDualInverse<ET,DIM> (*this, *dual_inverse, lh));
      HeapReset hr(lh);
      FlatMatrix<> tmp(x.Height(), x.Width(), lh);
      tmp = x;
      if (x.Width() == 1)
        x.Col(0) = Trans(inv) * tmp.Col(0);
      else
        x = Trans(inv) * tmp;
      return true;
    }
  };

}



#ifdef FILE_HDIVHOFE_CPP

#include <thdivfe_impl.hpp>
#include <hdivhofe_impl.hpp>
#include <hdivhofefo.hpp>

#endif


namespace ngfem
{
  // instantiated per element type: hdivhofe.cpp (2D), hdivhofe_tet/prism/hex/pyramid.cpp
#ifdef HDIVHOFE_INST_2D
#define HDIVHOFE_EXTERN_2D
#else
#define HDIVHOFE_EXTERN_2D extern
#endif
#ifdef HDIVHOFE_INST_TET
#define HDIVHOFE_EXTERN_TET
#else
#define HDIVHOFE_EXTERN_TET extern
#endif
#ifdef HDIVHOFE_INST_PRISM
#define HDIVHOFE_EXTERN_PRISM
#else
#define HDIVHOFE_EXTERN_PRISM extern
#endif
#ifdef HDIVHOFE_INST_HEX
#define HDIVHOFE_EXTERN_HEX
#else
#define HDIVHOFE_EXTERN_HEX extern
#endif
#ifdef HDIVHOFE_INST_PYRAMID
#define HDIVHOFE_EXTERN_PYRAMID
#else
#define HDIVHOFE_EXTERN_PYRAMID extern
#endif

  HDIVHOFE_EXTERN_2D template class HDivHighOrderFE<ET_TRIG>;
  HDIVHOFE_EXTERN_2D template class HDivHighOrderFE<ET_QUAD>;
  HDIVHOFE_EXTERN_TET template class HDivHighOrderFE<ET_TET>;
  HDIVHOFE_EXTERN_PRISM template class HDivHighOrderFE<ET_PRISM>;
  HDIVHOFE_EXTERN_HEX template class HDivHighOrderFE<ET_HEX>;
  HDIVHOFE_EXTERN_PYRAMID template class HDivHighOrderFE<ET_PYRAMID>;

  HDIVHOFE_EXTERN_2D template class T_HDivFiniteElement<HDivHighOrderFE_Shape<ET_TRIG>, ET_TRIG>;
  HDIVHOFE_EXTERN_2D template class T_HDivFiniteElement<HDivHighOrderFE_Shape<ET_QUAD>, ET_QUAD>;
  HDIVHOFE_EXTERN_TET template class T_HDivFiniteElement<HDivHighOrderFE_Shape<ET_TET>, ET_TET>;
  HDIVHOFE_EXTERN_PRISM template class T_HDivFiniteElement<HDivHighOrderFE_Shape<ET_PRISM>, ET_PRISM>;
  HDIVHOFE_EXTERN_HEX template class T_HDivFiniteElement<HDivHighOrderFE_Shape<ET_HEX>, ET_HEX>;
  HDIVHOFE_EXTERN_PYRAMID template class T_HDivFiniteElement<HDivHighOrderFE_Shape<ET_PYRAMID>, ET_PYRAMID>;
}

#endif



