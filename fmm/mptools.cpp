#include "mptools.hpp"



namespace ngsfmm
{


  PrecomputedSqrts presqrt;

  PrecomputedSqrts :: PrecomputedSqrts()
  {
    size_t N = 10001;
    sqrt_int.SetSize(N);
    // inv_sqrt_int.SetSize(N);
    sqrt_n_np1.SetSize(N);  // // sqrt(n*(n+1))  
    inv_sqrt_2np1_2np3.SetSize(N);  // 1/sqrt( (2n+1)*(2n+3) )
    
    for (size_t n = 0; n < sqrt_int.Size(); n++)
      {
        sqrt_int[n] = sqrt(n);
        // inv_sqrt_int[n] = 1.0/sqrt(n);
        sqrt_n_np1[n] = sqrt(n*(n+1));
        inv_sqrt_2np1_2np3[n] = 1.0/sqrt( (2*n+1)*(2*n+3) );
      }
  }


  Matrix<double,RowMajor> NormalizedLegendreFunctions :: matA;
  Matrix<double,RowMajor> NormalizedLegendreFunctions :: matB;
  Vector<double> NormalizedLegendreFunctions :: sqrt2np1;
  Vector<double> NormalizedLegendreFunctions :: diagfac;

  static bool normalized_legendre_init = (NormalizedLegendreFunctions::Calc(100), true);


  
  template <typename entry_type>
  entry_type SphericalHarmonics<entry_type> :: Eval (double theta, double phi) const
  {
    // static Timer t("mptool sh evaluate"); RegionTimer rg(t);

    Matrix<real_type> legfunc(order+1, order+1);
    real_type costheta = cos(theta);
    NormalizedLegendreFunctions::EvalAll (order, costheta, legfunc);
    Vector<complex_type> exp_imphi(order+1);
    complex_type exp_iphi(cos(phi), sin(phi));
    complex_type prod = 1.0;
    for (int i = 0; i <= order; i++)
      {
        exp_imphi(i) = prod;
        prod *= -exp_iphi;
      }

    entry_type sum{0.0};
    int ii = 0;
    for (int n = 0; n <= order; n++)
      {
        for (int m = -n; m < 0; m++, ii++)
          sum += conj(exp_imphi(-m)) * legfunc(n, -m) * coefs(ii);
        for (int m = 0; m <= n; m++, ii++)
          sum += exp_imphi(m) * legfunc(n, m) * coefs(ii);
      }

    sum /= sqrt(4*M_PI);
    return sum;
  }


  template <typename entry_type>
  void SphericalHarmonics<entry_type> :: EvalOrders (double theta, double phi, FlatVector<entry_type> vals) const
  {
    // static Timer ts("mptool sh evalorders small");
    // static Timer tl("mptool sh evalorders large");
    // RegionTimer rg(order < 30 ? ts : tl);
    // if (order > 30) tl.Start();

    ArrayMem<real_type,1600> mem(sqr(order+1));
    FlatMatrix<real_type> legfunc(order+1, order+1, mem.Data());
    real_type costheta = cos(theta);
    NormalizedLegendreFunctions::EvalAll (order, costheta, legfunc);

    VectorMem<40,complex_type> exp_imphi(order+1);
    complex_type exp_iphi(cos(phi), sin(phi));
    complex_type prod = 1.0 / sqrt(4*M_PI);
    for (int i = 0; i <= order; i++)
      {
        exp_imphi(i) = prod;
        prod *= -exp_iphi;
      }

    for (int n = 0; n <= order; n++)
      {
        auto coefsn = CoefsN(n);
        
        entry_type sum1{exp_imphi(0)*legfunc(n,0)*coefsn(n)}, sum2{0.0};
        for (int m = 1; m <= n; m++)
          {
            sum1 += exp_imphi(m) * legfunc(n, m) * coefsn(n+m);
            sum2 += conj(exp_imphi(m)) * legfunc(n, m) * coefsn(n-m);
          }
        
        vals(n) = sum1+sum2;        
      }
  }

  
  template <typename entry_type>
  void SphericalHarmonics<entry_type> :: Calc (Vec<3> x, FlatVector<complex_type> shapes) const
  {
    auto [theta, phi] = Polar(x);

    auto & lh = TLHeap();
    HeapReset hr(lh);
    FlatMatrix<real_type> legfunc(order+1, order+1, lh);
    real_type costheta = cos(theta);
    NormalizedLegendreFunctions::EvalAll (order, costheta, legfunc);
    
    FlatVector<complex_type> exp_imphi(order+1, lh);
    complex_type exp_iphi(cos(phi), sin(phi));
    
    complex_type prod = 1.0/sqrt(4*M_PI);
    for (int i = 0; i <= order; i++)
      {
        exp_imphi(i) = prod;
        prod *= -exp_iphi;
      }

    size_t ii = 0;
    for (int n = 0; n <= order; n++)
      {
        size_t base = ii+n;
        shapes(base) = exp_imphi(0)*legfunc(n,0);
        for (ptrdiff_t m = 1; m <= n; m++)
          {
            shapes(base-m) = conj(exp_imphi(m))*legfunc(n,m);
            shapes(base+m) = exp_imphi(m)*legfunc(n,m);
          }
        ii = base+n+1;
      }
  }

  template <typename T>
  void CalcSHFactors (int order, Vec<3,SIMD<double,FMM_SW>> x,
                      FlatMatrix<SIMD<double,FMM_SW>> legfunc, FlatVector<SIMD<std::complex<T>,FMM_SW>> exp_imphi)
  {
    using TR = SIMD<double,FMM_SW>;
    using TC = SIMD<std::complex<T>,FMM_SW>;

    // as Polar: on the z-axis (and at 0) phi = 0, theta = 0 for z > 0, pi otherwise
    TR rho2 = x(0)*x(0)+x(1)*x(1);
    auto axis = rho2 == TR(0.0);
    TR invrho = 1.0/sqrt(If(axis, TR(1.0), rho2));
    TR costheta = If(axis, If(x(2) > TR(0.0), TR(1.0), TR(-1.0)), x(2)/sqrt(If(axis, TR(1.0), rho2+x(2)*x(2))));
    TC exp_iphi(RoundSIMD<T>(If(axis, TR(1.0), x(0)*invrho)), RoundSIMD<T>(If(axis, TR(0.0), x(1)*invrho)));

    // costheta rounded to T as in Calc; EvalAll computes in double for a float costheta too
    if constexpr (std::is_same_v<T,float>)
      costheta = TR([costheta](int i) { return double(float(costheta[i])); });
    NormalizedLegendreFunctions::EvalAll (order, costheta, legfunc);

    TC prod = T(1.0/sqrt(4*M_PI));
    for (int i = 0; i <= order; i++)
      {
        exp_imphi(i) = prod;
        prod = prod * -exp_iphi;
      }
  }

  template void CalcSHFactors<double> (int, Vec<3,SIMD<double,FMM_SW>>, FlatMatrix<SIMD<double,FMM_SW>>,
                                       FlatVector<SIMD<Complex,FMM_SW>>);
  template void CalcSHFactors<float> (int, Vec<3,SIMD<double,FMM_SW>>, FlatMatrix<SIMD<double,FMM_SW>>,
                                      FlatVector<SIMD<Complex32,FMM_SW>>);


  // P2MMoments: tables per order, created on first use
  namespace
  {
    using P2M_TR = SIMD<double,FMM_SW>;

    struct P2MTables
    {
      static constexpr int KMAX = 64;
      int p;
      Matrix<double> At, Bt;      // Legendre recursion as in NormalizedLegendreFunctions, transposed: (m,n)
      Vector<double> sq2np1, diagfac;
      Vector<double> cp, cp1;     // radial seed series at n = p, p+1
      Vector<double> dn, inv2np1; // -1/((2n+1)(2n+3)), 1/(2n+1)
      Array<size_t> off;          // accumulator index of (n,m): off[m] + n-m

      P2MTables (int ap)
        : p(ap), At(ap+1, ap+1), Bt(ap+1, ap+1), sq2np1(ap+1), diagfac(ap+1),
          cp(KMAX+1), cp1(KMAX+1), dn(ap+2), inv2np1(ap+2), off(ap+2)
      {
        At = 0.0; Bt = 0.0;
        for (int n = 0; n <= p; n++) sq2np1(n) = sqrt(2*n+1.0);
        diagfac(0) = 1;
        for (int m = 1; m <= p; m++) diagfac(m) = sqrt((2*m-1.0)/(2*m));
        for (int n = 1; n <= p; n++)
          {
            At(n-1,n) = sqrt(2*n-1.0);
            for (int m = 0; m+2 <= n; m++)
              {
                At(m,n) = (2*n-1) / sqrt((n-m+0.0)*(n+m));
                Bt(m,n) = -sqrt((n+m-1.0)*(n-m-1.0)) / sqrt((n-m+0.0)*(n+m));
              }
          }
        for (int k = 1; k <= KMAX; k++)
          {
            cp(k) = -0.5/(k*(2.0*p+2*k+1));
            cp1(k) = -0.5/(k*(2.0*p+2*k+3));
          }
        for (int n = 0; n <= p+1; n++)
          {
            dn(n) = -1.0/((2*n+1.0)*(2*n+3));
            inv2np1(n) = 1.0/(2*n+1);
          }
        off[0] = 0;
        for (int m = 0; m <= p; m++) off[m+1] = off[m] + (p+1-m);
      }
      size_t Size() const { return off[p+1]; }
    };

    struct P2MTableCache
    {
      std::array<std::atomic<P2MTables*>, P2M_MAXORDER+1> tabs{};
      ~P2MTableCache() { for (auto & t : tabs) delete t.load(); }
      const P2MTables & Get (int p)
      {
        if (auto t = tabs[p].load(std::memory_order_acquire)) return *t;
        auto tn = new P2MTables(p);
        P2MTables * expected = nullptr;
        if (tabs[p].compare_exchange_strong(expected, tn, std::memory_order_acq_rel)) return *tn;
        delete tn;
        return *expected;
      }
    } p2m_tables;

    // g(n) = j_n(z)/s^n via h_n = (2n+1)!! j_n(z)/z^n: series seeds at ns = max(p, |z^2|/8) (no cancellation),
    // downward h_{n-1} = h_n - z^2 h_{n+1}/((2n+1)(2n+3)); z real or complex
    template <typename TZ>
    void P2MRadial (const P2MTables & tab, TZ z, double s, TZ * g)
    {
      int p = tab.p;
      TZ w = z*z;
      double wmax = 0;
      for (int l = 0; l < FMM_SW; l++)
        if constexpr (std::is_same_v<TZ,P2M_TR>)
          wmax = max(wmax, w[l]);
        else
          wmax = max(wmax, abs(Complex(w.real()[l], w.imag()[l])));
      if (wmax > 64.0*p)
        {
          besseljs3d<TZ>(p, z, s, FlatVector<TZ>(p+1, g));
          return;
        }
      int ns = max(p, int(wmax/8)+1);
      TZ hp1 = 1.0, h = 1.0;
      if (ns == p)
        {
          int K = 0;
          for (double t = 1; t > 1e-17 && K < P2MTables::KMAX; ) { K++; t *= -wmax*tab.cp(K); }
          for (int k = K; k >= 1; k--)
            {
              hp1 = FMA(w*tab.cp1(k), hp1, TZ(1.0));
              h = FMA(w*tab.cp(k), h, TZ(1.0));
            }
        }
      else
        {
          int K = 0;
          for (double t = 1; t > 1e-17 && K < 1000; ) { K++; t *= 0.5*wmax/(K*(2.0*ns+2*K+1)); }
          for (int k = K; k >= 1; k--)
            {
              hp1 = FMA(w*(-0.5/(k*(2.0*ns+2*k+3))), hp1, TZ(1.0));
              h = FMA(w*(-0.5/(k*(2.0*ns+2*k+1))), h, TZ(1.0));
            }
          for (int n = ns; n > p; n--)
            {
              TZ hm = FMA(w*(-1.0/((2*n+1.0)*(2*n+3))), hp1, h);
              hp1 = h; h = hm;
            }
        }
      g[p] = h;
      for (int n = p; n >= 1; n--)
        {
          TZ hm = FMA(w*tab.dn(n), hp1, h);
          hp1 = h; h = hm;
          g[n-1] = h;
        }
      TZ zs = z*(1.0/s), F = 1.0;
      for (int n = 1; n <= p; n++)
        {
          F *= zs*tab.inv2np1(n);
          g[n] *= F;
        }
    }

    // NB batches from row, the weights cols of w; acc = ur,ui,vr,vi per (n,m) and weight.
    // Per weight c: U = sum E v Re(sigma c), V = sum E v Im(sigma c), sigma complex for complex kappa.
    // FIRST: acc is not read (zero); LAST: the lane sums go to mom (row cols[k]) instead of acc.
    // TR = float: positions, E, v and the tables in double, q = E v rounded to float, the rest in float
    template <typename TR, typename TK, int NB, bool FIRST, bool LAST>
    void P2MBatches (const P2MTables & tab, TK kappa, double scale, const Vec<3,P2M_TR> * xs,
                     SliceMatrix<SIMD<std::complex<TR>,FMM_SW>> w, size_t row, FlatArray<int> cols,
                     SIMD<TR,FMM_SW> * acc, SIMD<TR,FMM_SW> * mem, SliceMatrix<std::complex<TR>> mom)
    {
      using TS = SIMD<TR,FMM_SW>;
      using TC = SIMD<std::complex<TR>,FMM_SW>;
      // TS per radial value
      constexpr int RW = std::is_same_v<TK,double> ? 1 : 2;
      int p = tab.p, nw = cols.Size();
      P2M_TR cth[NB], er[NB], ei[NB], wr[NB], wi[NB];
      // mem per batch: radial, then [n][k][re,im] of sigma(n) * weight k
      TS * g[NB];
      for (int b = 0; b < NB; b++)
        {
          g[b] = mem + b*(p+1)*(2*nw+RW);
          Vec<3,P2M_TR> x = xs[b];
          P2M_TR r = sqrt(x(0)*x(0)+x(1)*x(1)+x(2)*x(2));
          auto pos = r > P2M_TR(0.0);
          P2M_TR invr = If(pos, 1.0/If(pos, r, P2M_TR(1.0)), P2M_TR(0.0));
          cth[b] = If(pos, x(2)*invr, P2M_TR(1.0));
          wr[b] = x(0)*invr;
          wi[b] = x(1)*invr;
          if constexpr (RW == 1)
            {
              if constexpr (std::is_same_v<TR,double>)
                P2MRadial(tab, kappa*r, scale, g[b]);
              else
                besseljs3d<TS>(p, TS(TR(kappa))*RoundSIMD<TR>(r), scale, FlatVector<TS>(p+1, g[b]));
              TS * s = g[b] + RW*(p+1);
              for (int n = 0; n <= p; n++)
                {
                  TS sig = TR(kappa*tab.sq2np1(n)) * g[b][n];
                  for (int k = 0; k < nw; k++)
                    {
                      auto c = w(row+b, cols[k]);
                      s[(n*nw+k)*2] = sig*c.real();
                      s[(n*nw+k)*2+1] = sig*c.imag();
                    }
                }
            }
          else
            {
              TC * gc = reinterpret_cast<TC*>(g[b]);
              if constexpr (std::is_same_v<TR,double>)
                P2MRadial(tab, TC(kappa)*r, scale, gc);
              else
                besseljs3d<TC>(p, TC(Complex32(kappa))*RoundSIMD<TR>(r), scale, FlatVector<TC>(p+1, gc));
              TS * s = g[b] + RW*(p+1);
              for (int n = 0; n <= p; n++)
                {
                  TC sig = TC(std::complex<TR>(kappa*tab.sq2np1(n))) * gc[n];
                  for (int k = 0; k < nw; k++)
                    {
                      TC t = sig * w(row+b, cols[k]);
                      s[(n*nw+k)*2] = t.real();
                      s[(n*nw+k)*2+1] = t.imag();
                    }
                }
            }
          er[b] = P2M_TR(1.0/sqrt(4*M_PI));
          ei[b] = P2M_TR(0.0);
        }

      for (int m = 0; m <= p; m++)
        {
          // E = ((x+iy)/r)^m prod diagfac / sqrt(4 pi), v(m,m) = 1
          if (m > 0)
            for (int b = 0; b < NB; b++)
              {
                double f = tab.diagfac(m);
                P2M_TR nr = f*(er[b]*wr[b] - ei[b]*wi[b]);
                P2M_TR ni = f*(er[b]*wi[b] + ei[b]*wr[b]);
                er[b] = nr; ei[b] = ni;
              }
          size_t o = tab.off[m] - m;
          const double * A = &tab.At(m,0);
          const double * B = &tab.Bt(m,0);
          P2M_TR v1[NB], v2[NB];
          for (int b = 0; b < NB; b++) { v1[b] = P2M_TR(0.0); v2[b] = P2M_TR(0.0); }
          for (int n = m; n <= p; n++)
            {
              [[maybe_unused]] TS qr[NB], qi[NB];
              for (int b = 0; b < NB; b++)
                {
                  P2M_TR v = (n == m) ? P2M_TR(1.0) : FMA(A[n]*cth[b], v1[b], B[n]*v2[b]);
                  v2[b] = v1[b]; v1[b] = v;
                  // float: v overflows and E underflows, their product is bounded
                  if constexpr (!std::is_same_v<TR,double>)
                    {
                      qr[b] = RoundSIMD<TR>(er[b]*v);
                      qi[b] = RoundSIMD<TR>(ei[b]*v);
                    }
                }
              for (int k = 0; k < nw; k++)
                {
                  TS * __restrict a = acc + 4*((o+n)*nw + k);
                  TS aur(0.0), aui(0.0), avr(0.0), avi(0.0);
                  if constexpr (!FIRST)
                    { aur = a[0]; aui = a[1]; avr = a[2]; avi = a[3]; }
                  for (int b = 0; b < NB; b++)
                    {
                      const TS * s = g[b] + RW*(p+1) + (n*nw+k)*2;
                      if constexpr (std::is_same_v<TR,double>)
                        {
                          P2M_TR tr = v1[b]*s[0], ti = v1[b]*s[1];
                          aur = FMA(er[b], tr, aur);
                          aui = FMA(ei[b], tr, aui);
                          avr = FMA(er[b], ti, avr);
                          avi = FMA(ei[b], ti, avi);
                        }
                      else
                        {
                          aur = FMA(qr[b], s[0], aur);
                          aui = FMA(qi[b], s[0], aui);
                          avr = FMA(qr[b], s[1], avr);
                          avi = FMA(qi[b], s[1], avi);
                        }
                    }
                  if constexpr (LAST)
                    {
                      // coef(n,-m) += iU - V, coef(n,m) += i conj(U) - conj(V)
                      TR Ur = HSum(aur), Ui = HSum(aui), Vr = HSum(avr), Vi = HSum(avi);
                      std::complex<TR> * c = &mom(cols[k], n*(n+1));
                      c[-m] += std::complex<TR>(-Ui-Vr, Ur-Vi);
                      if (m > 0)
                        c[m] += std::complex<TR>(Ui-Vr, Ur+Vi);
                    }
                  else
                    { a[0] = aur; a[1] = aui; a[2] = avr; a[3] = avi; }
                }
            }
        }
    }
  }

  template <typename TR, typename TK>
  void P2MMoments (int order, TK kappa, double scale, FlatArray<Vec<3,SIMD<double,FMM_SW>>> x,
                   SliceMatrix<SIMD<std::complex<TR>,FMM_SW>> w, SliceMatrix<std::complex<TR>> mom, LocalHeap & lh)
  {
    if (order > P2M_MAXORDER)
      throw Exception("P2MMoments: order "+ToString(order)+" > P2M_MAXORDER");
    const P2MTables & tab = p2m_tables.Get(order);
    // weights that vanish on all sources are skipped (e.g. the zero components of Lame sources)
    ArrayMem<int,64> cols;
    for (size_t k = 0; k < w.Width(); k++)
      {
        bool nonzero = false;
        for (size_t b = 0; b < x.Size() && !nonzero; b++)
          for (int l = 0; l < FMM_SW; l++)
            if (w(b,k).real()[l] != 0.0 || w(b,k).imag()[l] != 0.0)
              nonzero = true;
        if (nonzero) cols.Append(k);
      }

    // sweeps over two batches each, for groups of weights sharing the radial and angular factors of a batch:
    // all weights for a single sweep, else as many as have their accumulators in P2M_ACCBYTES (at least 4)
    using TS = SIMD<TR,FMM_SW>;
    constexpr int RW = std::is_same_v<TK,double> ? 1 : 2;
    HeapReset hr(lh);
    size_t T = tab.Size(), nw = cols.Size(), nb = x.Size();
    size_t ng = nb <= 2 ? nw : min(nw, max<size_t>(4, P2M_ACCBYTES / (4*T*sizeof(TS))));
    FlatArray<TS> scratch(2*(order+1)*(2*ng+RW), lh);
    FlatArray<TS> acc(nb > 2 ? 4*ng*T : 0, lh);
    for (size_t k0 = 0; k0 < nw; k0 += ng)
      {
        FlatArray<int> c = cols.Range(k0, min(nw, k0+ng));
        size_t b = 0;
        for ( ; b+2 <= nb; b += 2)
          {
            bool first = b == 0, last = b+2 == nb;
            if (first && last)
              P2MBatches<TR,TK,2,true,true> (tab, kappa, scale, &x[b], w, b, c, acc.Data(), scratch.Data(), mom);
            else if (first)
              P2MBatches<TR,TK,2,true,false> (tab, kappa, scale, &x[b], w, b, c, acc.Data(), scratch.Data(), mom);
            else if (last)
              P2MBatches<TR,TK,2,false,true> (tab, kappa, scale, &x[b], w, b, c, acc.Data(), scratch.Data(), mom);
            else
              P2MBatches<TR,TK,2,false,false> (tab, kappa, scale, &x[b], w, b, c, acc.Data(), scratch.Data(), mom);
          }
        if (b < nb)
          {
            if (b == 0)
              P2MBatches<TR,TK,1,true,true> (tab, kappa, scale, &x[b], w, b, c, acc.Data(), scratch.Data(), mom);
            else
              P2MBatches<TR,TK,1,false,true> (tab, kappa, scale, &x[b], w, b, c, acc.Data(), scratch.Data(), mom);
          }
      }
  }

  template void P2MMoments<double,double> (int, double, double, FlatArray<Vec<3,SIMD<double,FMM_SW>>>,
                                           SliceMatrix<SIMD<Complex,FMM_SW>>, SliceMatrix<Complex>, LocalHeap &);
  template void P2MMoments<float,double> (int, double, double, FlatArray<Vec<3,SIMD<double,FMM_SW>>>,
                                          SliceMatrix<SIMD<Complex32,FMM_SW>>, SliceMatrix<Complex32>, LocalHeap &);
  template void P2MMoments<double,Complex> (int, Complex, double, FlatArray<Vec<3,SIMD<double,FMM_SW>>>,
                                            SliceMatrix<SIMD<Complex,FMM_SW>>, SliceMatrix<Complex>, LocalHeap &);
  template void P2MMoments<float,Complex> (int, Complex, double, FlatArray<Vec<3,SIMD<double,FMM_SW>>>,
                                           SliceMatrix<SIMD<Complex32,FMM_SW>>, SliceMatrix<Complex32>, LocalHeap &);

  template <typename TR>
  void P2MDipoleFinish (int order, double kappa, double scale, SliceMatrix<std::complex<TR>> mp,
                        SliceMatrix<std::complex<TR>> mm, SliceMatrix<std::complex<TR>> mz,
                        SliceMatrix<std::complex<TR>> res)
  {
    // kappa * DirectionalDiffAdd, the direction split into the components of mp, mm, mz;
    // the factors once per (n,m) for all rows, K = 1 as a constant
    using SH = SphericalHarmonics<std::complex<TR>>;
    auto finish = [order, kappa, scale, mp, mm, mz, res] (auto K)
    {
      TR is = TR(kappa/scale), s = TR(kappa*scale);
      for (int n = 0; n < order; n++)
        for (int m = -n; m <= n; m++)
          {
            TR amn = SH::CalcAmn(m,n), bmn1 = SH::CalcBmn(-m-1, n+1), bmn2 = SH::CalcBmn(m-1,n+1);
            TR f1 = is*bmn2, f2 = is*amn, f3 = is*bmn1, f4 = -s*bmn2, f5 = s*amn, f6 = s*bmn1;
            size_t i = n*(n+1)+m, i1 = (n+1)*(n+2)+m;
            for (size_t k = 0; k < K; k++)
              {
                auto Mp = mp.Row(k), Mm = mm.Row(k), Mz = mz.Row(k);
                auto R = res.Row(k);
                R(i1-1) += f1 * Mp(i);
                R(i1) -= f2 * Mz(i);
                R(i1+1) += f3 * Mm(i);
                R(i) += f4 * Mm(i1-1) + f5 * Mz(i1) - f6 * Mp(i1+1);
              }
          }
    };
    if (res.Height() == 1)
      finish(std::integral_constant<size_t,1>());
    else
      finish(res.Height());
  }

  template void P2MDipoleFinish<double> (int, double, double, SliceMatrix<Complex>, SliceMatrix<Complex>,
                                         SliceMatrix<Complex>, SliceMatrix<Complex>);
  template void P2MDipoleFinish<float> (int, double, double, SliceMatrix<Complex32>, SliceMatrix<Complex32>,
                                        SliceMatrix<Complex32>, SliceMatrix<Complex32>);

  
  

  // Nail A. Gumerov and Ramani Duraiswami book, formula (2.2.12)
  // add directional derivative divided by kappa to res, both multipoles need same scaling
  template <typename entry_type>  
  void SphericalHarmonics<entry_type> ::
  DirectionalDiffAdd (Vec<3> d, SphericalHarmonics<entry_type> & res, real_type scale) const
  {
    DirectionalDiffAdd (d, res, scale, real_type(1.0/scale));
  }

  template <typename entry_type>
  void SphericalHarmonics<entry_type> ::
  DirectionalDiffAdd (Vec<3> d, SphericalHarmonics<entry_type> & res, real_type scale, real_type invscale) const
  {
    // static Timer t("mptool Directional Diff Add"); RegionTimer rg(t);
    
    real_type fx = d(0);
    real_type fy = d(1);
    real_type fz = d(2);
      
    for (int n = 0; n < order; n++)
      for (int m = -n; m <= n; m++)
        {
          real_type amn = CalcAmn(m,n);
          real_type bmn1 = CalcBmn(-m-1, n+1);
          real_type bmn2 = CalcBmn(m-1,n+1);
            
          res.Coef(n+1, m-1) += invscale * complex_type(0.5*fx,0.5*fy)*bmn2 * Coef(n,m);
          res.Coef(n+1, m  ) -= invscale * fz*amn * Coef(n,m);                
          res.Coef(n+1, m+1) += invscale * complex_type(0.5*fx,-0.5*fy)*bmn1 * Coef(n,m);
            
          res.Coef(n, m) += scale * complex_type(-0.5*fx,0.5*fy)*bmn2 * Coef(n+1,m-1);
          res.Coef(n, m) += scale * fz*amn * Coef(n+1,m);
          res.Coef(n, m) += scale * complex_type(-0.5*fx,-0.5*fy)*bmn1 * Coef(n+1,m+1);
        }
  }

  template <typename TSCAL>
  void DirectionalDiffAdd (int order, Vec<3,SIMD<double,FMM_SW>> d,
                           FlatVector<SIMD<TSCAL,FMM_SW>> coefs, FlatVector<SIMD<TSCAL,FMM_SW>> res,
                           typename SphericalHarmonics<TSCAL>::real_type scale,
                           typename SphericalHarmonics<TSCAL>::real_type invscale)
  {
    using TC = SIMD<TSCAL,FMM_SW>;
    using SH = SphericalHarmonics<TSCAL>;
    using real_type = typename SH::real_type;
    using TR = SIMD<real_type,FMM_SW>;
    TR fx = RoundSIMD<real_type>(d(0)), fy = RoundSIMD<real_type>(d(1)), fz = RoundSIMD<real_type>(d(2));
    real_type h = 0.5;
    // the factors of the member function in front of amn, bmn
    TC ifp = invscale * TC(h*fx, h*fy), ifm = invscale * TC(h*fx, -h*fy);
    TC sfp = scale * TC(-h*fx, h*fy), sfm = scale * TC(-h*fx, -h*fy);
    TR ifz = invscale * fz, sfz = scale * fz;

    for (int n = 0; n < order; n++)
      for (int m = -n; m <= n; m++)
        {
          real_type amn = SH::CalcAmn(m,n);
          real_type bmn1 = SH::CalcBmn(-m-1, n+1);
          real_type bmn2 = SH::CalcBmn(m-1,n+1);
          size_t i = n*(n+1)+m, i1 = (n+1)*(n+2)+m;   // (n,m), (n+1,m)
          TC c = coefs(i);

          res(i1-1) += ifp*bmn2 * c;
          res(i1) -= ifz*amn * c;
          res(i1+1) += ifm*bmn1 * c;

          res(i) += sfp*bmn2 * coefs(i1-1);
          res(i) += sfz*amn * coefs(i1);
          res(i) += sfm*bmn1 * coefs(i1+1);
        }
  }

  template void DirectionalDiffAdd<Complex> (int, Vec<3,SIMD<double,FMM_SW>>, FlatVector<SIMD<Complex,FMM_SW>>,
                                             FlatVector<SIMD<Complex,FMM_SW>>, double, double);
  template void DirectionalDiffAdd<Complex32> (int, Vec<3,SIMD<double,FMM_SW>>, FlatVector<SIMD<Complex32,FMM_SW>>,
                                               FlatVector<SIMD<Complex32,FMM_SW>>, float, float);


  template <typename entry_type>
  void SphericalHarmonics<entry_type> :: FlipZ ()
  {
    throw Exception ("FlipZ not correct!!");
    for (int n = 1; n <= order; n+=2)
      CoefsN(n) *= -1;
  }
  


  template <typename entry_type>
  void SphericalHarmonics<entry_type> :: RotateZ (double alpha)
  {
    // static Timer t("mptool sh RotateZ"); RegionTimer rg(t);
    if (order < 0) return;

    VectorMem<40,complex_type> exp_imalpha(order+1);
    complex_type exp_ialpha(cos(alpha), sin(alpha));
    complex_type prod = 1.0;
    for (int i = 0; i <= order; i++)
      {
        exp_imalpha(i) = prod;
        prod *= exp_ialpha;
      }

    int ii = 0;
    for (int n = 0; n <= order; n++)
      {
        for (int m = -n; m < 0; m++, ii++)
          coefs(ii) *= conj(exp_imalpha(-m));
        for (int m = 0; m <= n; m++, ii++)
          coefs(ii) *= exp_imalpha(m);
      }
  }



  template <typename SH, typename APPLY>
  static void RotateYImpl (SH & sh, double alpha, bool parallel, APPLY apply)
  {
    using real_type = typename SH::real_type;
    int order = sh.Order();
    // scratch of transformN(order): Dmn, trafo, tmp, and the coefficient copy in apply
    auto coefs = sh.Coefs();
    size_t coef_bytes = coefs.Height()*coefs.Width()*sizeof(*coefs.Data()) / sqr(order+1);
    size_t nbytes = sizeof(real_type)*(2*order+1 + (order+1)*(2*order+1)) + sizeof(double)*(order+2)
      + coef_bytes*(2*order+1) + 256;
    size_t legbytes = sizeof(double)*sqr(order+2) + 64;
    TempHeap lh(parallel ? legbytes : legbytes+nbytes);
    // static Timer t("mptool sh RotateY"+ToString(sizeof(entry_type)/sizeof(Complex)));
    // RegionTimer rg(t, order);
    
    
    /*
      static std::map<int, unique_ptr<Timer<>>> timers;
      static std::map<int, unique_ptr<Timer<>>> timerstrafo;      
      if (timers.find(order)==timers.end())
      {
      timers[order] = make_unique<Timer<>> (string("mptools sh RotateY ")+ToString(order));
      timerstrafo[order] = make_unique<Timer<>> (string("mptools sh RotateY trafo ")+ToString(order));
      }
      RegionTimer rg(*timers[order]);
    */
    double s = sin(alpha);
    double c = cos(alpha);

    FlatMatrix<> normalized_leg_func(order+2, order+2, lh);
    NormalizedLegendreFunctions::EvalAll(order+1, c, normalized_leg_func);

    if (alpha < 0)
      for (int i = 1; i <= order+1; i+=2)
        normalized_leg_func.Col(i) *= -1;
      
    // cout << "leg = " << endl << normalized_leg_func << endl;

    // for (int n=1; n <= order; n++)
    auto transformN = [normalized_leg_func,s,c,order,&sh,apply] (int n, LocalHeap & lh)
      {
        HeapReset hr(lh);
          
        FlatVector<real_type> Dmn(2*order+1, lh);
        FlatMatrix<real_type,RowMajor> trafo(n+1, 2*n+1, lh);
        /*
          Recursive Computation of Spherical Harmonic Rotation Coefficients of Large Degree
          Nail A. Gumerov and Ramani Duraiswami
          within Excursions in Harmonic Analysis, Volume 3
            
          page 130 
        */

        // Step 2
        // H(0,m)
        trafo.Col(n) = 1.0/sqrt(2*n+1) * normalized_leg_func.Row(n).Range(n+1);
        for (int m = 1; m <= n; m += 2) trafo(m,n) *= -1;
        // Step 3
        // H(1,m)
        FlatVector<double> tmp = 1.0/sqrt(2*n+3) * normalized_leg_func.Row(n+1).Range(n+2) | lh;
        for (int m = 1; m < tmp.Size(); m += 2) tmp(m) *= -1;
        for (int m = 1; m <= n; m++)
          trafo.Col(n+1)(m) = 1/sh.CalcBmn(0,n+1) * (  sh.CalcBmn(-m-1, n+1)*(1-c)/2 * tmp(m+1)
                                                       - sh.CalcBmn(m-1,n+1)*(1+c)/2 * tmp(m-1)
                                                       - sh.CalcAmn(m,n) * s*tmp(m));

        // Step 4
        // diamond - recursion
        for (int mp = -n; mp <= n; mp++)
          Dmn(order+mp) = sh.CalcDmn(mp, n);

        for (int mp = 1; mp < n; mp++)
          {
            real_type invDmn = 1.0 / Dmn(order+mp);
            for (int m = mp; m < n; m++)
              trafo(m, n+mp+1) = invDmn  * ( Dmn(order+mp-1) *trafo(m  ,n+mp-1)
                                             -Dmn(order+m-1)*trafo(m-1,n+mp)
                                             +Dmn(order+m)  *trafo(m+1,n+mp));
            int m = n;
            trafo(m, n+mp+1) = invDmn * ( Dmn(order+mp-1,n)*trafo(m  ,n+mp-1)
                                          -Dmn(order+m-1,n)*trafo(m-1,n+mp));
          }
      
        // Step 5
        // diamond - recursion, negative      
        for (int mp = 0; mp > -n; mp--)
          {
            real_type invDmn = 1.0 / Dmn(order+mp-1);
            for (int m = -mp+1; m < n; m++)
              trafo(m, n+mp-1) = invDmn * (  Dmn(order+mp,n)*trafo(m  ,n+mp+1)
                                             +Dmn(order+m-1,n)*trafo(m-1,n+mp)
                                             -Dmn(order+m  ,n)*trafo(m+1,n+mp));
            int m = n;
            trafo(m, n+mp-1) = invDmn * (  Dmn(order+mp,n)*trafo(m  ,n+mp+1)
                                           +Dmn(order+m-1,n)*trafo(m-1,n+mp));
          }

        // RegionTimer rgtrafo(*timerstrafo[order]);                    
        // fold: trafo(m,n+k), trafo(m,n-k) become (T(m,k)+T(m,-k))/2, (T(m,k)-T(m,-k))/2. Both are
        // symmetric in m,k, so Step 6 mirrors them unchanged; row 0 of the differences vanishes
        for (int m = 1; m <= n; m++)
          for (int k = 1; k <= m; k++)
            {
              real_type a = trafo(m,n+k), b = trafo(m,n-k);
              trafo(m,n+k) = 0.5*(a+b);
              trafo(m,n-k) = 0.5*(a-b);
            }

        // Step 6
        // symmetries in m and mp
        for (int m = 0; m <= n; m++)
          {
            auto dst = trafo.Row(m).Range(n+m, n+n+1);
            auto src = trafo.Col(n+m).Range(m, n+1);
            dst = src;
          }
        for (int m = 0; m <= n; m++)
          {
            auto dst = trafo.Row(m).Range(n-n, n-m+1).Reversed();
            auto src = trafo.Col(n-m).Range(m, n+1);
            dst = src;
          }

        apply(n, trafo, lh);
      };


    if (!parallel)
      {
        for (int n = 1; n <= order; n++)
          transformN (n, lh);
      }
    else
      /*
      TaskManager::CreateJob ([this, &lh, transformN] (TaskInfo & ti)
      {
        auto slh = lh.Split();
        for (auto n = ti.task_nr+1; n <= this->order; n += ti.ntasks)
          transformN (n, slh);          
      }, TasksPerThread(4));
      */
      ParallelForRange (IntRange(1,order+1), [transformN,nbytes] (IntRange r)
      {
        // each worker its own heap, Split() would give only 1/nthreads
        TempHeap tlh(nbytes);
        for (auto n : r)
          transformN (n, tlh);
      }, TasksPerThread(4));
  }



  template <typename entry_type>
  void SphericalHarmonics<entry_type> :: RotateY (double alpha, bool parallel)
  {
    auto apply = [this] (int n, FlatMatrix<real_type,RowMajor> trafo, LocalHeap & lh)
      {
        FlatVector<entry_type> cn = CoefsN(n);
        // sums at n+m, differences at n-m of the coefficients of m and -m
        FlatVector<entry_type> sd(2*n+1, lh);
        sd(n) = cn(n);
        for (int m = 1; m <= n; m++)
          {
            sd(n+m) = cn(n+m) + cn(n-m);
            sd(n-m) = cn(n+m) - cn(n-m);
          }

        cn.Range(n, 2*n+1).Slice(0,1) = Trans(trafo.Cols(n, 2*n+1)) * sd.Range(n, 2*n+1);
        cn.Range(0, n) = Trans(trafo.Rows(1, n+1).Cols(0, n)) * sd.Range(0, n).Reversed();

        for (int m = 1; m <= n; m++)
          {
            real_type f = (m % 2) ? -1 : 1;
            entry_type p = cn(n+m), q = cn(n-m);
            cn(n+m) = f*(p+q);
            cn(n-m) = f*(p-q);
          }
      };

    RotateYImpl(*this, alpha, parallel, apply);
  }

  template <typename T>
  inline auto ReversedRows (SliceMatrix<T> m)
  {
    return SliceMatrix<T>(m.Height(), m.Width(), -m.Dist(), m.Addr(m.Height()-1, 0));
  }

  template <typename T>
  inline auto ReversedRows (FlatMatrix<T> m)
  {
    return SliceMatrix<T>(m.Height(), m.Width(), -m.Dist(), m.Addr(m.Height()-1, 0));
  }

  template <typename TSCAL, ORDERING ORD, typename TH, typename TW, typename TDIST>
  inline auto AsReal (MatrixView<TSCAL,ORD,TH,TW,TDIST> m)
  {
    static_assert(ORD == RowMajor);
    using TREAL = typename scal_traits<TSCAL>::TSCAL_REAL;
    size_t dist = m.Width();
    if constexpr (!std::is_same_v<TDIST,unused_dist>)
      dist = m.Dist();
    return SliceMatrix<TREAL> (m.Height(), 2*m.Width(), 2*dist, reinterpret_cast<TREAL*>(m.Addr(0,0)));
  }
  
  // sum = f*(x+y), diff = f*(x-y); may be in place
  template <typename T>
  static void Butterfly (FlatVector<T> x, FlatVector<T> y, FlatVector<T> sum, FlatVector<T> diff, T f)
  {
    using TS = SIMD<T,FMM_SW>;
    size_t i = 0;
    for ( ; i+FMM_SW <= x.Size(); i += FMM_SW)
      {
        TS a(&x(i)), b(&y(i));
        (f*(a+b)).Store(&sum(i));
        (f*(a-b)).Store(&diff(i));
      }
    for ( ; i < x.Size(); i++)
      {
        T a = x(i), b = y(i);
        sum(i) = f*(a+b);
        diff(i) = f*(a-b);
      }
  }

  template <typename TSCAL>
  void SphericalHarmonics<Vector<TSCAL>> :: RotateY (double alpha, bool parallel)
  {
    auto apply = [this] (int n, FlatMatrix<real_type,RowMajor> trafo, LocalHeap & lh)
      {
        auto cn = CoefsN(n);
        // sums at n+m, differences at n-m of the coefficients of m and -m
        FlatMatrix<TSCAL,RowMajor> sd(2*n+1, cn.Width(), lh);
        auto rcn = AsReal(cn), rsd = AsReal(sd);
        rsd.Row(n) = rcn.Row(n);
        for (int m = 1; m <= n; m++)
          Butterfly<real_type> (rcn.Row(n+m), rcn.Row(n-m), rsd.Row(n+m), rsd.Row(n-m), 1);

        rcn.Rows(n, 2*n+1) = Trans(trafo.Cols(n, 2*n+1)) * rsd.Rows(n, 2*n+1);
        rcn.Rows(0, n) = Trans(trafo.Rows(1, n+1).Cols(0, n)) * ReversedRows(rsd.Rows(0, n));

        for (int m = 1; m <= n; m++)
          Butterfly<real_type> (rcn.Row(n+m), rcn.Row(n-m), rcn.Row(n+m), rcn.Row(n-m), (m % 2) ? -1 : 1);
      };

    RotateYImpl(*this, alpha, parallel, apply);
  }


  // Float S->R ShiftZ: the scale exponent j for which the seed column |h_n(x)| sqrt(2n+1) 2^(j n) is equally large
  // at n = 0 and n = N, so it neither grows nor decays exponentially over n and stays in the float range.
  // log2|h_N/h_0| is the sum of log2|h_{n+1}/h_n|; the ratios follow the Hankel recursion and cannot over/underflow.
  int BalancedScaleExponent (int N, Complex x)
  {
    if (N <= 0) return 0;
    Complex r = 1.0/x - Complex(0,1);
    double l = std::log2(std::abs(r));
    for (int n = 1; n < N; n++)
      {
        r = double(2*n+1)/x - 1.0/r;
        l += std::log2(std::abs(r));
      }
    double j = -(l + 0.5*std::log2(2*N+1)) / N;
    return std::isfinite(j) ? int(std::lround(j)) : 0;
  }


  template <typename RADIAL, typename entry_type, typename T_Kappa> template <typename TARGET>
  void SphericalExpansion<RADIAL,entry_type,T_Kappa> :: ShiftZ (double z, SphericalExpansion<TARGET,entry_type,T_Kappa> & target)
  {
    int os = sh.Order();
    int ot = target.SH().Order();

    constexpr bool is_ss = std::is_same<RADIAL,Singular>::value && std::is_same<TARGET,Singular>::value;
    constexpr bool is_sr = std::is_same<RADIAL,Singular>::value && std::is_same<TARGET,Regular>::value;
    constexpr bool is_rr = std::is_same<RADIAL,Regular>::value && std::is_same<TARGET,Regular>::value;
    constexpr bool is_dynamic = std::is_same_v<entry_type,Vector<complex_type>>;
    size_t dim = 1;
    if constexpr (is_dynamic)
      {
        if (Dim() != target.Dim())
          throw Exception("ShiftZ: source and target dimensions differ");
        dim = Dim();
      }

    real_type scale = Scale();
    real_type inv_scale = 1/scale;
    real_type tscale = target.Scale();
    real_type inv_tscale = 1/tscale;
    // Balance the Hankel 1/kappa against kappa in the source coefficients.
    real_type hankel_prefactor = 1;
    if constexpr (is_sr)
      if (abs(kappa) > 0 && abs(kappa) < 1)
        hankel_prefactor = abs(kappa);
    real_type inv_hankel_prefactor = 1/hankel_prefactor;

    target.SH().Coefs()=0.0;

    size_t entry_size = is_dynamic ? sizeof(complex_type)*dim : sizeof(entry_type);
    TempHeap tlh(( 32*( (os+ot+1)*(os+ot+1) + (os+1 + ot+1) ) + 2*entry_size*(os+ot+3)+ 8*4*(os+ot+1) + 500));
    LocalHeap & lh = tlh;

    using trafo_type =
        std::conditional_t<
            is_sr || IsComplex<T_Kappa>(),
            complex_type,
            real_type
        >;
    using trafo_type64 = typename scal_traits<trafo_type>::TSCAL64;

    FlatMatrix<trafo_type> trafo(os+ot+1, max(os,ot)+1, lh);
    FlatMatrix<trafo_type> oldtrafo(os+ot+1, max(os,ot)+1, lh);
    auto make_hv = [&] (int height)
      {
        if constexpr (is_dynamic)
          return FlatMatrix<complex_type,RowMajor>(height, dim, lh);
        else
          return FlatVector<entry_type>(height, lh);
      };
    auto hv1 = make_hv(os+1);
    auto hv2 = make_hv(ot+1);

    trafo = trafo_type(0.0);

    FlatVector<real_type> amn(os+ot+1, lh);
    FlatVector<real_type> tscale_inv_amn(os+ot+1, lh);
    FlatVector<double> powscale(os+ot+1, lh);

    // Float S->R: at the scales s, 1/t the high target degrees of the trafo fall below FLT_MIN. Run the recursion at
    // s' = 1/t' = lambda = max(2^j, s, 1/t) instead, 2^j balancing the ends of the seed column, and convert exactly:
    //   out(n) = fout(n) sum_l trafo'(n,l) fin(l) in(l),  fin(l) = (1/hankel_prefactor) (s/lambda)^l,  fout(n) = ((1/t)/lambda)^n
    // Float S->S, R->R: at s, t the trafo carries (s/t)^n, 2^-n between levels, below FLT_MIN from degree 126 on, and
    // the layer recursion carries that down to low degrees. Run them at the seed's scale instead: S->S at s' = t,
    // fin(l) = (s/t)^l; R->R at t' = s, fout(n) = (s/t)^n.
    // fin <= 1/hankel_prefactor and fout <= 1, computed in double. fout can be far below FLT_MIN, so it is applied as
    // fout_lo(n) * (fout_hi(n) * .) with fout_lo(n) = 1 or FLT_MIN: two normal floats down to fout = 2^-252.
    constexpr bool balanced = std::is_same_v<real_type,float>;
    FlatVector<real_type> fin, fout_hi, fout_lo;
    if constexpr (balanced)
      {
        double rin = 1, rout = 1;
        if constexpr (is_sr)
          {
            double s = scale, tinv = inv_tscale;
            double lambda = std::max ({ std::ldexp(1.0, BalancedScaleExponent (os+ot, kappa*abs(z))), s, tinv });
            rin = s/lambda; rout = tinv/lambda;
            scale = real_type(lambda); inv_scale = real_type(1/lambda);
            tscale = real_type(1/lambda); inv_tscale = real_type(lambda);
          }
        if constexpr (is_ss)
          {
            rin = double(scale)/double(tscale);
            scale = tscale; inv_scale = inv_tscale;
          }
        if constexpr (is_rr)
          {
            rout = double(scale)/double(tscale);
            tscale = scale; inv_tscale = inv_scale;
          }
        fin.AssignMemory (os+1, lh);
        fout_hi.AssignMemory (ot+1, lh);
        fout_lo.AssignMemory (ot+1, lh);
        constexpr float flt_min = std::numeric_limits<float>::min();
        double fi = inv_hankel_prefactor, fo = 1;
        for (int l = 0; l <= os; l++, fi *= rin)
          fin(l) = real_type(fi);
        for (int n = 0; n <= ot; n++, fo *= rout)
          {
            fout_lo(n) = fo < flt_min ? flt_min : 1;
            fout_hi(n) = real_type(fo / fout_lo(n));
          }
      }
    
    // initial values
    if constexpr (is_ss)
      SphericalBessel (os+ot, kappa*abs(z), tscale, trafo.Col(0));
    if constexpr (is_sr)
      {
        if constexpr (balanced)
          {
            FlatVector<Complex> seed(os+ot+1, lh);
            // prefactor 1/inv_hankel_prefactor makes seed * fin(0) exact: no systematic bias on every S->R output
            SphericalHankel1 (os+ot, kappa*abs(z), double(inv_tscale), seed, 1/double(inv_hankel_prefactor));
            for (int l = 0; l <= os+ot; l++) trafo(l,0) = complex_type(seed(l));
          }
        else
          SphericalHankel1 (os+ot, kappa*abs(z), inv_tscale, trafo.Col(0), hankel_prefactor);
      }
    if constexpr (is_rr)
    {
      std::swap(scale, inv_tscale);
      std::swap(tscale, inv_scale);
      z = -z;
      SphericalBessel (os+ot, kappa*abs(z), tscale, trafo.Col(0));
    }

    const real_type scale_tscale = scale*tscale;
    const real_type scale_inv_tscale = scale*inv_tscale;
    const real_type scale2 = scale*scale;
    const real_type inv_tscale2 = inv_tscale*inv_tscale;
    const real_type inv_scale_inv_tscale = inv_scale*inv_tscale;

    // Scale powers can exceed FP32 range; multiply in FP64 before narrowing.
    double scaleprod = -double(scale)*tscale;
    double prod = 1;
    for (int i = 0; i <= max(os,ot); i++, prod *= scaleprod)
      powscale(i) = prod;
    
    // (185) from paper 'fast, exact, stable, Gumerov+Duraiswami
    if (z < 0)
      for (int l = 1; l < trafo.Height(); l+=2)
        trafo(l,0) *= -1;
    
    for (int l = 0; l <= os+ot; l++)
      trafo(l,0) *= sqrt(2*l+1);

    if (os > 0)
    {
      for (int l = 1; l < os+ot; l++)
        trafo(l,1) = -sh.CalcAmn(0,l)/sh.CalcAmn(0,0)*scale_tscale*trafo(l+1,0)
          +sh.CalcAmn(0,l-1)/sh.CalcAmn(0,0)*scale_inv_tscale*trafo(l-1,0);
      trafo(0,1) = powscale(1)*trafo_type64(trafo(1,0));
    }

    for (int n = 1; n < trafo.Width()-1; n++)
    {
      for (int l = n; l < os+ot-n; l++)
        trafo(l,n+1) = -sh.CalcAmn(0,l)/sh.CalcAmn(0,n)*scale_tscale*trafo(l+1,n)
          +sh.CalcAmn(0,l-1)/sh.CalcAmn(0,n)*scale_inv_tscale*trafo(l-1,n)
          +sh.CalcAmn(0,n-1)/sh.CalcAmn(0,n)*scale2*trafo(l,n-1);
      trafo(0,n+1) = powscale(n+1)*trafo_type64(trafo(n+1,0));
    }

    // use symmetry of matrix (up to scaling)
    for (int n = 0; n < trafo.Width(); n++)
      for (int l = n+1; l < trafo.Width(); l++)
        trafo(n,l) = powscale(l-n) * trafo_type64(trafo(l,n));

    auto apply = [&] (int sm)
      {
        int m = abs(sm);
        if constexpr (is_dynamic)
          {
            for (int n = m; n <= os; n++)
              if constexpr (balanced)
                hv1.Row(n) = fin(n)*sh.Coef(n,sm);
              else
                hv1.Row(n) = inv_hankel_prefactor*sh.Coef(n,sm);

            if constexpr (std::is_same_v<trafo_type,real_type>)
              {
                FlatMatrix<real_type,RowMajor> hv1_real(hv1.Height(), 2*hv1.Width(), reinterpret_cast<real_type*>(hv1.Data()));
                FlatMatrix<real_type,RowMajor> hv2_real(hv2.Height(), 2*hv2.Width(), reinterpret_cast<real_type*>(hv2.Data()));
                if constexpr (is_rr)
                  hv2_real.Rows(m,ot+1) = Trans(trafo.Rows(m,os+1).Cols(m,ot+1)) * hv1_real.Rows(m,os+1);
                else
                  hv2_real.Rows(m,ot+1) = trafo.Rows(m,ot+1).Cols(m,os+1) * hv1_real.Rows(m,os+1);
              }
            else
              {
                if constexpr (is_rr)
                  hv2.Rows(m,ot+1) = Trans(trafo.Rows(m,os+1).Cols(m,ot+1)) * hv1.Rows(m,os+1);
                else
                  hv2.Rows(m,ot+1) = trafo.Rows(m,ot+1).Cols(m,os+1) * hv1.Rows(m,os+1);
              }

            for (int n = m; n <= ot; n++)
              if constexpr (balanced)
                target.SH().Coef(n,sm) = fout_lo(n) * (fout_hi(n) * hv2.Row(n));
              else
                target.SH().Coef(n,sm) = hv2.Row(n);
          }
        else
          {
            for (int n = m; n <= os; n++)
              if constexpr (balanced)
                hv1(n) = fin(n)*sh.Coef(n,sm);
              else
                hv1(n) = inv_hankel_prefactor*sh.Coef(n,sm);

            if constexpr (is_rr)
              hv2.Range(m,ot+1) = Trans(trafo.Rows(m,os+1).Cols(m,ot+1)) * hv1.Range(m,os+1);
            else
              hv2.Range(m,ot+1) = trafo.Rows(m,ot+1).Cols(m,os+1) * hv1.Range(m,os+1);

            for (int n = m; n <= ot; n++)
              if constexpr (balanced)
                target.SH().Coef(n,sm) = fout_lo(n) * (fout_hi(n) * hv2(n));
              else
                target.SH().Coef(n,sm) = hv2(n);
          }
      };

    apply(0);
    
    // recursion over m
    for (int m = 1; m <= min(os,ot); m++)
    {
      for (int l = m-1; l < os+ot-m; l++)
      {
        amn(l) = sh.CalcAmn(m,l);
        tscale_inv_amn(l) = tscale/amn(l);
      }

      trafo.Swap (oldtrafo);
        
      // fill recursive formula (187)
      for (int l = m; l <= trafo.Height()-1-m; l++)
        trafo(l,m) = sh.CalcBmn(-m,l)/sh.CalcBmn(-m,m)*scale_inv_tscale*oldtrafo(l-1,m-1)
          -sh.CalcBmn(m-1,l+1)/sh.CalcBmn(-m,m)*scale_tscale*oldtrafo(l+1,m-1);

      if constexpr (is_sr)
      {
        // Outgoing Hankel translations are stable in the upward direction:
        // two low-l walls with (182), then fill with (181).
        for (int wall = 1; wall <= 2; wall++)
        {
          int wall_start_l = m+wall;
          if (m+1 < trafo.Width())
            trafo(wall_start_l,m+1) = -sh.CalcBmn(m-1,wall_start_l+1)/sh.CalcBmn(-m,m+1)*scale_tscale*oldtrafo(wall_start_l+1,m)
              +sh.CalcBmn(-m,wall_start_l)/sh.CalcBmn(-m,m+1)*scale_inv_tscale*oldtrafo(wall_start_l-1,m);

          for (int n = m+1; n < trafo.Width()-1; n++)
          {
            int l = n+wall;
            trafo(l,n+1) = sh.CalcBmn(m-1,n)/sh.CalcBmn(-m,n+1)*scale2*trafo(l,n-1)
              -sh.CalcBmn(m-1,l+1)/sh.CalcBmn(-m,n+1)*scale_tscale*oldtrafo(l+1,n)
              +sh.CalcBmn(-m,l)/sh.CalcBmn(-m,n+1)*scale_inv_tscale*oldtrafo(l-1,n);
            trafo(l+1,n) = amn(l-1)/amn(l)*inv_tscale2*trafo(l-1,n)
              +amn(n-1)/amn(l)*scale_inv_tscale*trafo(l,n-1)
              -amn(n)/amn(l)*inv_scale_inv_tscale*trafo(l,n+1);
          }
        }

        for (int l = m; l < trafo.Height()-1; l++)
          for (int n = m+1; n < min<int>(trafo.Height()-1-l,l-1); n++)
            trafo(l+1,n) = amn(l-1)/amn(l)*inv_tscale2*trafo(l-1,n)
              +amn(n-1)/amn(l)*scale_inv_tscale*trafo(l,n-1)
              -amn(n)/amn(l)*inv_scale_inv_tscale*trafo(l,n+1);
      }
      else
      {
        // Regular Bessel translations are stable in the downward direction:
        // two high-l walls with (182), then fill with (181).
        for (int wall = 1; wall <= 2; wall++)
        {
          int wall_start_l = os+ot-m-wall;
          if (m < trafo.Width()-wall)
            trafo(wall_start_l,m+1) = scale/sh.CalcBmn(-m,m+1) *
              (-sh.CalcBmn(m-1,wall_start_l+1)*tscale*oldtrafo(wall_start_l+1,m)
               + sh.CalcBmn(-m,wall_start_l)*inv_tscale*oldtrafo(wall_start_l-1,m));

          for (int n = m+1; n < trafo.Width()-wall; n++)
          {
            int l = os+ot-n-wall;
            trafo(l,n+1) = scale/sh.CalcBmn(-m,n+1) *
              (sh.CalcBmn(m-1,n)*scale*trafo(l,n-1)
               - sh.CalcBmn(m-1,l+1)*tscale*oldtrafo(l+1,n)
               + sh.CalcBmn(-m,l)*inv_tscale*oldtrafo(l-1,n));
            trafo(l-1,n) = tscale_inv_amn(l-1) *
              (amn(l)*tscale*trafo(l+1,n)
               - amn(n-1)*scale*trafo(l,n-1)
               + amn(n)*inv_scale*trafo(l,n+1));
          }
        }

        for (int l = os+ot-m; l >= m; l--)
          for (int n = m+1; n < min<int>(os+ot-l,l); n++)
            trafo(l-1,n) = tscale_inv_amn(l-1) *
              (amn(l)*tscale*trafo(l+1,n)
               - amn(n-1)*scale*trafo(l,n-1)
               + amn(n)*inv_scale*trafo(l,n+1));
      }

      int symmetry_order = is_rr ? ot : os;
      for (int n = m; n < symmetry_order; n++)
        for (int l = n+1; l <= symmetry_order; l++)
          trafo(n,l) = powscale(l-n) * trafo_type64(trafo(l,n));

      apply(m);
      apply(-m);
      }
  }


  
  
  

  template void SphericalExpansion<Regular> :: ShiftZ (double z, SphericalExpansion<Regular> & target);
  template void SphericalExpansion<Singular> :: ShiftZ (double z, SphericalExpansion<Regular> & target);  
  template void SphericalExpansion<Singular> :: ShiftZ (double z, SphericalExpansion<Singular> & target);

  template void SphericalExpansion<Regular,Vec<1,Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<1,Complex>> & target);
  template void SphericalExpansion<Singular,Vec<1,Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<1,Complex>> & target);  
  template void SphericalExpansion<Singular,Vec<1,Complex>> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<1,Complex>> & target);

  template void SphericalExpansion<Regular,Vec<1,Complex32>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<1,Complex32>> & target);
  template void SphericalExpansion<Singular,Vec<1,Complex32>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<1,Complex32>> & target);
  template void SphericalExpansion<Singular,Vec<1,Complex32>> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<1,Complex32>> & target);

  template void SphericalExpansion<Regular,Vec<3,Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<3,Complex>> & target);
  template void SphericalExpansion<Singular,Vec<3,Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<3,Complex>> & target);  
  template void SphericalExpansion<Singular,Vec<3,Complex>> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<3,Complex>> & target);
  template void SphericalExpansion<Regular,Vec<3,Complex32>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<3,Complex32>> & target);
  template void SphericalExpansion<Singular,Vec<3,Complex32>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<3,Complex32>> & target);
  template void SphericalExpansion<Singular,Vec<3,Complex32>> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<3,Complex32>> & target);

  template void SphericalExpansion<Regular,Vec<4,Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<4,Complex>> & target);
  template void SphericalExpansion<Singular,Vec<4,Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<4,Complex>> & target);  
  template void SphericalExpansion<Singular,Vec<4,Complex>> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<4,Complex>> & target);

  template void SphericalExpansion<Regular,Vec<6,Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<6,Complex>> & target);
  template void SphericalExpansion<Singular,Vec<6,Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<6,Complex>> & target);
  template void SphericalExpansion<Singular,Vec<6,Complex>> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<6,Complex>> & target);
  template void SphericalExpansion<Regular,Vec<6,Complex32>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<6,Complex32>> & target);
  template void SphericalExpansion<Singular,Vec<6,Complex32>> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<6,Complex32>> & target);
  template void SphericalExpansion<Singular,Vec<6,Complex32>> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<6,Complex32>> & target);

  template void SphericalExpansion<Regular,Vector<Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vector<Complex>> & target);
  template void SphericalExpansion<Singular,Vector<Complex>> :: ShiftZ (double z, SphericalExpansion<Regular,Vector<Complex>> & target);
  template void SphericalExpansion<Singular,Vector<Complex>> :: ShiftZ (double z, SphericalExpansion<Singular,Vector<Complex>> & target);

  template void SphericalExpansion<Regular,Vector<Complex32>> :: ShiftZ (double z, SphericalExpansion<Regular,Vector<Complex32>> & target);
  template void SphericalExpansion<Singular,Vector<Complex32>> :: ShiftZ (double z, SphericalExpansion<Regular,Vector<Complex32>> & target);
  template void SphericalExpansion<Singular,Vector<Complex32>> :: ShiftZ (double z, SphericalExpansion<Singular,Vector<Complex32>> & target);


  template void SphericalExpansion<Regular,Complex,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Complex,Complex> & target);
  template void SphericalExpansion<Singular,Complex,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Complex,Complex> & target);
  template void SphericalExpansion<Singular,Complex,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Complex,Complex> & target);

  template void SphericalExpansion<Regular,Vec<1,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<1,Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<1,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<1,Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<1,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<1,Complex>,Complex> & target);
  template void SphericalExpansion<Regular,Vec<1,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<1,Complex32>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<1,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<1,Complex32>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<1,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<1,Complex32>,Complex> & target);

  template void SphericalExpansion<Regular,Vec<3,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<3,Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<3,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<3,Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<3,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<3,Complex>,Complex> & target);
  template void SphericalExpansion<Regular,Vec<3,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<3,Complex32>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<3,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<3,Complex32>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<3,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<3,Complex32>,Complex> & target);

  template void SphericalExpansion<Regular,Vec<4,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<4,Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<4,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<4,Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<4,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<4,Complex>,Complex> & target);

  template void SphericalExpansion<Regular,Vec<6,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<6,Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<6,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<6,Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<6,Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<6,Complex>,Complex> & target);
  template void SphericalExpansion<Regular,Vec<6,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<6,Complex32>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<6,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vec<6,Complex32>,Complex> & target);
  template void SphericalExpansion<Singular,Vec<6,Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vec<6,Complex32>,Complex> & target);

  template void SphericalExpansion<Regular,Vector<Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vector<Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vector<Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vector<Complex>,Complex> & target);
  template void SphericalExpansion<Singular,Vector<Complex>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vector<Complex>,Complex> & target);
  template void SphericalExpansion<Regular,Vector<Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vector<Complex32>,Complex> & target);
  template void SphericalExpansion<Singular,Vector<Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Regular,Vector<Complex32>,Complex> & target);
  template void SphericalExpansion<Singular,Vector<Complex32>,Complex> :: ShiftZ (double z, SphericalExpansion<Singular,Vector<Complex32>,Complex> & target);





  template void besseljs3d (int, double, double, SliceVector<double>, SliceVector<double>);
  template void besseljs3d (int, float, double, SliceVector<float>, SliceVector<float>);
  template void besseljs3d (int, Complex, double, SliceVector<Complex>, SliceVector<Complex>);
  template void besseljs3d (int, Complex32, double, SliceVector<Complex32>, SliceVector<Complex32>);


  /* ************************************** Multipole class ******************************* */

  template <typename RADIAL, typename entry_type, typename T_Kappa>
  entry_type SphericalExpansion<RADIAL,entry_type,T_Kappa> :: Eval (Vec<3> x) const
  {
    if (sh.Order() < 0) return entry_type{0.0};

    Vector<complex_type> radial(sh.Order()+1);
    Vector<entry_type> shvals(sh.Order()+1);
      
    // RADIAL::Eval(sh.Order(), kappa*L2Norm(x), scale, radial);
    RADIAL::Eval(sh.Order(), kappa*L2Norm(x), Scale(), radial);
    sh.EvalOrders (x, shvals);
      
    entry_type sum{0.0};
    for (int i = 0; i <= sh.Order(); i++)
      sum +=  radial(i) * shvals(i);

    return sum;
  }

  template <typename RADIAL, typename entry_type, typename T_Kappa>
  entry_type SphericalExpansion<RADIAL,entry_type,T_Kappa> :: EvalDirectionalDerivative (Vec<3> x, Vec<3> d) const
  {
    auto grad = EvalGradient(x);
    return real_type(d(0))*grad(0) + real_type(d(1))*grad(1) + real_type(d(2))*grad(2);
  }

  template <typename RADIAL, typename entry_type, typename T_Kappa>
  Vec<3,entry_type> SphericalExpansion<RADIAL,entry_type,T_Kappa> :: EvalGradient (Vec<3> x) const
  {
    // kappa sum_nm a_nm grad B_nm(x), basis B = radial * Y; grad B_nm by the recursion of DirectionalDiffAdd, transposed:
    // d/dd = kappa ((dx+i dy)/2 Sp + (dx-i dy)/2 Sm + dz Sz)
    using SH = SphericalHarmonics<entry_type>;
    Vec<3,entry_type> grad(entry_type{0.0});
    int order = sh.Order();
    if (order < 0) return grad;
    auto & lh = TLHeap();
    HeapReset hr(lh);
    FlatVector<complex_type> radial(order+1, lh);
    FlatVector<complex_type> basis(sqr(order+1), lh);
    RADIAL::Eval(order, kappa*L2Norm(x), Scale(), radial);
    sh.Calc(x, basis);
    for (int n = 0; n <= order; n++)
      for (int i = n*n; i < (n+1)*(n+1); i++)
        basis(i) *= radial(n);

    auto a = sh.Coefs();
    real_type s = Scale(), is = 1/s;
    entry_type Sp{0.0}, Sm{0.0}, Sz{0.0};
    for (int n = 0; n < order; n++)
      for (int m = -n; m <= n; m++)
        {
          real_type amn = SH::CalcAmn(m,n), bmn1 = SH::CalcBmn(-m-1, n+1), bmn2 = SH::CalcBmn(m-1, n+1);
          size_t i = n*(n+1)+m, i1 = (n+1)*(n+2)+m;
          complex_type bi = basis(i);
          Sp += basis(i1-1) * ((is*bmn2) * a(i)) - bi * ((s*bmn1) * a(i1+1));
          Sm += basis(i1+1) * ((is*bmn1) * a(i)) - bi * ((s*bmn2) * a(i1-1));
          Sz += bi * ((s*amn) * a(i1)) - basis(i1) * ((is*amn) * a(i));
        }
    complex_type k(kappa);
    grad(0) = (real_type(0.5)*k) * (Sp+Sm);
    grad(1) = (real_type(0.5)*k*complex_type(0,1)) * (Sp-Sm);
    grad(2) = k * Sz;
    return grad;
  }


  template <typename RADIAL, typename entry_type, typename T_Kappa>
  void SphericalExpansion<RADIAL,entry_type,T_Kappa> :: AddCharge (Vec<3> x, entry_type c)
  {
    // static Timer t("mptool AddCharge"); RegionTimer reg(t);
    
    if constexpr (!std::is_same<RADIAL,Singular>())
      throw Exception("AddCharge assumes singular MP");
    
    using radial_type = std::conditional_t<IsComplex<T_Kappa>(),complex_type,real_type>;
    auto & lh = TLHeap();
    HeapReset hr(lh);
    FlatVector<radial_type> radial(sh.Order()+1, lh);
    FlatVector<complex_type> sh_shapes(sqr (sh.Order()+1), lh);
    
    // SphericalBessel(sh.Order(), kappa*L2Norm(x), Scale(), radial);
    besseljs3d<radial_type>(sh.Order(), radial_type(kappa)*real_type(L2Norm(x)), Scale(), radial);
    sh.Calc(x, sh_shapes);

    for (int i = 0; i <= sh.Order(); i++)
      {
        entry_type radc = complex_type(kappa)*radial(i) * complex_type(0,1) * c;
        for (auto j : IntRange(sqr(i), sqr(i+1)))
          sh.Coefs()(j) += Conj(sh_shapes(j)) * radc;
      }
  }

  template <typename RADIAL, typename entry_type, typename T_Kappa>
  void SphericalExpansion<RADIAL, entry_type, T_Kappa> :: AddDipole (Vec<3> x, Vec<3> d, entry_type c)
  {
    // static Timer t("mptool AddDipole"); RegionTimer rg(t);      
    /*
      double eps = 1e-4;
      AddCharge(x+eps*d, -c/(2*eps));
      AddCharge(x-eps*d, c/(2*eps));
      return;
    */
      
    if constexpr (!std::is_same<RADIAL,Singular>())
      throw Exception("AddDipole assumes singular MP");

    auto & lh = TLHeap();
    HeapReset hr(lh);
    SphericalExpansion<Singular, entry_type, T_Kappa> tmp(Order(), kappa, RTyp(), lh);
    if constexpr (std::is_same_v<real_type,float>)
      {
        // kappa^2 c underflows in float for Laplace (kappa = 1e-16): only the phase of the second kappa here,
        // |kappa| in the derivative's factors
        double k = abs(kappa), s = Scale();
        tmp.AddCharge(x, complex_type(kappa/k)*c);
        tmp.SH().DirectionalDiffAdd (d, this->SH(), real_type(k*s), real_type(k/s));
      }
    else
      {
        tmp.AddCharge(x, complex_type(kappa)*c);
        tmp.SH().DirectionalDiffAdd (d, this->SH(), Scale());
      }
  }


  template <typename RADIAL, typename entry_type, typename T_Kappa>
  void SphericalExpansion<RADIAL, entry_type, T_Kappa> :: AddPlaneWave (Vec<3> d, entry_type c)
  {
    if constexpr (!std::is_same<RADIAL,Regular>())
      throw Exception("AddPlaneWave assumes regular MP");

    auto & lh = TLHeap();
    HeapReset hr(lh);
    SphericalExpansion<RADIAL, entry_type, T_Kappa> tmp(Order(), kappa, RTyp(), lh);
    entry_type fac = complex_type(kappa) / real_type(sqrt(M_PI)) * c;
    for (int i = 0; i <= Order(); i++)
      {
        tmp.Coef(i,0) += real_type(sqrt(2*i+1)) * fac;
        fac *= complex_type(0,1);
      }

    auto [theta, phi] = SH().Polar(d);
    tmp.SH().RotateY(-theta);
    tmp.SH().RotateZ(-phi);
    this->SH().Coefs() += tmp.SH().Coefs();
  }


  
  
  template <typename RADIAL, typename entry_type, typename T_Kappa>
  void SphericalExpansion<RADIAL, entry_type, T_Kappa> :: AddCurrent (Vec<3> sp, Vec<3> ep, complex_type j, int num)
  {
    if constexpr (!std::is_same<RADIAL,Singular>() || !std::is_same<entry_type, Vec<3,complex_type>>())
      throw Exception("AddCurrent needs a singular vectorial MP");

    Vec<3> tau = ep-sp;
    Vec<3> tau_num = 1.0/num *  tau;
    for (int i = 0; i < num; i++)
      {
        for (int k = 0; k < 3; k++)
          {
            Vec<3> ek{0.0}; ek(k) = 1;
            Vec<3> cp = Cross(tau, ek);
            Vec<3,complex_type> source{0.0};
            source(k) = j/real_type(num);
            if constexpr (std::is_same<entry_type, Vec<3,complex_type>>())
              AddDipole (sp+(i+0.5)*tau_num, cp, source);
          }
      }
  }



  template class SphericalHarmonics<Complex>;
  template class SphericalHarmonics<Vector<Complex>>;
  template class SphericalHarmonics<Vector<Complex32>>;
  template class SphericalHarmonics<Vec<1,Complex>>;    
  template class SphericalHarmonics<Vec<1,Complex32>>;
  template class SphericalHarmonics<Vec<3,Complex>>;  
  template class SphericalHarmonics<Vec<3,Complex32>>;
  template class SphericalHarmonics<Vec<4,Complex>>;
  template class SphericalHarmonics<Vec<6,Complex>>;
  template class SphericalHarmonics<Vec<6,Complex32>>;

  template class SphericalExpansion<Singular>;
  template class SphericalExpansion<Regular>;
  template class SphericalExpansion<Singular, Vec<1,Complex>>;
  template class SphericalExpansion<Regular, Vec<1,Complex>>;    
  template class SphericalExpansion<Singular, Vec<1,Complex32>>;
  template class SphericalExpansion<Regular, Vec<1,Complex32>>;
  template class SphericalExpansion<Singular, Vec<3,Complex>>;
  template class SphericalExpansion<Regular, Vec<3,Complex>>;    
  template class SphericalExpansion<Singular, Vec<3,Complex32>>;
  template class SphericalExpansion<Regular, Vec<3,Complex32>>;
  template class SphericalExpansion<Singular, Vec<4,Complex>>;
  template class SphericalExpansion<Regular, Vec<4,Complex>>;    
  template class SphericalExpansion<Singular, Vec<6,Complex>>;
  template class SphericalExpansion<Regular, Vec<6,Complex>>;
  template class SphericalExpansion<Singular, Vec<6,Complex32>>;
  template class SphericalExpansion<Regular, Vec<6,Complex32>>;

  template class SphericalExpansion<Singular, Complex, Complex>;
  template class SphericalExpansion<Regular, Complex, Complex>;
  template class SphericalExpansion<Singular, Vec<1,Complex>, Complex>;
  template class SphericalExpansion<Regular, Vec<1,Complex>, Complex>;
  template class SphericalExpansion<Singular, Vec<1,Complex32>, Complex>;
  template class SphericalExpansion<Regular, Vec<1,Complex32>, Complex>;
  template class SphericalExpansion<Singular, Vec<3,Complex>, Complex>;
  template class SphericalExpansion<Regular, Vec<3,Complex>, Complex>;
  template class SphericalExpansion<Singular, Vec<3,Complex32>, Complex>;
  template class SphericalExpansion<Regular, Vec<3,Complex32>, Complex>;
  template class SphericalExpansion<Singular, Vec<4,Complex>, Complex>;
  template class SphericalExpansion<Regular, Vec<4,Complex>, Complex>;
  template class SphericalExpansion<Singular, Vec<6,Complex>, Complex>;
  template class SphericalExpansion<Regular, Vec<6,Complex>, Complex>;
  template class SphericalExpansion<Singular, Vec<6,Complex32>, Complex>;
  template class SphericalExpansion<Regular, Vec<6,Complex32>, Complex>;

  

  template class SingularMLExpansion<Complex>;
  template class SingularMLExpansion<Vec<3,Complex>>;

  
}
