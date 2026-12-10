#include <finiteelement.hpp>
#include <analytic_integrals.hpp>


namespace ngsbem
{
  using namespace ngfem;

  /*
    Analytical computation of boundary integrals for the Helmholtz
    equation in three dimensions
    Gumerov+Duraiswami, 21
    
    G = 1 / 4pi / |x-y|
    xhat ... projection of x to plane
    r = |x-y|, rho = |xhat-y|,  r^2 = rho^2 + h^2
    
    using surface div-theorem:
    G = div_s f    with
    f = (r-h)/(rho*rho) * (xhat-y)

    \int_E  f*nu ds = H(l-x,y,z)-H(-x,y,z)
    H =  something ( k0, k1, ...)
    km(x,y,z) = z \int r^m / (x^2+z^2) dx   with r = sqrt(x*x+y*y+z*z)
  */
  
  double sign (double s)
  {
    if (s > 0) return 1;
    if (s < 0) return -1;
    return 0;
  }
  double k0 (double x, double y, double z)
  {
    if (z == 0) return 0;
    return sign(z) * atan2 (x, abs(z));
  }

  double log_r_plus_x (double x, double y, double z)
  {
    double r = sqrt(x*x+y*y+z*z);
    if (x < 0)
      {
        // log(r+x) = log(y*y+z*z) - log(r-x), avoids cancellation.
        double rho2 = y*y+z*z;
        if (rho2 == 0) return 0;
        return log(rho2) - log(r-x);
      }
    return log(r+x);
  }

  double k1 (double x, double y, double z)
  {
    double r = sqrt(x*x+y*y+z*z);
    if (z == 0) return 0;
    return y*sign(z) * atan2 (x*y, abs(z)*r) + z * log_r_plus_x(x, y, z);
  }

  double km1 (double x, double y, double z)
  {
    if (z == 0) return 0;    
    double r = sqrt(x*x+y*y+z*z);
    if (y == 0) return sign(z) * x / (abs(z)*r);
    return sgn(z)/y * atan2 (y*x, abs(z)*r);
  }

  double H (double x, double y, double z)
  {
    return 1/(4*M_PI) * (k1(x,y,z) - y * k0(x,y,z));
  }

  double dHdx (double x, double y, double z)
  {
    double den = x*x+z*z;
    if (den == 0) return 0;
    double r = sqrt(x*x+y*y+z*z);
    return -1/(4*M_PI) * z * (r-y) / den;
  }

  double dHdy (double x, double y, double z)
  {
    return 1/(4*M_PI) * (k0(x,y,z) - y * km1(x,y,z));
  }

  double dHdz (double x, double y, double z)
  {
    double den = x*x+z*z;
    double r = sqrt(x*x+y*y+z*z);
    double tangential = (den == 0) ? 0 : x * (r-y) / den;
    return 1/(4*M_PI) * (tangential - log_r_plus_x(x,y,z));
  }
  
    
  double HDL (double x, double y, double z)
  {
    return 1/(4*M_PI) * (y * km1(x,y,z) - sgn(y) * k0(x,y,z));
  }

  double LaplaceSL_Polygon (FlatArray<Vec<3>> vertices, Vec<3> x)
  {
    Vec<3> n = Cross(vertices[1]-vertices[0], vertices[2]-vertices[0]);
    bool reverse = InnerProduct(x-vertices[0], n) < 0;
    if (reverse) n *= -1;
    n /= L2Norm(n);
    auto Vertex = [&] (size_t i) -> const Vec<3> &
    {
      return vertices[reverse && i ? vertices.Size()-i : i];
    };

    auto IntEdge = [=] (Vec<3> ve0, Vec<3> ve1, Vec<3> nu)
    {
      Vec<3> ex = ve1 - ve0; ex /= L2Norm(ex);
      Vec<3> ey = n;
      Vec<3> ez = nu;
      double xp = InnerProduct(x-ve0, ex);
      double yp = InnerProduct(x-ve0, ey);
      double zp = InnerProduct(x-ve0, ez);

      double l = L2Norm(ve0-ve1);
      double anaint = H(l-xp, yp, zp) - H(-xp, yp, zp);
      return anaint;
    };

    double sum = 0;
    for (size_t i = 0; i < vertices.Size(); i++)
      {
        auto ve0 = Vertex(i);
        auto ve1 = Vertex((i+1)%vertices.Size());
        Vec<3> tau = ve1-ve0;
        tau /= L2Norm(tau);
        double intedge = IntEdge (ve0, ve1, Cross(n, tau));
        sum += intedge;
      };
    return sum;
  }


  Vec<3> LaplaceGradSL_Polygon (FlatArray<Vec<3>> vertices, Vec<3> x)
  {
    Vec<3> n = Cross(vertices[1]-vertices[0], vertices[2]-vertices[0]);
    bool reverse = InnerProduct(x-vertices[0], n) < 0;
    if (reverse) n *= -1;
    n /= L2Norm(n);
    auto Vertex = [&] (size_t i) -> const Vec<3> &
    {
      return vertices[reverse && i ? vertices.Size()-i : i];
    };

    auto IntEdge = [=] (Vec<3> ve0, Vec<3> ve1, Vec<3> nu)
    {
      Vec<3> ex = ve1 - ve0; ex /= L2Norm(ex);
      Vec<3> ey = n;
      Vec<3> ez = nu;
      double xp = InnerProduct(x-ve0, ex);
      double yp = InnerProduct(x-ve0, ey);
      double zp = InnerProduct(x-ve0, ez);

      auto HGrad = [=] (double s)
      {
        return -dHdx(s, yp, zp) * ex
          + dHdy(s, yp, zp) * ey
          + dHdz(s, yp, zp) * ez;
      };

      double l = L2Norm(ve0-ve1);
      return HGrad(l-xp) - HGrad(-xp);
    };

    Vec<3> sum { 0.0, 0.0, 0.0 };
    for (size_t i = 0; i < vertices.Size(); i++)
      {
        auto ve0 = Vertex(i);
        auto ve1 = Vertex((i+1)%vertices.Size());
        Vec<3> tau = ve1-ve0;
        tau /= L2Norm(tau);
        sum += IntEdge (ve0, ve1, Cross(tau, n));
      };
    return sum;
  }


  double LaplaceDL_PolygonOriented (FlatArray<Vec<3>> vertices, Vec<3> x,
                                    Vec<3> n, bool reverse)
  {
    auto Vertex = [&] (size_t i) -> const Vec<3> &
    {
      return vertices[reverse && i ? vertices.Size()-i : i];
    };

    auto IntEdge = [=] (Vec<3> ve0, Vec<3> ve1, Vec<3> nu)
    {
      Vec<3> ex = ve1 - ve0; ex /= L2Norm(ex);
      Vec<3> ey = n;
      Vec<3> ez = nu;
      double xp = InnerProduct(x-ve0, ex);
      double yp = InnerProduct(x-ve0, ey);
      double zp = InnerProduct(x-ve0, ez);

      double l = L2Norm(ve0-ve1);
      double anaint = HDL(l-xp, yp, zp) - HDL(-xp, yp, zp);
      return anaint;
    };

    double sum = 0;
    for (size_t i = 0; i < vertices.Size(); i++)
      {
        auto ve0 = Vertex(i);
        auto ve1 = Vertex((i+1)%vertices.Size());
        Vec<3> tau = ve1-ve0;
        tau /= L2Norm(tau);
        double intedge = IntEdge (ve0, ve1, Cross(n, tau));
        sum += intedge;
      };
    return sum;
  }


  double LaplaceDL_Polygon (FlatArray<Vec<3>> vertices, Vec<3> x,
                            Vec<3> source_normal)
  {
    Vec<3> n = Cross(vertices[1]-vertices[0], vertices[2]-vertices[0]);
    bool reverse = InnerProduct(n, source_normal) > 0;
    if (reverse) n *= -1;
    n /= L2Norm(n);
    return LaplaceDL_PolygonOriented(vertices, x, n, reverse);
  }


  /*
    int_P d d^T / (4 pi r^3) dS_y,  d = x-y = h n + rho,  rho = xp-y in the plane.
    rho/r^3 is the tangential gradient of 1/r in y, so integration by parts gives edge integrals:
      int rho/r^3 = sum_e nu_e int_e 1/r,   int rho rho^T/r^3 = sum_e int_e rho nu_e^T/r + P int 1/r
    with nu_e the outward conormal and P = I - n n^T. On edge e, rho = rho_perp - s tau, r^2 = c^2 + s^2.
  */
  Mat<3,3> LaplaceDyadSL_Polygon (FlatArray<Vec<3>> vertices, Vec<3> x)
  {
    Vec<3> n = Cross(vertices[1]-vertices[0], vertices[2]-vertices[0]);
    n /= L2Norm(n);
    double h = InnerProduct(x-vertices[0], n);
    Vec<3> xp = x - h*n;

    Vec<3> J { 0.0, 0.0, 0.0 };
    Mat<3,3> B = 0.0;
    for (size_t i = 0; i < vertices.Size(); i++)
      {
        Vec<3> p = vertices[i];
        Vec<3> q = vertices[(i+1)%vertices.Size()];
        double l = L2Norm(q-p);
        Vec<3> tau = (1/l) * (q-p);
        Vec<3> nu = Cross(tau, n);
        double s0 = -InnerProduct(xp-p, tau);
        double s1 = s0 + l;
        Vec<3> rho_perp = xp - p + s0*tau;
        double c2 = h*h + L2Norm2(rho_perp);
        double c = sqrt(c2);
        // int_e 1/r, dropped where c = 0 since there it only multiplies h = 0 and rho_perp = 0
        double e0 = c2 > 0 ? log_r_plus_x(s1, c, 0) - log_r_plus_x(s0, c, 0) : 0;
        // int_e s/r
        double e1 = l * (s0+s1) / (sqrt(s0*s0+c2) + sqrt(s1*s1+c2));
        J += e0 * nu;
        B += (e0*rho_perp - e1*tau) * Trans(nu);
      }

    Mat<3,3> nn = n * Trans(n);
    Mat<3,3> nJ = n * Trans(J);
    // LaplaceDL_Polygon with source normal n is h/(4 pi) int 1/r^3
    return h*LaplaceDL_Polygon(vertices, x, n) * nn + h/(4*M_PI) * (nJ + Trans(nJ))
      + 1/(4*M_PI) * B + LaplaceSL_Polygon(vertices, x) * (Id<3>() - nn);
  }
}
