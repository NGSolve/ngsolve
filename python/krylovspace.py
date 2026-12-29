
from ngsolve import Projector, Norm, TimeFunction, BaseMatrix, Preconditioner, InnerProduct, \
    Norm, sqrt, Vector, Matrix, BaseVector, BlockVector, BitArray
from typing import Optional, Callable, Union
import logging
from netgen.libngpy._meshing import _PushStatus, _GetStatus, _SetThreadPercentage
from math import log
from cmath import isfinite as _isfinite
import os


if os.name == "nt":
    _clear_line_command = ""
else:
    _clear_line_command = "\33[2K"

linear_solver_param_doc = """
mat : BaseMatrix
  The left hand side of the equation to solve.

pre : Preconditioner, BaseMatrix = None
  If provided, the preconditioner for the system.

freedofs : BitArray = None
  If no preconditioner is provided, the BitArray of the FESpace freedofs must be given.

tol : double = 1e-12
  Relative tolerance for the residuum reduction.

maxiter : int = 100
  Maximum number of iterations, if reached solver will emit a warning.

callback : Callable[[int, float], None] = None
  Callback function that is called with iteration number and residual in each iteration step.

callback_sol : Callable[[BaseVector], None] = None
  Callback function that is called with solution x_k in each iteration step.

printrates : bool = False
  Print iterations to stdout. One can give a string to be passed as an `end`
  argument to the print function, for example:
  >>> printrates="\r"
  will call
  >>> print("iteration = 1, residual = 1e-3", end="\r")
  if "\r" is passed, a final output will also be printed.

plotrates : bool = False
  matplotlib plot of errors (residuals)
"""


class LinearSolverCreator:
    def __init__(self, cls, **kwargs):
        self.cls = cls
        self.kwargs = kwargs
    def __call__(self, mat,pre):
        return self.cls(mat,pre,**self.kwargs)



class LinearSolver(BaseMatrix):
    __doc__ = """Base class for linear solvers.
""" + linear_solver_param_doc
    name = "LinearSolver"
    def __init__(self, mat : BaseMatrix,
                 pre : Optional[Preconditioner] = None,
                 freedofs : Optional[BitArray] = None,
                 tol : float = None,
                 maxiter : int = 100,
                 atol : float = None,
                 callback : Optional[Callable[[int, float], None]] = None,
                 callback_sol : Optional[Callable[[BaseVector], None]] = None,
                 printrates : bool = False,
                 plotrates : bool = False,
                 **legacy):
        super().__init__()
        # legacy argument names from the retired C++ solvers
        if "printing" in legacy:
            print("WARNING: 'printing' is deprecated, use printrates instead!")
            printrates = legacy.pop("printing")
        if "maxsteps" in legacy:
            print("WARNING: 'maxsteps' is deprecated, use maxiter instead!")
            maxiter = legacy.pop("maxsteps")
        if "precision" in legacy:
            print("WARNING: 'precision' is deprecated, use tol instead!")
            if tol is None:
                tol = legacy.pop("precision")
            else:
                legacy.pop("precision")
        if "abstol" in legacy:
            print("WARNING: 'abstol' is deprecated, use atol instead!")
            if atol is None:
                atol = legacy.pop("abstol")
            else:
                legacy.pop("abstol")
        legacy.pop("complex", None)   # deduced from the matrix
        if legacy:
            raise TypeError("unknown arguments: {}".format(list(legacy)))
        if atol is None and tol is None:
            tol = 1e-12
        self._CheckMaxiter(maxiter)
        for name, val in (("tol", tol), ("atol", atol)):
            if val is not None and not (val > 0 and _isfinite(val)):
                raise ValueError("{} must be positive and finite, got {}".format(name, val))
        self.mat = mat
        if (freedofs is None) == (pre is None):
            raise ValueError("exactly one of pre and freedofs must be given")
        self.pre = pre if pre else Projector(freedofs, True)
        self.tol = tol
        self.atol = atol
        self.maxiter = maxiter
        self.callback = callback
        self.callback_sol = callback_sol
        self.printrates = printrates
        self.plotrates = plotrates
        self.residuals = []
        self.iterations = 0

    @staticmethod
    def _CheckMaxiter(val):
        if isinstance(val, bool) or int(val) != val or val < 1:
            raise ValueError("maxiter must be an integer >= 1, got {}".format(val))

    @TimeFunction
    def Solve(self, rhs : BaseVector, sol : Optional[BaseVector] = None,
              initialize : bool = True) -> BaseVector:
        self.iterations = 0
        self.residuals = []
        old_status = _GetStatus()
        _PushStatus(self.name + " Solve")
        _SetThreadPercentage(0)
        if sol is None:
            sol = rhs.CreateVector()
            initialize = True
        if initialize:
            sol[:] = 0
        self.sol = sol
        self._SolveImpl(rhs=rhs, sol=sol)
        if old_status[0] != "idle":
            _PushStatus(old_status[0])
            _SetThreadPercentage(old_status[1])
        return sol

    def Height(self) -> int:
        return self.mat.width

    def Width(self) -> int:
        return self.mat.height

    def CreateVector(self,col):
        return self.mat.CreateVector(not col)

    def RowFormat(self):
        return self.mat.ColFormat()

    def ColFormat(self):
        return self.mat.RowFormat()

    def IsComplex(self) -> bool:
        return self.mat.IsComplex()

    def Mult(self, x : BaseVector, y : BaseVector) -> None:
        self.Solve(rhs=x, sol=y, initialize=True)

    def Update(self):
        if hasattr(self.pre, "Update"):
            self.pre.Update()

    # backward compatibility with the retired C++ KrylovSpaceSolver
    def GetSteps(self) -> int:
        return self.iterations

    def SetAbsolutePrecision(self, prec : float) -> None:
        self.tol = None
        self.atol = prec

    @property
    def errors(self):
        return self.residuals

    @property
    def maxsteps(self) -> int:
        return self.maxiter

    @maxsteps.setter
    def maxsteps(self, val : int):
        self._CheckMaxiter(val)
        self.maxiter = val

    def CheckResidual(self, residual):
        if not _isfinite(residual):
            raise ArithmeticError("{}: residual is {}, breakdown (nan or inf in matrix, preconditioner or right-hand side)".format(self.name, residual))
        self.iterations += 1
        self.residuals.append(residual)
        if len(self.residuals) == 1:
            if self.tol is None:
                self._final_residual = self.atol
            else:
                self._final_residual = residual * self.tol
                if self.atol is not None:
                    self._final_residual = max(self._final_residual, self.atol)
        else:
            if self.callback is not None:
                self.callback(self.iterations, residual)
            if self.callback_sol is not None:
                self.callback_sol(self.sol)
        if self.residuals[0] != 0:
            logerrstop = log(self._final_residual)
            logerrfirst = log(self.residuals[0])
            if residual == 0:
                _SetThreadPercentage(100)
            else:
                _SetThreadPercentage(100.*max(self.iterations/self.maxiter,
                                              (log(residual)-logerrfirst)/(logerrstop - logerrfirst)))
        if self.printrates:
            print("{}{} iteration {}, residual = {}     ".format(_clear_line_command, self.name, self.iterations, residual), end="\n" if isinstance(self.printrates, bool) else self.printrates)
            if self.iterations == self.maxiter and residual > self._final_residual:
                print("{}WARNING: {} did not converge to TOL".format(_clear_line_command, self.name))
        is_converged = self.iterations >= self.maxiter or residual <= self._final_residual
        if is_converged and self.printrates == "\r":
            print("{}{} {}converged in {} iterations to residual {}".format(_clear_line_command, self.name, "NOT " if residual >= self._final_residual else "", self.iterations, residual))

        # if self.plotrates:
        if False:
            if self.iterations==1:
                import matplotlib.pyplot as plt
                from IPython.display import display, clear_output
                fig, ax = plt.subplots()
                self.plt = plt
                self.ax = ax
                self.fig = fig
                self.its = []
                self.ress = []
                self.clear_output=clear_output
                self.display=display
                plt.ioff()
                plt.show()
            self.its.append(self.iterations)
            self.ress.append(residual)
            # update_plot(plt, ax, self.its, self.ress)
            self.ax.clear()
            self.ax.semilogy(self.its, self.ress, label='error')
            self.ax.set_xlabel('iteration')
            self.ax.set_ylabel('error')
            self.ax.set_title('CG Solver Convergence')
            self.ax.legend()
            self.plt.draw()
            self.clear_output(wait=True)
            self.display(self.fig)
            
        if self.plotrates:
            import time
            if self.iterations == 1:
                import matplotlib.pyplot as plt
                from IPython.display import display
                fig, ax = plt.subplots()
                self.fig = fig
                self.ax = ax
                self.line, = ax.semilogy([], [], label='error')
                ax.set_xlabel('iteration')
                ax.set_ylabel('error')
                ax.set_title(self.name + ' Convergence')
                ax.legend()
                plt.close(fig)  # no extra auto-display at cell end
                self.its = []
                self.ress = []
                self.plot_handle = display(fig, display_id=True)
                self.last_plot = time.time()

            self.its.append(self.iterations)
            self.ress.append(residual)
            # png rendering costs ~40ms, so throttle redraws
            if is_converged or time.time() - self.last_plot > 0.25:
                self.line.set_data(self.its, self.ress)
                self.ax.relim()
                self.ax.autoscale_view()
                self.plot_handle.update(self.fig)
                self.last_plot = time.time()

            
        return is_converged

    
    @classmethod
    def Creator(cls, **kwargs):
        return LinearSolverCreator(cls, **kwargs)

    
    
class CGSolver(LinearSolver):
    __doc__ = """Preconditioned conjugate gradient method

    Parameters
    ----------

""" + linear_solver_param_doc + """

conjugate : bool = False
  If set to True, then the complex inner product is used, else a pseudo inner product that makes CG work with complex symmetric matrices.
"""
    name = "CG"

    def __init__(self, *args,
                 conjugate : bool = False,
                 **kwargs):
        super().__init__(*args, **kwargs)
        self.conjugate = conjugate

    def _SolveImpl(self, rhs : BaseVector, sol : BaseVector):
        d, w, s = [sol.CreateVector() for i in range(3)]
        conjugate = self.conjugate
        d.data = rhs - self.mat * sol
        w.data = self.pre * d
        s.data = w
        wdn = w.InnerProduct(d, conjugate=conjugate)
        if self.CheckResidual(sqrt(abs(wdn))):
            return

        while True:
            w.data = self.mat * s
            wd = wdn
            as_s = s.InnerProduct(w, conjugate=conjugate)        
            if as_s == 0 or wd == 0: break
            alpha = wd / as_s
            sol.data += alpha * s
            d.data += (-alpha) * w

            w.data = self.pre * d

            wdn = w.InnerProduct(d, conjugate=conjugate)
            if self.CheckResidual(sqrt(abs(wdn))):
                return

            beta = wdn / wd
            s *= beta
            s.data += w

        
class DeviceCGSolver(LinearSolver):
    __doc__ = """Preconditioned conjugate gradient method with all vector and
scalar operations on the device.

The coefficients alpha and beta live in device scalars and are computed
by device kernels, so an iteration issues no host synchronisation. The
residual is read back to the host only every `check` iterations, where
the convergence test, callbacks and printing happen.

Matrix and preconditioner must be device operators (CreateDeviceMatrix),
rhs and solution device vectors; the real case only.

    Parameters
    ----------

""" + linear_solver_param_doc + """

check : int = 10
  Number of iterations between two residual checks on the host.

record : bool = False
  Record the launches of one iteration and replay them (ngsolve.gpu.Recording),
  which removes the per-launch Python and driver overhead.
"""
    name = "DeviceCG"

    def __init__(self, *args, check : int = 10, record : bool = False, **kwargs):
        super().__init__(*args, **kwargs)
        self.check = check
        self.record = record

    def _SolveImpl(self, rhs : BaseVector, sol : BaseVector):
        r, w, s, q = [sol.CreateVector() for i in range(4)]
        wd, wdn, as_s, alpha, neg_alpha, beta = [rhs.CreateScalar() for i in range(6)]
        if not hasattr(wd, "Get"):
            raise Exception("DeviceCGSolver needs device vectors, e.g. rhs = devmat.CreateColVector()")
        r.data = rhs - self.mat * sol
        w.data = self.pre * r
        s.data = w
        w.InnerProduct(r, wd)
        if self.CheckResidual(sqrt(abs(wd.Get()))):
            return

        def iteration():
            nonlocal s
            q.data = self.mat * s
            s.InnerProduct(q, as_s)
            alpha.data = wd / as_s
            neg_alpha.data = -alpha
            sol.data += alpha * s
            r.data += neg_alpha * q
            w.data = self.pre * r
            w.InnerProduct(r, wdn)
            beta.data = wdn / wd
            s *= beta
            s.data += w
            wd.data = wdn

        if self.record:
            from ngsolve.gpu import Recording
            with Recording() as rec:
                iteration()
            iteration = rec.Run

        it = 0
        while True:
            iteration()
            it += 1
            if it % self.check == 0 or it + 1 >= self.maxiter:
                self.iterations = it       # CheckResidual counts as CGSolver does
                if self.CheckResidual(sqrt(abs(wd.Get()))):
                    return


class DeviceTFQMRSolver(LinearSolver):
    __doc__ = """Transpose-free quasi minimal residual method with all vector
and scalar operations on the device, for non-symmetric systems.

The coefficients live in device scalars and are computed by device
kernels, so an iteration issues no host synchronisation. The residual
estimate is read back to the host only every `check` iteration pairs,
where the convergence test, callbacks and printing happen.

Matrix and preconditioner must be device operators (CreateDeviceMatrix),
rhs and solution device vectors; the real case only.

    Parameters
    ----------

""" + linear_solver_param_doc + """

check : int = 10
  Number of iteration pairs (even + odd step) between two residual checks on the host.

record : bool = False
  Record the launches of one iteration pair and replay them (ngsolve.gpu.Recording).
"""
    name = "DeviceTFQMR"

    def __init__(self, *args, check : int = 10, record : bool = False, **kwargs):
        super().__init__(*args, **kwargs)
        self.check = check
        self.record = record

    def _SolveImpl(self, rhs : BaseVector, sol : BaseVector):
        # the host TFQMRSolver above, with the scalars kept on the device
        mat, pre = self.mat, self.pre
        r, u, v, w, uhat, unext, rstar, d, tmp = [sol.CreateVector() for i in range(9)]
        rho, rholast, vtrstar, alpha, neg_alpha, wnorm2, theta, c, tau, eta, coeff, beta, beta2 = \
            [rhs.CreateScalar() for i in range(13)]
        if not hasattr(rho, "Get"):
            raise Exception("DeviceTFQMRSolver needs device vectors, e.g. rhs = devmat.CreateColVector()")

        d[:] = 0
        tmp.data = rhs - mat * sol
        r.data = pre * tmp
        u.data = r
        w.data = r
        rstar.data = r
        tmp.data = mat * r
        v.data = pre * tmp
        uhat.data = v
        theta.Set(0)
        eta.Set(0)
        r.InnerProduct(rstar, rho)
        rholast.data = rho
        tau.data = rho.Sqrt()
        r0norm = sqrt(abs(rho.Get()))
        if self.CheckResidual(r0norm) or r0norm == 0:
            return

        def halfstep():
            nonlocal d
            w.data += neg_alpha * uhat
            coeff.data = theta * theta * eta / alpha
            d *= coeff
            d.data += u
            w.InnerProduct(w, wnorm2)
            theta.data = wnorm2.Sqrt() / tau
            c.data = (1.0 / (1.0 + theta * theta)).Sqrt()
            tau.data = tau * theta * c
            eta.data = c * c * alpha
            sol.data += eta * d

        def pair():
            nonlocal u, v
            # even step
            v.InnerProduct(rstar, vtrstar)
            alpha.data = rho / vtrstar
            neg_alpha.data = -alpha
            unext.data = u
            unext.data += neg_alpha * v
            halfstep()
            tmp.data = mat * unext
            uhat.data = pre * tmp
            u.data = unext
            rholast.data = rho
            # odd step
            halfstep()
            w.InnerProduct(rstar, rho)
            beta.data = rho / rholast
            beta2.data = beta * beta
            u *= beta
            u.data += w
            v *= beta2
            v.data += beta * uhat
            tmp.data = mat * u
            uhat.data = pre * tmp
            v.data += uhat

        if self.record:
            from ngsolve.gpu import Recording
            with Recording() as rec:
                pair()
            pair = rec.Run

        it = 0
        while True:
            pair()
            it += 2
            if (it // 2) % self.check == 0 or it + 2 > self.maxiter:
                self.iterations = it
                if self.CheckResidual(abs(tau.Get()) * sqrt(it)):
                    return


def CG(mat, rhs, pre=None, sol=None, tol=1e-12, maxsteps = None, printrates = True, plotrates = False, initialize = True, conjugate=False, callback=None, maxiter=None, **kwargs):
    """preconditioned conjugate gradient method


    Parameters
    ----------

    mat : Matrix
      The left hand side of the equation to solve. The matrix has to be spd o hermitsch.

    rhs : Vector
      The right hand side of the equation.

    pre : Preconditioner
      If provided the preconditioner is used.

    sol : Vector
      Start vector for CG method, if initialize is set False. Gets overwritten by the solution vector. If sol = None then a new vector is created.

    tol : double
      Tolerance of the residuum. CG stops if tolerance is reached.

    maxsteps : int, optional
      Deprecated spelling for ``maxiter``. If provided, it sets the maximum
      number of CG iterations.

    maxiter : int, optional
      Maximum number of CG iterations. ``maxsteps`` and ``maxiter`` cannot be
      supplied together.

    printrates : bool
      If set to True then the error of the iterations is displayed.

    plotrates : bool
      If set to True then the error of the iterations is plotted.

    initialize : bool
      If set to True then the initial guess for the CG method is set to zero. Otherwise the values of the vector sol, if provided, is used.

    conjugate : bool
      If set to True, then the complex inner product is used.


    Returns
    -------
    (vector)
      Solution vector of the CG method.

    """
    if maxsteps is None:
        maxsteps = 100 if maxiter is None else maxiter
    elif maxiter is not None:
        raise TypeError("specify only one of maxsteps and maxiter")

    solver = CGSolver(mat=mat, pre=pre, conjugate=conjugate, tol=tol, maxiter=maxsteps,
                      callback=callback, printrates=printrates, plotrates=plotrates, **kwargs)
    solver.Solve(rhs=rhs, sol=sol, initialize=initialize)
    return solver.sol





class QMRSolver(LinearSolver):
    __doc__ = """Quasi Minimal Residuum method

    Parameters
    ----------

""" + linear_solver_param_doc + """

pre2 : Preconditioner = None
  Second preconditioner, if provided.

ep : double
  Start epsilon.
"""

    name = "QMR"

    def __init__(self, *args, pre2 : Preconditioner = None,
                 matT = None,
                 ep : float = 1., **kwargs):
        super().__init__(*args, **kwargs)
        self.pre2 = pre2
        self.ep = ep
        self.matT = matT if matT is not None else self.mat.T

    def _SolveImpl(self, rhs : BaseVector, sol : BaseVector):
        u, mat, matT, ep, pre1, pre2 = sol, self.mat, self.matT, self.ep, self.pre, self.pre2
        r = rhs.CreateVector()
        v = rhs.CreateVector()
        v_tld = rhs.CreateVector()
        w = rhs.CreateVector()
        w_tld = rhs.CreateVector()
        y = rhs.CreateVector()
        y_tld = rhs.CreateVector()
        z = rhs.CreateVector()
        z_tld = rhs.CreateVector()
        p = rhs.CreateVector()
        p_tld = rhs.CreateVector()
        q = rhs.CreateVector()
        d = rhs.CreateVector()
        s = rhs.CreateVector()

        r.data = rhs - mat * u
        v_tld.data = r
        y.data = pre1 * v_tld

        rho = InnerProduct(y,y)
        rho = sqrt(rho)

        w_tld.data = r
        z.data = pre2.T * w_tld if pre2 else w_tld

        xi = InnerProduct(z,z)
        xi = sqrt(xi)

        gamma = 1.0
        eta = -1.0
        theta = 0.0

        for i in range(1,self.maxiter+1):
            if (rho == 0.0):
                print('Breakdown in rho')
                return
            if (xi == 0.0):
                print('Breakdown in xi')
                return
            v.data = (1.0/rho) * v_tld
            y.data = (1.0/rho) * y

            w.data = (1.0/xi) * w_tld
            z.data = (1.0/xi) * z

            delta = InnerProduct(z,y)
            if (delta == 0.0):
                print('Breakdown in delta')
                return

            y_tld.data = pre2 * y if pre2 else y
            z_tld.data = pre1.T * z

            if (i > 1):
                p.data = (-xi*delta / ep) * p
                p.data += y_tld

                q.data = (-rho * delta / ep) * q
                q.data += z_tld
            else:
                p.data = y_tld
                q.data = z_tld

            p_tld.data = mat * p
            ep = InnerProduct(q, p_tld)
            if (ep == 0.0):
                print('Breakdown in epsilon')
                return

            beta = ep/delta
            if (beta == 0.0):
                print('Breakdown in beta')
                return

            v_tld.data = p_tld - beta * v;

            y.data = pre1 * v_tld

            rho_1 = rho
            rho = InnerProduct(y,y)
            rho = sqrt(rho)

            w_tld.data = matT * q
            w_tld.data -= beta * w

            z.data = pre2.T * w_tld if pre2 else w_tld

            xi = InnerProduct(z,z)
            xi = sqrt(xi)

            gamma_1 = gamma
            theta_1 = theta

            theta = rho/(gamma_1 * abs(beta))
            gamma = 1.0 / sqrt(1.0 + theta * theta)
            if (gamma == 0.0):
                print('Breakdown in gamma')
                return

            eta = -eta * rho_1 * gamma * gamma / (beta * gamma_1 * gamma_1);

            if (i > 1):
                d.data = (theta_1 * theta_1 * gamma * gamma) * d
                d.data += eta * p

                s.data = (theta_1 * theta_1 * gamma * gamma) * s
                s.data += eta * p_tld

            else:
                d.data = eta * p
                s.data = eta * p_tld

            u.data += d
            r.data -= s

            #Projected residuum: Better terminating condition necessary?
            v.data = self.pre * r
            ResNorm = sqrt(InnerProduct(r,v))
            # ResNorm = sqrt( np.dot(r.FV().NumPy()[fdofs],r.FV().NumPy()[fdofs]))
            #ResNorm = sqrt(InnerProduct(r,r))
            if self.CheckResidual(ResNorm):
                return

def QMR(mat, rhs, fdofs, pre1=None, pre2=None, sol=None, maxsteps = 100, printrates = True, initialize = True, ep = 1.0, tol = 1e-7):
    """Quasi Minimal Residuum method


    Parameters
    ----------

    mat : Matrix
      The left hand side of the equation to solve

    rhs : Vector
      The right hand side of the equation.

    fdofs : BitArray
      BitArray of free degrees of freedoms.

    pre1 : Preconditioner
      First preconditioner if provided

    pre2 : Preconditioner
      Second preconditioner if provided

    sol : Vector
      Start vector for QMR method, if initialize is set False. Gets overwritten by the solution vector. If sol = None then a new vector is created.

    maxsteps : int
      Number of maximal steps for QMR. If the maximal number is reached before the tolerance is reached QMR stops.

    printrates : bool
      If set to True then the error of the iterations is displayed.

    initialize : bool
      If set to True then the initial guess for the QMR method is set to zero. Otherwise the values of the vector sol, if provided, is used.

    ep : double
      Start epsilon.

    tol : double
      Tolerance of the residuum. QMR stops if tolerance is reached.


    Returns
    -------
    (vector)
      Solution vector of the QMR method.

    """
    # backwards compatibility, but freedofs are not needed then.
    if pre1 is not None:
        fdofs = None
    return QMRSolver(mat=mat, freedofs=fdofs, pre=pre1,
                     pre2=pre2, maxiter=maxsteps,
                     printrates=printrates, ep=ep,
                     tol=tol).Solve(rhs=rhs, sol=sol, initialize=initialize)







class TFQMRSolver(LinearSolver):
    __doc__ = """Transpose-Free Quasi Minimal Residuum method

    Parameters
    ----------

""" + linear_solver_param_doc + """

"""

    name = "TFQMR"

    def __init__(self, *args, pre2 : Preconditioner = None,
                 matT = None,
                 ep : float = 1., **kwargs):
        super().__init__(*args, **kwargs)

    def _SolveImpl(self, rhs : BaseVector, sol : BaseVector):
        # following implementation from scipy
        mat,pre,tol = self.mat, self.pre, self.tol
        
        r = rhs.CreateVector()
        u = rhs.CreateVector()
        v = rhs.CreateVector()
        w = rhs.CreateVector()
        uhat = rhs.CreateVector()
        uNext = rhs.CreateVector()                
        rstar = rhs.CreateVector()
        d = rhs.CreateVector()
        x = rhs.CreateVector()
        tmp = rhs.CreateVector()
        d[:] = 0
        
        if Norm(rhs)==0:
            sol[:] = 0
            return

        x.data = sol
        tmp.data = rhs - mat*sol
        r.data = pre*tmp

        u.data = r
        w.data = r
        rstar.data = r

        tmp.data = mat*r
        v.data = pre*tmp
        uhat.data = v

        theta = eta = 0

        rho = InnerProduct(r, rstar)
        rhoLast = rho
        r0norm = sqrt(rho.real)

        tau = r0norm
        if r0norm == 0:
            return

        for iter in range(0,self.maxiter):
            even = iter%2 == 0
            if (even):
                vtrstar = InnerProduct(v, rstar)
                if vtrstar==0:
                    sol.data = x
                    return

                alpha = rho/vtrstar
                uNext.data = u-alpha*v
                
            w -= alpha*uhat
            d *= theta**2/alpha*eta
            d += u
            theta = Norm(w)/tau
            c = sqrt(1/(1+theta**2))
            tau *= theta*c

            eta = c**2 * alpha
            x += eta*d

            # callback ...

            if self.CheckResidual(tau*sqrt(iter+1)):
                sol.data = x
                return
            # if tau < tol:
            #    return

            if not even:
                rho = InnerProduct(w, rstar)
                beta = rho/rhoLast
                u *= beta
                u += w
                v *= beta**2
                v += beta*uhat
                # uhat.data = pre@mat * u
                tmp.data = mat*u
                uhat.data = pre*tmp
                v += uhat
            else:
                # uhat.data = pre@mat * uNext
                tmp.data = mat*uNext
                uhat.data = pre*tmp
                u.data = uNext
                rhoLast = rho
            

def TFQMR(mat, rhs, pre=None, sol=None, maxsteps = 100, printrates = True, initialize = True, tol = 1e-7):
    """Quasi Minimal Residuum method


    Parameters
    ----------

    mat : Matrix
      The left hand side of the equation to solve

    rhs : Vector
      The right hand side of the equation.

    fdofs : BitArray
      BitArray of free degrees of freedoms.

    pre : Preconditioner
      preconditioner if provided

    sol : Vector
      Start vector for QMR method, if initialize is set False. Gets overwritten by the solution vector. If sol = None then a new vector is created.

    maxsteps : int
      Number of maximal steps for QMR. If the maximal number is reached before the tolerance is reached QMR stops.

    printrates : bool
      If set to True then the error of the iterations is displayed.

    initialize : bool
      If set to True then the initial guess for the QMR method is set to zero. Otherwise the values of the vector sol, if provided, is used.

    tol : double
      Tolerance of the residuum. QMR stops if tolerance is reached.


    Returns
    -------
    (vector)
      Solution vector of the QMR method.

    """
    # backwards compatibility, but freedofs are not needed then.
    return TFQMRSolver(mat=mat, pre=pre,
                       maxiter=maxsteps,
                       printrates=printrates, 
                       tol=tol).Solve(rhs=rhs, sol=sol, initialize=initialize)








#Source: Michael Kolmbauer https://www.numa.uni-linz.ac.at/Teaching/PhD/Finished/kolmbauer-diss.pdf
class MinResSolver(LinearSolver):
    __doc__ = """Minimal Residuum method

    Parameters
    ----------
""" + linear_solver_param_doc

    name = "MinRes"
    
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

    def _SolveImpl(self, rhs: BaseVector, sol : BaseVector):
        pre, mat, u = self.pre, self.mat, sol
        v_new = rhs.CreateVector()
        v = rhs.CreateVector()
        v_old = rhs.CreateVector()
        w_new = rhs.CreateVector()
        w = rhs.CreateVector()
        w_old = rhs.CreateVector()
        z_new = rhs.CreateVector()
        z = rhs.CreateVector()
        mz = rhs.CreateVector()

        v.data = rhs - mat * u

        z.data = pre * v

        #First Step
        gamma = sqrt(InnerProduct(z,v))
        gamma_new = 0
        z.data = 1/gamma * z
        v.data = 1/gamma * v

        ResNorm = gamma
        ResNorm_old = gamma

        if self.CheckResidual(ResNorm):
            return

        eta_old = gamma
        c_old = 1
        c = 1
        s_new = 0
        s = 0
        s_old = 0

        v_old[:] = 0.0
        w_old[:] = 0.0
        w[:] = 0.0

        k = 1
        while True:
            mz.data = mat*z
            delta = InnerProduct(mz,z)
            v_new.data = mz - delta*v - gamma * v_old

            z_new.data = pre * v_new

            gamma_new = sqrt(InnerProduct(z_new, v_new))
            z_new *= 1/gamma_new
            v_new *= 1/gamma_new

            alpha0 = c*delta - c_old*s*gamma
            alpha1 = sqrt(alpha0*alpha0 + gamma_new*gamma_new) #**
            alpha2 = s*delta + c_old*c*gamma
            alpha3 = s_old * gamma

            c_new = alpha0/alpha1
            s_new = gamma_new/alpha1

            w_new.data = z - alpha3*w_old - alpha2*w
            w_new.data = 1/alpha1 * w_new

            u.data += c_new*eta_old * w_new
            eta = -s_new * eta_old

            #update of residuum
            ResNorm = abs(s_new) * ResNorm_old
            if self.CheckResidual(ResNorm):
                return
            k += 1

            # shift vectors by renaming
            v_old, v, v_new = v, v_new, v_old
            w_old, w, w_new = w, w_new, w_old
            z, z_new = z_new, z

            eta_old = eta

            s_old = s
            s = s_new

            c_old = c
            c = c_new

            gamma = gamma_new
            ResNorm_old = ResNorm

def MinRes(mat, rhs, pre=None, sol=None, maxsteps = 100, printrates = True, initialize = True, tol = 1e-7):
    """Minimal Residuum method


    Parameters
    ----------

    mat : Matrix
      The left hand side of the equation to solve

    rhs : Vector
      The right hand side of the equation.

    pre : Preconditioner
      If provided the preconditioner is used.

    sol : Vector
      Start vector for MinRes method, if initialize is set False. Gets overwritten by the solution vector. If sol = None then a new vector is created.

    maxsteps : int
      Number of maximal steps for MinRes. If the maximal number is reached before the tolerance is reached MinRes stops.

    printrates : bool
      If set to True then the error of the iterations is displayed.

    initialize : bool
      If set to True then the initial guess for the MinRes method is set to zero. Otherwise the values of the vector sol, if prevented, is used.

    tol : double
      Tolerance of the residuum. MinRes stops if tolerance is reached.


    Returns
    -------
    (vector)
      Solution vector of the MinRes method.

    """
    return MinResSolver(mat=mat, pre=pre, maxiter=maxsteps,
                        printrates=printrates,
                        tol=tol).Solve(rhs=rhs, sol=sol,
                                       initialize=initialize)


class RichardsonSolver(LinearSolver):
    __doc__ = """ Preconditioned Richardson Iteration

Parameters
----------
""" + linear_solver_param_doc + """

dampfactor : float = 1.
  Set the damping factor for the Richardson iteration. If it is 1 then no damping is done. Values greater than 1 are allowed.
"""
    name = "Richardson"
    def __init__(self, *args, dampfactor = 1., **kwargs):
        super().__init__(*args, **kwargs)
        self.dampfactor = dampfactor

    def _SolveImpl(self, rhs : BaseVector, sol : BaseVector):
        r = rhs.CreateVector()
        d = sol.CreateVector()
        r.data = rhs - self.mat*sol
        d.data = self.pre * r
        res_norm = abs(InnerProduct(d,r))
        if self.CheckResidual(res_norm):
            return

        while True:
            sol.data += self.dampfactor * d
            r.data = rhs - self.mat * sol
            d.data = self.pre * r

            res_norm = abs(InnerProduct(d,r))
            if self.CheckResidual(res_norm):
                return


def PreconditionedRichardson(a, rhs, pre=None, freedofs=None, maxit=100, tol=1e-8, dampfactor=1.0, printing=True):
    """ Preconditioned Richardson Iteration

    Parameters
    ----------
    a : BilinearForm
      The left hand side of the equation to solve

    rhs : Vector
      The right hand side of the equation.

    pre : Preconditioner
      If provided the preconditioner is used.
    
    freedofs : BitArray
      The FreeDofs on which the Richardson iteration acts. If argument is 'None' then the FreeDofs of the underlying FESpace is used.

    maxit : int
      Number of maximal iteration for Richardson iteration. If the maximal number is reached before the tolerance is reached a warning is displayed.

    tol : double
      Tolerance of the residuum. Richardson iteration stops if residuum < tolerance*initial_residuum is reached.

    dampfactor : float
      Set the damping factor for the Richardson iteration. If it is 1 then no damping is done. Values greater than 1 are allowed.

    printing : bool
      Set if Richardson iteration should print informations about the actual iteration like the residuum. 

    Returns
    -------
    (vector)
      Solution vector of the Preconditioned Richardson iteration.

    """
    u = rhs.CreateVector()
    r = rhs.CreateVector()
    u[:] = 0

    projector = Projector(freedofs if freedofs else a.space.FreeDofs(coupling=a.condense), False)
    
    r.data = rhs # r.data = rhs - a.mat*u
    r.data -= projector*r

    it = 0
    initial_res_norm = Norm(r)
    if printing:
        print("it =", it, " ||res||_2 =", initial_res_norm) 
    
    for it in range(1, maxit+1):
        u.data += dampfactor*(pre*r if pre else r)
        r.data = rhs - a.mat*u
        r.data -= projector*r

        res_norm = Norm(r)
        if printing:
            print("it =", it, " ||res||_2 =", res_norm)  
        if res_norm < tol*initial_res_norm:
            break
    else:
        print("Warning: Preconditioned Richardson did not converge to TOL")    

    return u

class GMRESSolver(LinearSolver):
    __doc__ = """Preconditioned GMRES solver. Minimizes the preconditioned residuum pre * (b-A*x)

Parameters
----------

""" + linear_solver_param_doc + """

innerproduct : Callable[[BaseVector, BaseVector], Union[float, complex]] = None
  Innerproduct to be used in iteration, all orthogonalizations/norms are computed with respect to that inner product.

restart : int = None
  If given, GMRES is restarted with the current solution x every 'restart' steps.
"""
    name = "GMRES"

    def __init__(self, *args,
                 innerproduct : Optional[Callable[[BaseVector, BaseVector],
                                                  Union[float, complex]]] = None,
                 restart : Optional[int] = None,
                 **kwargs):
        super().__init__(*args, **kwargs)
        if restart is not None and (int(restart) != restart or restart < 1):
            raise ValueError("restart must be an integer >= 1, got {}".format(restart))
        if innerproduct is not None:
            self.innerproduct = innerproduct
            self.norm = lambda x: sqrt(innerproduct(x,x).real)
            self.restart = restart
        else:
            self.innerproduct = lambda x, y: y.InnerProduct(x, conjugate=True)
            self.norm = Norm
            self.restart = restart

    def _SolveImpl(self, rhs : BaseVector, sol : BaseVector):
        is_complex = rhs.is_complex
        A, pre, innerproduct, norm = self.mat, self.pre, self.innerproduct, self.norm
        m = self.maxiter if self.restart is None else min(self.restart, self.maxiter)
        sn = Vector(m, is_complex)
        cs = Vector(m, is_complex)
        beta = Vector(m+1, is_complex)
        if self.callback_sol is not None:
            sol_start = sol.CreateVector()
        r = rhs.CreateVector()
        tmp = rhs.CreateVector()

        def arnoldi(A,Q,k):
            q = rhs.CreateVector()
            tmp.data = A * Q[k]
            q.data = pre * tmp
            q_norm = norm(q)
            h = Vector(m+1, is_complex)
            h[:] = 0
            for i in range(k+1):
                h[i] = innerproduct(Q[i],q)
                q -= h[i] * Q[i]
            h[k+1] = norm(q)
            # lucky breakdown: q lies in the Krylov space
            if h[k+1].real == 0:
                return h, None
            q *= 1./h[k+1].real
            return h, q

        def givens_rotation(v1,v2):
            if v2 == 0:
                return 1,0
            elif v1 == 0:
                return 0,v2/abs(v2)
            else:
                t = sqrt((v1.conjugate()*v1+v2.conjugate()*v2).real)
                cs = abs(v1)/t
                sn = v1/abs(v1) * v2.conjugate()/t
                return cs,sn

        def apply_givens_rotation(h, cs, sn, k):
            for i in range(k):
                temp = cs[i] * h[i] + sn[i] * h[i+1]
                h[i+1] = -sn[i].conjugate() * h[i] + cs[i].conjugate() * h[i+1]
                h[i] = temp
            cs[k], sn[k] = givens_rotation(h[k], h[k+1])
            h[k] = cs[k] * h[k] + sn[k] * h[k+1]
            h[k+1] = 0

        def calcSolution(k):
            # if callback_sol is set we need to recompute solution in every step
            if self.callback_sol is not None:
                sol.data = sol_start
            mat = Matrix(k+1,k+1, is_complex)
            for i in range(k+1):
                mat[:,i] = H[i][:k+1]
            rs = Vector(k+1, is_complex)
            rs[:] = beta[:k+1]
            y = mat.I * rs
            for i in range(k+1):
                sol.data += y[i] * Q[i]

        # each pass is one restart cycle of at most m steps
        while True:
            tmp.data = rhs - A * sol
            r.data = pre * tmp
            r_norm = norm(r)
            if not self.residuals and self.CheckResidual(abs(r_norm)):
                return sol
            if self.callback_sol is not None:
                sol_start.data = sol
            Q = [rhs.CreateVector()]
            Q[0].data = 1./r_norm * r
            H = []
            sn[:] = 0
            cs[:] = 0
            beta[:] = 0
            beta[0] = r_norm

            for k in range(m):
                h,q = arnoldi(A,Q,k)
                H.append(h)
                apply_givens_rotation(h, cs, sn, k)
                beta[k+1] = -sn[k].conjugate() * beta[k]
                beta[k] = cs[k] * beta[k]
                if self.callback_sol is not None:
                    calcSolution(k)
                converged = self.CheckResidual(abs(beta[k+1]))
                if converged or q is None:
                    break
                Q.append(q)
            calcSolution(k)
            if converged or q is None:
                return sol

def GMRES(A, b, pre=None, freedofs=None, x=None, maxsteps = 100, tol = None, innerproduct=None,
          callback=None, restart=None, startiteration=0, printrates=True, reltol=None):
    """Restarting preconditioned gmres solver for A*x=b. Minimizes the preconditioned residuum pre*(b-A*x).

Parameters
----------

A : BaseMatrix
  The left hand side of the linear system.

b : BaseVector
  The right hand side of the linear system.

pre : BaseMatrix = None
  The preconditioner for the system. If no preconditioner is given, the freedofs
  of the system must be given.

freedofs : BitArray = None
  Freedofs to solve on, only necessary if no preconditioner is given.

x : BaseVector = None
  Startvector, if given it will be modified in the routine and returned. Will be created
  if not given.

maxsteps : int = 100
  Maximum iteration steps.

tol : float = 1e-7

innerproduct : function = None
  Innerproduct to be used in iteration, all orthogonalizations/norms are computed with
  respect to that inner product.

callback : function = None
  If given, this function is called with the solution vector x in each step. Only for debugging

restart : int = None
  If given, gmres is restarted with the current solution x every 'restart' steps.

startiteration : int = 0
  Internal value to count total number of iterations in restarted setup, no user input required
  here.

printrates : bool = True
  Print norm of preconditioned residual in each step.
"""
    solver = GMRESSolver(mat=A, pre=pre, freedofs=freedofs,
                         maxiter=maxsteps, tol=reltol, atol=tol,
                         innerproduct=innerproduct,
                         callback_sol=callback, restart=restart,
                         printrates=printrates)
    return solver.Solve(rhs=b, sol=x)

# deprecated spellings
GMResSolver = GMRESSolver
GMRes = GMRES




from ngsolve.la import EigenValues_Preconditioner
def BramblePasciakCG(A, B, C, f, g, preA, preS, maxit=1000, tol=1e-8, \
                         printrates=False):

    printeol = "\n"
    if isinstance(printrates, str):
        printeol = printrates
        printrates = True

    lam = EigenValues_Preconditioner(A,preA)
    if printrates==True:
        print ("lammin/lammax = ", lam[0], '/', lam[-1])
    preA = 1.2/lam[0]*preA   # scaling

    
    x = BlockVector([f.CreateVector(), g.CreateVector()])
    w,r,p,ap = [x.CreateVector() for i in range(4)]
    
    # r.data = b
    # p.data = pre*r
    pru = (preA * f).Evaluate()
    r[0].data = A*pru - f
    r[1].data = B*pru - g
    p[0].data = pru    
    p[1].data = preS*r[1]
    
    wrn = InnerProduct(r,p)
    err0 = sqrt(wrn)
        
    x[:] = 0
    for it in range(maxit):
        # ap.data = A * p
        hv = (A * p[0] + B.T * p[1]).Evaluate()
        papu = (preA * hv).Evaluate()
        ap[0].data = A * papu - hv
        ap[1].data = B * (papu - p[0])
        if C is not None:
            ap[1].data += C * p[1]
        
        pap = InnerProduct(p, ap)
        wr = wrn
        alpha = wr / pap
        
        x += alpha * p
        r -= alpha * ap
        pru -= alpha * papu

        # w.data = pre*r
        w[0].data = pru
        w[1].data = preS * r[1]
        
        wrn = InnerProduct(w, r)
        err = sqrt(wrn)
        if printrates==True:
            print ("Iteration",it,"err=",err,"    ",end=printeol)
        if err < tol * err0: break
            
        beta = wrn / wr
        
        p *= beta
        p.data += w 
    
    return x[0], x[1]



def update_plot(plt, ax, its, ress):
    # its.append(it)
    # ress.append(res)
    ax.clear()
    ax.semilogy(its, ress, label='error')
    ax.set_xlabel('iteration')
    ax.set_ylabel('error')
    ax.set_title('CG Solver Convergence')
    ax.legend()
    plt.draw()
    clear_output(wait=True)
    display(fig)
