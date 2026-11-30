#' Bivariate and trivariate energy matrices for tensor-product splines
#'
#' Computes the three penalty matrices entering the composite roughness penalty
#' for the trivariate baseline function, using the Kronecker structure
#' (time basis) by (space basis).
#' @param V the \code{N} by two matrix of vertices.
#' @param Tr the triangulation matrix.
#' @param d degree of the bivariate polynomials.
#' @param time.knots interior knots for the univariate time basis.
#' @param degr degree of the univariate time basis.
#' @param tt time points; only the range is used, to set the quadrature grid.
#' @param time.bound boundary knots for the time basis. Defaults to
#'   \code{range(tt)}.
#' @param intercept logical, passed to the time basis. Must match the value
#'   used when constructing \code{U0} in \code{basis.tensor}.
#' @param mixed logical, passed to \code{energy}.
#' @param delta grid spacing for the time quadrature.
#' @return a list with \code{Eng1} (P11, spatial curvature), \code{Eng2}
#'   (P12, mixed space-time), and \code{Eng3} (P13, temporal curvature).
#' @export
energy.tensor <- function(V, Tr, d, time.knots, degr, tt,
                          time.bound = range(tt), intercept = TRUE,
                          mixed = TRUE, delta = 0.01) {
  K  <- energy(V, Tr, d, mixed = mixed)
  tg <- seq(time.bound[1], time.bound[2], by = delta)
  
  UU  <- bSpline(tg, knots = time.knots, degree = degr,
                 intercept = intercept, Boundary.knots = time.bound)
  UU1 <- dbs(tg, derivs = 1, knots = time.knots, degree = degr,
             intercept = intercept, Boundary.knots = time.bound)
  UU2 <- dbs(tg, derivs = 2, knots = time.knots, degree = degr,
             intercept = intercept, Boundary.knots = time.bound)
  
  energy.U  <- delta * crossprod(UU)    # O_U
  energy.U1 <- delta * crossprod(UU1)   # P_U^(1)
  energy.U2 <- delta * crossprod(UU2)   # P_U^(2)
  
  list(Eng1 = kronecker(energy.U,  K$K2deri),   # P11
       Eng2 = kronecker(energy.U1, K$K1deri),   # P12
       Eng3 = kronecker(energy.U2, K$K2))       # P13
}
