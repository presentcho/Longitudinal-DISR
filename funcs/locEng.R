#' Calculate local energy matrix
#'
#' Computes the local energy matrix with respect to the triangle \code{(V1,V2,V3)}.
#' @param V1,V2,V3 three vectors of length two indicating the vertex locations
#'   of a triangle.
#' @param Mat inner coefficients matrix, computed by \code{build}.
#' @param d degree of polynomials.
#' @return energy matrix with respect to the triangle \code{(V1,V2,V3)}.
#' @export
locEng <- function(V1, V2, V3, Mat, d) {
  Mat  <- as.matrix(Mat)
  m    <- (d + 1) * (d + 2) / 2
  Id   <- diag(m)
  lamx <- tcord(V1, V2, V3, c(1, 0))
  lamy <- tcord(V1, V2, V3, c(0, 1))
  Dx   <- dirder(Id, lamx[1], lamx[2], lamx[3])
  Dy   <- dirder(Id, lamy[1], lamy[2], lamy[3])
  Dxx  <- dirder(Dx, lamx[1], lamx[2], lamx[3])
  Dyy  <- dirder(Dy, lamy[1], lamy[2], lamy[3])
  area <- diag(rep(abs(triarea(V1, V2, V3)), m), m)
  K <- area %*% (crossprod(Dxx, Mat) %*% Dxx + crossprod(Dyy, Mat) %*% Dyy)
  return(K)
}

#' Calculate local second-order energy matrix including the mixed term
#'
#' As \code{locEng}, but the integrand is the squared Frobenius norm of the
#' Hessian, so the mixed partial derivative enters with weight two. This matches
#' the roughness penalty used for the baseline function.
#' @param V1,V2,V3 three vectors of length two indicating the vertex locations
#'   of a triangle.
#' @param Mat inner coefficients matrix of degree \code{d - 2}, computed by
#'   \code{build}.
#' @param d degree of polynomials.
#' @return second-order energy matrix with respect to \code{(V1,V2,V3)}.
#' @export
locEng2 <- function(V1, V2, V3, Mat, d) {
  Mat  <- as.matrix(Mat)
  m    <- (d + 1) * (d + 2) / 2
  Id   <- diag(m)
  lamx <- tcord(V1, V2, V3, c(1, 0))
  lamy <- tcord(V1, V2, V3, c(0, 1))
  Dx   <- dirder(Id, lamx[1], lamx[2], lamx[3])
  Dy   <- dirder(Id, lamy[1], lamy[2], lamy[3])
  Dxx  <- dirder(Dx, lamx[1], lamx[2], lamx[3])
  Dxy  <- dirder(Dx, lamy[1], lamy[2], lamy[3])
  Dyy  <- dirder(Dy, lamy[1], lamy[2], lamy[3])
  area <- diag(rep(abs(triarea(V1, V2, V3)), m), m)
  K <- area %*% (crossprod(Dxx, Mat) %*% Dxx +
                   2 * crossprod(Dxy, Mat) %*% Dxy +
                   crossprod(Dyy, Mat) %*% Dyy)
  return(K)
}

#' Calculate local first-order (Dirichlet) energy matrix
#'
#' Computes the local gradient Gram matrix with respect to the triangle
#' \code{(V1,V2,V3)}, that is, the integral of the inner product of the
#' gradients of two basis functions.
#' @param V1,V2,V3 three vectors of length two indicating the vertex locations
#'   of a triangle.
#' @param Mat inner coefficients matrix of degree \code{d - 1}, computed by
#'   \code{build}.
#' @param d degree of polynomials.
#' @return first-order energy matrix with respect to \code{(V1,V2,V3)}.
#' @export
locEng1 <- function(V1, V2, V3, Mat, d) {
  Mat  <- as.matrix(Mat)
  m    <- (d + 1) * (d + 2) / 2
  Id   <- diag(m)
  lamx <- tcord(V1, V2, V3, c(1, 0))
  lamy <- tcord(V1, V2, V3, c(0, 1))
  Dx   <- dirder(Id, lamx[1], lamx[2], lamx[3])
  Dy   <- dirder(Id, lamy[1], lamy[2], lamy[3])
  area <- diag(rep(abs(triarea(V1, V2, V3)), m), m)
  K <- area %*% (crossprod(Dx, Mat) %*% Dx + crossprod(Dy, Mat) %*% Dy)
  return(K)
}
