#' Assemble a block-diagonal energy matrix over a triangulation
#'
#' Internal helper. Applies \code{locFun} to each triangle and assembles the
#' local blocks into a sparse block-diagonal matrix.
#' @param V the \code{N} by two matrix of vertices.
#' @param Tr the triangulation matrix.
#' @param d degree of polynomials.
#' @param Mat inner coefficients matrix passed to \code{locFun}.
#' @param locFun a local energy function such as \code{locEng2}.
#' @return a sparse matrix of dimension \code{n * m} by \code{n * m}.
assembleEng <- function(V, Tr, d, Mat, locFun) {
  n     <- dim(Tr)[1]
  m     <- (d + 1) * (d + 2) / 2
  msqr  <- m * m
  Indx1 <- matrix(rep(0, n * msqr), ncol = 1)
  Indx2 <- Indx1
  S     <- Indx1
  place <- 1
  for (k in 1:n) {
    LocK <- locFun(V[Tr[k, 1], ], V[Tr[k, 2], ], V[Tr[k, 3], ], Mat, d)
    TmpX <- as(LocK, "dgTMatrix")
    i <- TmpX@i + 1
    j <- TmpX@j + 1
    s <- TmpX@x
    L <- length(i)
    Indx1[place:(place + L - 1)] <- (k - 1) * m + i
    Indx2[place:(place + L - 1)] <- (k - 1) * m + j
    S[place:(place + L - 1)]     <- s
    place <- place + L
  }
  sparseMatrix(Indx1[1:(place - 1)], Indx2[1:(place - 1)],
               x = S[1:(place - 1)], dims = c(n * m, n * m))
}

#' Energy matrices over a triangulation
#'
#' Computes the mass matrix and the first- and second-order energy matrices for
#' the bivariate Bernstein basis over a triangulation.
#' @param V the \code{N} by two matrix of vertices.
#' @param Tr the triangulation matrix.
#' @param d degree of polynomials.
#' @param mixed logical. If \code{TRUE} (the default), \code{K2deri} includes
#'   the mixed partial derivative with weight two, so that the integrand is the
#'   squared Frobenius norm of the Hessian. Set to \code{FALSE} to reproduce the
#'   earlier behaviour.
#' @return a list with components \code{K2deri} (second-order energy),
#'   \code{K1deri} (first-order energy) and \code{K2} (mass matrix).
#' @export
energy <- function(V, Tr, d, mixed = TRUE) {
  locFun2 <- if (mixed) locEng2 else locEng
  
  # second-order energy: uses degree d-2 inner coefficients
  K2deri <- assembleEng(V, Tr, d, BPST::build(d - 2), locFun2)
  
  # first-order energy: uses degree d-1 inner coefficients
  K1deri <- assembleEng(V, Tr, d, BPST::build(d - 1), locEng1)
  
  # mass matrix: area-weighted degree d inner coefficients
  massFun <- function(V1, V2, V3, Mat, d) {
    m    <- (d + 1) * (d + 2) / 2
    area <- diag(rep(abs(triarea(V1, V2, V3)), m), m)
    area %*% as.matrix(Mat)
  }
  K2 <- assembleEng(V, Tr, d, BPST::build(d), massFun)
  
  return(list(K2deri = K2deri, K1deri = K1deri, K2 = K2))
}
