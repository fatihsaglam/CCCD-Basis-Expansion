# Basis functions built from CCCD cover balls: scaled distance, ball-hinge and CCCD-RBF.

# n x K matrix of rho_k(z) = ||z - c_k|| / r_k.
scaled_distance <- function(z, centers, radii) {
  z <- as.matrix(z); centers <- as.matrix(centers)
  d2 <- outer(rowSums(z^2), rowSums(centers^2), "+") - 2 * z %*% t(centers)
  d <- sqrt(pmax(d2, 0))
  sweep(d, 2, pmax(radii, 1e-10), "/")
}

# Candidate basis matrix.
#   basis = "rbf":   exp(-rho^2 / 2)                       (1 column per ball)
#   basis = "hinge": max(0, 1 - rho), max(0, rho - 1)      (2 columns per ball)
# Attribute "info" describes every column (ball index, ball class, kind, radius).
build_basis <- function(z, balls, basis = c("rbf", "hinge")) {
  basis <- match.arg(basis)
  K <- length(balls$radii)
  if (K == 0) {   # empty dictionary (e.g. every ball has radius 0)
    B <- matrix(0, nrow(z), 0)
    attr(B, "info") <- data.frame(term = character(0), ball = integer(0), class = character(0),
                                  kind = character(0), radius = numeric(0))
    return(B)
  }
  rho <- scaled_distance(z, balls$centers, balls$radii)
  ball_info <- data.frame(ball = seq_len(K), class = balls$class, radius = balls$radii,
                          stringsAsFactors = FALSE)

  if (basis == "rbf") {
    B <- exp(-rho^2 / 2)
    info <- cbind(ball_info, kind = "rbf")
  } else {
    B <- cbind(pmax(1 - rho, 0), pmax(rho - 1, 0))   # matrix first: pmax keeps its dims
    info <- rbind(cbind(ball_info, kind = "inner"), cbind(ball_info, kind = "outer"))
  }
  info$term <- paste0(info$kind, "_b", info$ball, "_c", info$class)
  colnames(B) <- info$term
  attr(B, "info") <- info[, c("term", "ball", "class", "kind", "radius")]
  B
}
