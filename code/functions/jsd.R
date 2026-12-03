#' jsd: perform jensen-shannon distance; MUST FIND BETTER WAY
jsd_v0 <- function(a, b) {
  a <- apply(a + 1, 2, function(x) {
    x / sum(x)
  })
  b <- apply(b + 1, 2, function(x) {
    x / sum(x)
  })

  js_v0 <- function(p, q) {
    #jensen-shannon from https://stackoverflow.com/questions/11226627/jensen-shannon-divergence-in-r
    n <- 0.5 * (p + q)
    JS <- sqrt(0.5 * (sum(p * log((p / n)) + sum(q * (log((q / n)))))))
    return(JS)
  }

  mat <- matrix(NA, nrow = ncol(a), ncol = ncol(b))
  for (i in 1:ncol(a)) {
    for (j in 1:ncol(b)) {
      mat[i, j] <- js_v0(a[, i], b[, j])
    }
  }

  rownames(mat) <- colnames(a)
  colnames(mat) <- colnames(b)

  return(mat)
}

js <- function(p, q, divergence = FALSE) {
  require(philentropy)
  m <- cbind(p, q)
  m <- apply(m, 2, function(x) {
    x / sum(x)
  })
  m <- m[rowSums(m) > 0, ]

  y <- suppressMessages(philentropy::JSD(t(m)))

  if (divergence == FALSE) {
    y <- sqrt(y)
  }

  return(y)
}

#' jsd: perform jensen-shannon distance
jsd <- function(a, b) {
  mat <- matrix(NA, nrow = ncol(a), ncol = ncol(b))
  for (i in 1:ncol(a)) {
    for (j in 1:ncol(b)) {
      mat[i, j] <- js(a[, i], b[, j])
    }
  }

  rownames(mat) <- colnames(a)
  colnames(mat) <- colnames(b)

  return(mat)
}
