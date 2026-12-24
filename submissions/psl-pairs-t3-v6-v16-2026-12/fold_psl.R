# CA(v + q(q^2-1)/4 ; 3, q+1, v) with v = (q+1)/2, for a prime power q = 3 mod 4. Base R only, no search.
#
#   Rscript fold_psl.R q > array.txt        (q = 3, 7, 11, 19, 23, 27, 31, 43, 47, ...)
#
# Columns are the q+1 points of the projective line over GF(q): 0..q-1 and infinity.
# z(x) = -1/x swaps the points in v = (q+1)/2 pairs (it fixes no point because -1 is not a square). The pairs are the symbols.
# Row g, for g in PSL(2,q): the entry in column x is the pair that contains g(x). The rows g and z*g are equal, so there are
# q(q^2-1)/4 different rows. The v constant rows are added.
# The starter row is the identity of PSL(2,q): column x holds the pair containing x.

# Addition and multiplication tables of GF(q), indexed [a + 1, b + 1];
# q prime, or 27 = 3^3 with x^3 = x + 2 (x^3 - x + 1 = 0)
field <- function(q) {
  r <- floor(sqrt(q))
  if (r < 2 || all(q %% 2:r != 0)) {
    a <- 0:(q - 1)
    return(list(A = outer(a, a, function(x, y) (x + y) %% q),
                M = outer(a, a, function(x, y) (x * y) %% q)))
  }
  if (q != 27) stop("field not built in")
  dig <- function(a) c(a %% 3, (a %/% 3) %% 3, a %/% 9)
  num <- function(d) d[1] %% 3 + 3 * (d[2] %% 3) + 9 * (d[3] %% 3)
  mul <- function(a, b) {
    r <- numeric(5)
    da <- dig(a); db <- dig(b)
    for (i in 1:3) for (j in 1:3) r[i + j - 1] <- r[i + j - 1] + da[i] * db[j]
    for (i in c(4, 3)) {            # 0-based degrees 4 and 3, reduced with x^3 = x + 2
      r[i - 1] <- r[i - 1] + r[i + 1]
      r[i - 2] <- r[i - 2] + 2 * r[i + 1]
    }
    num(r)
  }
  a <- 0:(q - 1)
  list(A = outer(a, a, Vectorize(function(x, y) num(dig(x) + dig(y)))),
       M = outer(a, a, Vectorize(mul)))
}

build <- function(q) {
  f <- field(q); A <- f$A; M <- f$M
  inf <- q
  add <- function(x, y) A[x + 1, y + 1]
  mul <- function(x, y) M[x + 1, y + 1]
  neg <- vapply(0:(q - 1), function(a) which(A[a + 1, ] == 0) - 1, numeric(1))     # neg[a + 1] = -a
  inv <- c(NA, vapply(1:(q - 1), function(a) which(M[a + 1, ] == 1) - 1, numeric(1)))  # inv[a + 1] = 1/a
  squares <- sort(unique(vapply(1:(q - 1), function(a) mul(a, a), numeric(1))))
  stopifnot(length(squares) == (q - 1) / 2, !(neg[2] %in% squares))
  z <- c(inf, vapply(1:(q - 1), function(x) neg[inv[x + 1] + 1], numeric(1)), 0)    # z[x + 1] = z(x) = -1/x
  symbol <- rep(NA_integer_, q + 1); v <- 0L
  for (x in 0:q) {
    stopifnot(z[x + 1] != x, z[z[x + 1] + 1] == x)
    if (is.na(symbol[x + 1])) { symbol[x + 1] <- symbol[z[x + 1] + 1] <- v; v <- v + 1L }
  }
  rows <- list()
  # every element of PSL(2,q) is x -> s x + b, or x -> b - s/(x + d), with s a nonzero square
  for (s in squares) for (b in 0:(q - 1)) {
    line <- c(vapply(0:(q - 1), function(x) add(mul(s, x), b), numeric(1)), inf)
    rows[[length(rows) + 1L]] <- symbol[line + 1]
    for (d in 0:(q - 1)) {
      g <- c(vapply(0:(q - 1), function(x) {
        t <- add(x, d)
        if (t == 0) inf else add(b, neg[mul(s, inv[t + 1]) + 1])
      }, numeric(1)), b)
      rows[[length(rows) + 1L]] <- symbol[g + 1]
    }
  }
  m <- do.call(rbind, rows)
  m <- m[!duplicated(m), , drop = FALSE]
  stopifnot(nrow(m) == q * (q * q - 1) / 4)
  m <- rbind(m, matrix(rep(0:(v - 1L), each = q + 1), ncol = q + 1, byrow = TRUE))
  m[do.call(order, as.data.frame(m)), , drop = FALSE]
}

if (sys.nframe() == 0L) {
  q <- as.integer(commandArgs(trailingOnly = TRUE)[1])
  m <- build(q)
  cat(apply(m, 1, paste, collapse = " "), sep = "\n")
}
