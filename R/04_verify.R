# Independent recomputation of the fully adjusted primary model with a hand-coded sandwich estimator.
# Usage: Rscript R/04_verify.R PRIVATE_DIR OUTPUT_DIR
args <- commandArgs(TRUE)
if (length(args) != 2) stop("Usage: Rscript R/04_verify.R PRIVATE_DIR OUTPUT_DIR")
private <- args[1]; out <- args[2]
primary <- read.csv(file.path(out, "primary.csv"))
rows <- NULL
for (db in c("mimic", "eicu")) {
  d <- read.csv(file.path(private, paste0(db, ".csv")), na.strings = c("", "NA"))
  d <- d[d$po2 < 80 & !is.na(d$na) & d$na >= 135 & d$na <= 145 & !is.na(d$cr_m) & !is.na(d$bun_m) &
           d$cr_m == d$bun_m & !is.na(d$peak), ]
  X <- cbind(1, ratio10 = d$bun / d$cr / 10, age = d$age, female = d$female, na = d$na, logcr = log2(d$cr),
             po2 = d$po2, ph = d$ph, co2 = d$co2, elapsed = log1p((d$m - d$hospstart) / 1440), logglu = log2(d$glu))
  keep <- complete.cases(X)
  X <- X[keep, ]; y <- as.numeric(d$peak[keep] > 145); site <- d$site[keep]
  beta <- rep(0, ncol(X))
  for (it in 1:50) {                                    # Newton-Raphson for the logistic likelihood
    p <- plogis(drop(X %*% beta))
    step <- solve(crossprod(X, X * (p * (1 - p))), crossprod(X, y - p))
    beta <- beta + drop(step)
    if (max(abs(step)) < 1e-10) break
  }
  p <- plogis(drop(X %*% beta))
  bread <- solve(crossprod(X, X * (p * (1 - p))))
  scores <- X * (y - p)
  if (db == "eicu") {
    G <- length(unique(site)); n <- nrow(X); k <- ncol(X)
    S <- rowsum(scores, site)
    V <- bread %*% crossprod(S) %*% bread * G / (G - 1) * (n - 1) / (n - k)
  } else V <- bread %*% crossprod(scores) %*% bread
  se <- sqrt(V[2, 2]); est <- exp(beta[2]); lo <- exp(beta[2] - qnorm(.975) * se); hi <- exp(beta[2] + qnorm(.975) * se)
  pv <- 2 * pnorm(-abs(beta[2] / se))
  r <- primary[primary$source == db & primary$key == "model3", ]
  ok <- r$n == nrow(X) && r$events == sum(y) && isTRUE(all.equal(unname(c(est, lo, hi)), unname(c(r$est, r$lo, r$hi)), tolerance = 1e-5))
  rows <- rbind(rows, data.frame(source = db, n = nrow(X), events = sum(y), OR = unname(est), lower = unname(lo), upper = unname(hi), p = unname(pv), matched = ok))
}
write.csv(rows, file.path(out, "independent_verification.csv"), row.names = FALSE)
if (!all(rows$matched)) stop("Independent recomputation did not match the primary estimates")
cat("Verification finished\n")
