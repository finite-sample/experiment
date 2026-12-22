library(experiment)

# Unequal numbers of clusters in the two arms expose a cross-arm correction.
d <- data.frame(id = factor(rep(1:5, each = 5)),
                A = rep(c(0, 0, 0, 1, 1), each = 5),
                Z = rep(c(0, 0, 1, 1, 1), 5),
                D = rep(c(0, 0, 1, 1, 0), 5),
                Y = (1:25) %% 7)
a <- CADEreg(d)
b <- CADEreg(transform(d, A = 1 - A))

# With full compliance, a weighted regression in one arm gives the same HC2.
d$D <- d$Z
full <- CADEreg(d)
for (arm in 0:1) {
    g <- subset(d, A == arm)
    fit <- lm(Y ~ Z, data = g, weights = 1 / ave(Z, id, Z, FUN = length))
    x <- model.matrix(fit)
    w <- weights(fit)
    influence <- solve(crossprod(x, w * x), t(w * x))[2, ]
    expected <- sum((influence * residuals(fit))^2 / (1 - hatvalues(fit)))
    field <- paste0("var", arm, ".hc2")
    stopifnot(all.equal(full[[field]], expected),
              all.equal(a[[field]], b[[paste0("var", 1 - arm, ".hc2")]]))
}
