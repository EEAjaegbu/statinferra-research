# Probability Distribution & Statistical Inference Laboratory | Ebuka Emmanuel Ajaegbu, CIA, ACS
# Model: Normal Distribution
# Generated with R version 4.6.0 (2026-04-24)
# Run in a fresh R session. No Shiny app or external script is needed.
model <- local({
mu <- 0L
sigma <- 1L
model_density <- function (x) { dnorm(x, mu, sigma) }
model_cdf <- function (x) { pnorm(x, mu, sigma) }
model_upper <- function (x) { pnorm(x, mu, sigma, lower.tail = FALSE) }
model_quantile <- function (p) { qnorm(p, mu, sigma) }
model_random <- function (n) { rnorm(n, mu, sigma) }
list(density=model_density, cdf=model_cdf, upper=model_upper, quantile=model_quantile, random=model_random, mean=0L, variance=1)
})
spec <- list(a = -0.99999980961110602, b = 0.99999980961110602, event = "upper")
calculate_probability <- function (model, spec) {
    a <- spec$a
    b <- spec$b
    if (isTRUE(model$discrete)) {
        pa <- model$density(a)
        result <- switch(spec$event, between = if (model$cdf(a) > 0.5) model$upper(a) + pa - model$upper(b) else model$cdf(b) - model$cdf(a) + pa, lower = model$cdf(a), upper = model$upper(a), outside = model$cdf(a) - pa + model$upper(b), exact = pa)
        return(max(0, min(1, result)))
    }
    probability <- switch(spec$event, between = {
        fa <- model$cdf(a)
        fb <- model$cdf(b)
        if (fa > 0.5) model$upper(a) - model$upper(b) else fb - fa
    }, lower = model$cdf(a), upper = model$upper(a), outside = model$cdf(a) + model$upper(b), exact = 0)
    max(0, min(1, probability))
}
event_membership <- function (x, spec) {
    a <- spec$a
    b <- spec$b
    switch(spec$event, between = x >= a & x <= b, lower = x <= a, upper = x > a, outside = x < a | x > b, exact = x == a)
}
probability <- calculate_probability(model, spec)
print(probability, digits=12)
print(100 * probability, digits=12)
quantile_probability <- 0.97499999999999998
print(model$quantile(quantile_probability))
limits <- c(-2.5758293035488999, 2.5758293035488999)
x <- seq(limits[1], limits[2], length.out=1000)
plot(x, model$density(x), type='l', col='#286C91', xlab='x', ylab='Density')
plot(x, model$cdf(x), type='l', col='#087F75', xlab='x', ylab='Cumulative probability')
