# Probability Distribution & Statistical Inference Laboratory | Ebuka Emmanuel Ajaegbu, CIA, ACS
discrete_factory <- function (kind, pars) 
{
    p <- pars$p
    n <- pars$n
    lambda <- pars$lambda
    r <- pars$r
    a <- pars$a
    b <- pars$b
    N <- pars$N
    K <- pars$K
    alpha <- pars$alpha
    beta <- pars$beta
    finite <- function(x, w) {
        o <- order(x)
        x <- x[o]
        w <- w[o]
        w <- w/sum(w)
        keep <- w > 0
        x <- x[keep]
        w <- w[keep]
        cw <- cumsum(w)
        cw[length(cw)] <- 1
        list(density = function(t) {
            i <- match(t, x)
            v <- numeric(length(t))
            v[!is.na(i)] <- w[i[!is.na(i)]]
            v
        }, cdf = function(t) c(0, cw)[findInterval(t, x) + 1L], upper = function(t) c(rev(cumsum(rev(w))), 
            0)[findInterval(t, x) + 1L], quantile = function(t) vapply(t, function(q) x[which(cw >= 
            q)[1]], numeric(1)), random = function(n) x[sample.int(length(x), n, 
            replace = TRUE, prob = w)], mean = sum(x * w), variance = sum(w * (x - 
            sum(x * w))^2), mode = paste(format(x[w == max(w)], trim = TRUE), collapse = ", "), 
            points = x)
    }
    base <- function(d, f, u, q, rr, mu, v, mode) list(density = d, cdf = f, upper = u, 
        quantile = q, random = rr, mean = mu, variance = v, mode = mode, points = NULL)
    if (kind == "bernoulli") {
        z <- finite(0:1, c(1 - p, p))
        label <- "Bernoulli"
        formula <- "p_X(x)=p^x(1-p)^{1-x}"
        support <- "x=0,1"
        mf <- "p"
        vf <- "p(1-p)"
        desc <- "A single binary trial."
    }
    if (kind == "binomial") {
        z <- base(function(x) dbinom(x, n, p), function(x) pbinom(x, n, p), function(x) pbinom(x, 
            n, p, lower.tail = FALSE), function(q) qbinom(q, n, p), function(B) rbinom(B, 
            n, p), n * p, n * p * (1 - p), if (p == 1) 
            n
        else if (p == 0) 
            0
        else if ((n + 1) * p == floor((n + 1) * p)) 
            paste((n + 1) * p - 1, (n + 1) * p, sep = ", ")
        else floor((n + 1) * p))
        label <- "Binomial"
        formula <- "p_X(x)=\\binom{n}{x}p^x(1-p)^{n-x}"
        support <- "x=0,1,\\ldots,n"
        mf <- "np"
        vf <- "np(1-p)"
        desc <- "Number of successes in a fixed number of independent Bernoulli trials with constant probability."
    }
    if (kind == "poisson") {
        z <- base(function(x) dpois(x, lambda), function(x) ppois(x, lambda), function(x) ppois(x, 
            lambda, lower.tail = FALSE), function(q) qpois(q, lambda), function(B) rpois(B, 
            lambda), lambda, lambda, if (lambda > 0 && lambda == floor(lambda)) 
            paste(lambda - 1, lambda, sep = ", ")
        else floor(lambda))
        label <- "Poisson"
        formula <- "p_X(x)=e^{-\\lambda}\\lambda^x/x!"
        support <- "x=0,1,2,\\ldots"
        mf <- "\\lambda"
        vf <- mf
        desc <- "Counts in a fixed exposure under a constant-rate Poisson process."
    }
    if (kind == "geometric") {
        z <- base(function(x) dgeom(x, p), function(x) pgeom(x, p), function(x) pgeom(x, 
            p, lower.tail = FALSE), function(q) qgeom(q, p), function(B) rgeom(B, 
            p), (1 - p)/p, (1 - p)/p^2, 0)
        label <- "Geometric"
        formula <- "p_X(x)=(1-p)^xp"
        support <- "x=0,1,2,\\ldots"
        mf <- "(1-p)/p"
        vf <- "(1-p)/p^2"
        desc <- "Number of failures before the first success in independent Bernoulli trials."
    }
    if (kind == "negative_binomial") {
        z <- base(function(x) dnbinom(x, r, p), function(x) pnbinom(x, r, p), function(x) pnbinom(x, 
            r, p, lower.tail = FALSE), function(q) qnbinom(q, r, p), function(B) rnbinom(B, 
            r, p), r * (1 - p)/p, r * (1 - p)/p^2, if (p == 1 || r <= 1) 
            0
        else {
            v <- (r - 1) * (1 - p)/p
            if (v == floor(v) && v > 0) 
                paste(v - 1, v, sep = ", ")
            else floor(v)
        })
        label <- "Negative Binomial"
        formula <- "p_X(x)=\\binom{x+r-1}{x}p^r(1-p)^x"
        support <- "x=0,1,2,\\ldots"
        mf <- "r(1-p)/p"
        vf <- "r(1-p)/p^2"
        desc <- "Number of failures before the r-th success in independent Bernoulli trials."
    }
    if (kind == "hypergeometric") {
        mu <- n * K/N
        v <- if (N == 1) 
            0
        else n * (K/N) * (1 - K/N) * (N - n)/(N - 1)
        z <- base(function(x) dhyper(x, K, N - K, n), function(x) phyper(x, K, N - 
            K, n), function(x) phyper(x, K, N - K, n, lower.tail = FALSE), function(q) qhyper(q, 
            K, N - K, n), function(B) rhyper(B, K, N - K, n), mu, v, {
            t <- (n + 1) * (K + 1)/(N + 2)
            if (t == floor(t) && t - 1 >= max(0, n - (N - K))) 
                paste(t - 1, t, sep = ", ")
            else floor(t)
        })
        label <- "Hypergeometric"
        formula <- "p_X(x)=\\frac{\\binom Kx\\binom{N-K}{n-x}}{\\binom Nn}"
        support <- "\\max(0,n-N+K)\\le x\\le\\min(n,K),\\quad x\\in\\mathbb Z"
        mf <- "nK/N"
        vf <- "n(K/N)(1-K/N)(N-n)/(N-1),\\ N>1"
        desc <- "Successes in sampling without replacement from a finite population."
    }
    if (kind == "discrete_uniform") {
        z <- finite(seq(a, b), rep(1, b - a + 1))
        z$mode <- "All support"
        label <- "Discrete Uniform"
        formula <- "p_X(x)=1/(b-a+1)"
        support <- "x=a,a+1,\\ldots,b"
        mf <- "(a+b)/2"
        vf <- "((b-a+1)^2-1)/12"
        desc <- "All integer outcomes in a finite interval have equal probability."
    }
    if (kind == "beta_binomial") {
        x <- 0:n
        w <- exp(lchoose(n, x) + lbeta(x + alpha, n - x + beta) - lbeta(alpha, beta))
        z <- finite(x, w)
        label <- "Beta-Binomial"
        formula <- "p_X(x)=\\binom nx B(x+\\alpha,n-x+\\beta)/B(\\alpha,\\beta)"
        support <- "x=0,1,\\ldots,n"
        mf <- "n\\alpha/(\\alpha+\\beta)"
        vf <- "\\frac{n\\alpha\\beta(\\alpha+\\beta+n)}{(\\alpha+\\beta)^2(\\alpha+\\beta+1)}"
        desc <- "A binomial count with a beta-distributed success probability, allowing extra-binomial variation."
    }
    if (kind == "logarithmic") {
        L <- -log1p(-p)
        d <- function(x) {
            v <- numeric(length(x))
            ok <- is.finite(x) & x >= 1 & x == floor(x)
            v[ok] <- exp(x[ok] * log(p))/x[ok]/L
            v
        }
        u <- function(x) vapply(x, function(t) {
            if (t < 1) 
                return(1)
            if (t == Inf) 
                return(0)
            k <- floor(t)
            if (p^(k + 1) == 0) 
                return(0)
            max(0, min(1, integrate(function(z) z^k/(1 - z), 0, p, rel.tol = 1e-09)$value/L))
        }, numeric(1))
        f <- function(x) 1 - u(x)
        q <- function(prob) vapply(prob, function(t) {
            if (t <= 0) 
                return(1)
            if (t >= 1) 
                return(Inf)
            lo <- 0
            hi <- 1
            while (f(hi) < t) hi <- hi * 2
            while (hi - lo > 1) {
                mid <- floor((hi + lo)/2)
                if (f(mid) >= t) 
                  hi <- mid
                else lo <- mid
            }
            hi
        }, numeric(1))
        rr <- function(B) {
            out <- numeric(B)
            i <- 0L
            while (i < B) {
                k <- min(100000L, max(100L, 4L * (B - i)))
                y <- rgeom(k, 1 - p) + 1
                y <- y[runif(k) <= 1/y]
                j <- min(length(y), B - i)
                if (j > 0) {
                  out[i + seq_len(j)] <- y[seq_len(j)]
                  i <- i + j
                }
            }
            out
        }
        mu <- p/((1 - p) * L)
        z <- base(d, f, u, q, rr, mu, p/((1 - p)^2 * L) - mu^2, 1)
        label <- "Logarithmic"
        formula <- "p_X(x)=p^x/(xL),\\quad L=-\\log(1-p)"
        support <- "x=1,2,\\ldots"
        mf <- "p/((1-p)L)"
        vf <- "p/((1-p)^2L)-(\\mathbb E[X])^2"
        desc <- "Positive integer counts with probabilities proportional to p raised to x divided by x."
    }
    if (kind == "custom") {
        z <- finite(pars$values, pars$weights)
        label <- "Custom Discrete"
        formula <- "p_X(x_i)=p_i,\\quad\\sum_i p_i=1"
        support <- "x\\in\\{x_1,\\ldots,x_k\\}"
        mf <- "\\sum_i x_i p_i"
        vf <- "\\sum_i(x_i-\\mu)^2p_i"
        desc <- "A user-defined finite probability mass function, including noninteger outcomes."
    }
    z$name <- paste(label, "Distribution")
    z$parameters <- if (kind == "custom") 
        paste(length(pars$values), "user-defined outcomes")
    else paste(paste(names(pars), unlist(pars), sep = " = "), collapse = ", ")
    z$discrete <- TRUE
    z$kind <- kind
    z$pars <- pars
    z$notation <- paste0("X\\sim\\text{", label, "}")
    z$support <- support
    z$pdf_formula <- formula
    z$mean_formula <- paste0("\\mathbb E[X]=", mf)
    z$variance_formula <- paste0("\\operatorname{Var}(X)=", vf)
    z$description <- desc
    z$parameter_notes <- z$parameters
    z$application <- "Use count or finite-outcome models where the stated assumptions are appropriate."
    z$mode <- as.character(z$mode)
    z
}
model <- discrete_factory("binomial", list(n = 20L, p = 0.12))
spec <- list(a = 2L, b = 4L, event = "exact")
calculate_probability <- function (model, spec) 
{
    a <- spec$a
    b <- spec$b
    if (isTRUE(model$discrete)) {
        pa <- model$density(a)
        result <- switch(spec$event, between = if (model$cdf(a) > 0.5) model$upper(a) + 
            pa - model$upper(b) else model$cdf(b) - model$cdf(a) + pa, lower = model$cdf(a), 
            upper = model$upper(a), outside = model$cdf(a) - pa + model$upper(b), 
            exact = pa)
        return(max(0, min(1, result)))
    }
    probability <- switch(spec$event, between = {
        fa <- model$cdf(a)
        fb <- model$cdf(b)
        if (fa > 0.5) {
            model$upper(a) - model$upper(b)
        } else {
            fb - fa
        }
    }, lower = model$cdf(a), upper = model$upper(a), outside = model$cdf(a) + model$upper(b), 
        exact = 0)
    max(0, min(1, probability))
}
event_membership <- function (x, spec) 
{
    a <- spec$a
    b <- spec$b
    switch(spec$event, between = x >= a & x <= b, lower = x <= a, upper = x > a, 
        outside = x < a | x > b, exact = x == a)
}
probability <- calculate_probability(model, spec)
print(probability, digits=12)
print(100 * probability, digits=12)
quantile_probability <- 0.97499999999999998
print(model$quantile(quantile_probability))
limits <- c(0, 7)
x <- seq(limits[1], limits[2], length.out=1000)
x <- if(is.null(model$points)) seq(ceiling(limits[1]),floor(limits[2])) else model$points[model$points>=limits[1]&model$points<=limits[2]]; plot(x,model$density(x),type='h',xlab='Outcome',ylab='Probability mass',col='#286C91')
plot(x,model$cdf(x),type='s',xlab='Outcome',ylab='Cumulative probability')