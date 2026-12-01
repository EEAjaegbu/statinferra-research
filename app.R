library(shiny)
library(ggplot2)

# ============================================================
# SHINYLIVE DOWNLOAD COMPATIBILITY (Chromium issue 468227)
# https://shiny.posit.co/r/components/inputs/download-button/
# Preserve Shiny's download binding; remove the HTML download
# attribute so the Shinylive service worker can serve the file.
# ============================================================
downloadButton <- function(...) {
  tag <- shiny::downloadButton(...)
  tag$attribs$download <- NULL
  tag
}

downloadLink <- function(...) {
  tag <- shiny::downloadLink(...)
  tag$attribs$download <- NULL
  tag
}

# ============================================================
# PROBABILITY DISTRIBUTION & STATISTICAL INFERENCE LABORATORY
#
# Author: Ebuka Emmanuel Ajaegbu, CIA, ACS
# Discipline: Applied Statistics and Statistical Inference
# Research Laboratory: 02
# Version: 3.1.1
# Year: 2026
#
# A unified academic application for discrete and continuous probability
# modelling, statistical inference and Monte Carlo simulation.
# ============================================================


# ============================================================
# 1. ACADEMIC COLOUR SYSTEM
# ============================================================

NAVY       <- "#142D4E"
BLUE       <- "#286C91"
GOLD       <- "#B58A45"
TEAL       <- "#087F75"
SLATE      <- "#64748B"
MIST       <- "#C5D2DF"
WHITE      <- "#FFFFFF"
BACKGROUND <- "#F3F5F8"
INK        <- "#243447"


# ============================================================
# 2. GENERAL HELPER FUNCTIONS
# ============================================================

format_number <- function(x, digits = 4) {
  
  if (is.nan(x)) {
    return("Undefined")
  }
  
  if (is.na(x)) {
    return("Undefined")
  }
  
  if (is.infinite(x)) {
    return(
      if (x > 0) "Infinity" else "-Infinity"
    )
  }
  
  if (x != 0 && (abs(x) >= 1e9 || abs(x) < 1e-4)) {
    return(formatC(x, digits = digits, format = "e"))
  }
  format(signif(x, max(digits, 7)), scientific = FALSE, trim = TRUE, big.mark = ",")
}


format_percentage <- function(x, digits = 4) {
  
  sprintf(
    paste0("%.", digits, "f%%"),
    100 * x
  )
  
}


percentage_axis <- function(x) {
  
  paste0(
    round(x * 100, 1),
    "%"
  )
  
}


positive_number <- function(x) {
  
  length(x) == 1 &&
    is.finite(x) &&
    x > 0
  
}


finite_number <- function(x) {
  
  length(x) == 1 &&
    is.finite(x)
  
}


equation <- function(tex) {
  
  div(
    class = "equation-box",
    paste0("$$", tex, "$$")
  )
  
}


metric_card <- function(label, output_id, formula) {
  
  div(
    class = "metric",
    
    div(
      class = "metric-label",
      label
    ),
    
    div(
      class = "metric-value",
      textOutput(
        output_id,
        inline = TRUE
      )
    ),
    
    div(
      class = "metric-formula",
      formula
    )
  )
  
}


# ============================================================
# 3. CUSTOM CONTINUOUS DISTRIBUTION FUNCTIONS
#
# These functions implement distributions that are not
# directly available through the standard R distribution
# functions.
# ============================================================


# ------------------------------------------------------------
# LAPLACE DISTRIBUTION
# ------------------------------------------------------------

dlaplace <- function(x, mu = 0, b = 1) {
  
  exp(-abs(x - mu) / b) / (2 * b)
  
}


plaplace <- function(x, mu = 0, b = 1,
                     lower.tail = TRUE) {
  
  z <- (x - mu) / b
  
  result <- numeric(length(z))
  
  left <- z < 0
  
  if (lower.tail) {
    
    result[left] <- 0.5 * exp(z[left])
    
    result[!left] <-
      1 - 0.5 * exp(-z[!left])
    
  } else {
    
    result[left] <-
      1 - 0.5 * exp(z[left])
    
    result[!left] <-
      0.5 * exp(-z[!left])
    
  }
  
  result
  
}


qlaplace <- function(p, mu = 0, b = 1) {
  
  result <- numeric(length(p))
  
  left <- p < 0.5
  
  result[left] <-
    mu + b * log(2 * p[left])
  
  result[!left] <-
    mu - b * log(2 * (1 - p[!left]))
  
  result
  
}


rlaplace <- function(n, mu = 0, b = 1) {
  
  qlaplace(
    runif(n),
    mu = mu,
    b = b
  )
  
}


# ------------------------------------------------------------
# RAYLEIGH DISTRIBUTION
# ------------------------------------------------------------

drayleigh <- function(x, sigma = 1) {
  
  result <- numeric(length(x))
  
  valid <- is.finite(x) & x >= 0
  
  z <- x[valid] / sigma
  
  result[valid] <-
    (z / sigma) * exp(-z^2 / 2)
  
  result
  
}


prayleigh <- function(x, sigma = 1,
                      lower.tail = TRUE) {
  
  z <- pmax(x, 0) / sigma
  
  if (lower.tail) {
    
    -expm1(-z^2 / 2)
    
  } else {
    
    exp(-z^2 / 2)
    
  }
  
}


qrayleigh <- function(p, sigma = 1) {
  
  sigma * sqrt(-2 * log1p(-p))
  
}


rrayleigh <- function(n, sigma = 1) {
  
  qrayleigh(
    runif(n),
    sigma
  )
  
}


# ------------------------------------------------------------
# PARETO DISTRIBUTION
# Type I Pareto parameterisation
# ------------------------------------------------------------

dpareto <- function(x, xm = 1, alpha = 3) {
  
  result <- numeric(length(x))
  
  valid <- x >= xm
  
  result[valid] <-
    (alpha / x[valid]) *
    exp(
      alpha * (log(xm) - log(x[valid]))
    )
  
  result
  
}


ppareto <- function(x, xm = 1, alpha = 3,
                    lower.tail = TRUE) {
  
  log_survival <- alpha *
    (log(xm) - log(pmax(x, xm)))
  
  if (lower.tail) {
    
    -expm1(log_survival)
    
  } else {
    
    exp(log_survival)
    
  }
  
}


qpareto <- function(p, xm = 1, alpha = 3) {
  
  xm * exp(
    -log1p(-p) / alpha
  )
  
}


rpareto <- function(n, xm = 1, alpha = 3) {
  
  qpareto(
    runif(n),
    xm = xm,
    alpha = alpha
  )
  
}


# ------------------------------------------------------------
# TRIANGULAR DISTRIBUTION
#
# a = minimum
# b = maximum
# c = mode
# ------------------------------------------------------------

dtriangular <- function(x, a = 0, b = 10, c = 5) {
  
  result <- numeric(length(x))
  
  if (c > a) {
    
    left <- x >= a & x < c
    
    result[left] <-
      2 * (x[left] - a) /
      ((b - a) * (c - a))
    
  }
  
  if (c < b) {
    
    right <- x > c & x <= b
    
    result[right] <-
      2 * (b - x[right]) /
      ((b - a) * (b - c))
    
  }
  
  result[x == c] <- 2 / (b - a)
  
  result
  
}


ptriangular <- function(x, a = 0, b = 10, c = 5,
                        lower.tail = TRUE) {
  
  result <- numeric(length(x))
  
  result[x >= b] <- 1
  
  if (c > a) {
    
    left <- x > a & x <= c
    
    result[left] <-
      (x[left] - a)^2 /
      ((b - a) * (c - a))
    
  }
  
  if (c < b) {
    
    right <- x > c & x < b
    
    result[right] <-
      1 -
      (b - x[right])^2 /
      ((b - a) * (b - c))
    
  }
  
  if (lower.tail) {
    
    return(result)
    
  }
  
  survival <- 1 - result
  
  if (c < b) {
    
    right <- x >= c & x < b & x >= a
    
    survival[right] <-
      (b - x[right])^2 /
      ((b - a) * (b - c))
    
  }
  
  survival
  
}


qtriangular <- function(p, a = 0, b = 10, c = 5) {
  
  threshold <- (c - a) / (b - a)
  
  result <- numeric(length(p))
  
  left <- p < threshold
  
  result[left] <-
    a + sqrt(
      p[left] * (b - a) * (c - a)
    )
  
  result[!left] <-
    b - sqrt(
      (1 - p[!left]) *
        (b - a) *
        (b - c)
    )
  
  result[p == 0] <- a
  
  result[p == 1] <- b
  
  result
  
}


rtriangular <- function(n, a = 0, b = 10, c = 5) {
  
  qtriangular(
    runif(n),
    a = a,
    b = b,
    c = c
  )
  
}


# ============================================================
# 4. COMMON DISTRIBUTION MODEL
#
# Every distribution provides the same statistical interface.
# ============================================================

make_model <- function(
    name,
    parameters,
    density,
    cdf,
    upper,
    quantile,
    random,
    mean,
    variance,
    mode,
    notation,
    support,
    pdf_formula,
    mean_formula,
    variance_formula,
    description,
    parameter_notes,
    application,
    plot_points = numeric(0),
    moment_note = NULL
) {
  
  list(
    
    name = name,
    
    parameters = parameters,
    
    density = density,
    
    cdf = cdf,
    
    upper = upper,
    
    quantile = quantile,
    
    random = random,
    
    mean = mean,
    
    variance = variance,
    
    mode = mode,
    
    notation = notation,
    
    support = support,
    
    pdf_formula = pdf_formula,
    
    mean_formula = mean_formula,
    
    variance_formula = variance_formula,
    
    description = description,
    
    parameter_notes = parameter_notes,
    
    application = application,
    
    plot_points = plot_points,
    
    moment_note = moment_note
    
  )
  
}


# ============================================================
# 5. USER INTERFACE
# ============================================================

reproduction_panel <- function(id, description) {
  div(class = "reproduction-panel",
      div(class="section-label", "Computational reproducibility"),
      h3("Reproduce these results in R"), p(description),
      div(class="figure-note", "Copy into a fresh RStudio script or download the standalone .R file. No Shiny package is required for these replication scripts."),
      tags$button(type="button", class="btn btn-default", "Copy R code",
                  onclick=sprintf("var e=document.getElementById('%s_code'); if(e && navigator.clipboard) {navigator.clipboard.writeText(e.textContent).catch(function(){window.alert('Select the code manually or download the R script.');});} else {window.alert('Select the code manually or download the R script.');}", id)),
      downloadButton(paste0(id,"_script"), "Download R script"),
      verbatimTextOutput(paste0(id,"_code")))
}

model_parameter_panel <- function(condition, ...) {
  conditionalPanel(condition, div(class = "parameter-grid", ...))
}

journey_card <- function(number, title, description, button_id, button_label) {
  div(class="journey-card", div(class="journey-number",number),
      h3(title), p(description), actionButton(button_id,button_label,class="journey-action"))
}
workspace_intro <- function(kicker,title,description) {
  div(class="workspace-intro",div(class="section-label",kicker),h2(title),p(description))
}

# Unified discrete engine. All functions below use base R.
discrete_factory <- function(kind, pars) {
  p <- pars$p; n <- pars$n; lambda <- pars$lambda; r <- pars$r
  a <- pars$a; b <- pars$b; N <- pars$N; K <- pars$K; alpha <- pars$alpha; beta <- pars$beta
  finite <- function(x,w) {
    o <- order(x); x <- x[o]; w <- w[o]; w <- w/sum(w); keep <- w>0; x <- x[keep]; w <- w[keep]; cw <- cumsum(w); cw[length(cw)] <- 1
    list(density=function(t){i<-match(t,x); v<-numeric(length(t)); v[!is.na(i)]<-w[i[!is.na(i)]];v},
         cdf=function(t)c(0,cw)[findInterval(t,x)+1L],
         upper=function(t)c(rev(cumsum(rev(w))),0)[findInterval(t,x)+1L],
         quantile=function(t)vapply(t,function(q)x[which(cw>=q)[1]],numeric(1)),
         random=function(n)x[sample.int(length(x),n,replace=TRUE,prob=w)],
         mean=sum(x*w),variance=sum(w*(x-sum(x*w))^2),mode=paste(format(x[w==max(w)],trim=TRUE),collapse=', '),points=x)
  }
  base <- function(d,f,u,q,rr,mu,v,mode) list(density=d,cdf=f,upper=u,quantile=q,random=rr,mean=mu,variance=v,mode=mode,points=NULL)
  if(kind=='bernoulli') { z<-finite(0:1,c(1-p,p)); label<-'Bernoulli'; formula<-'p_X(x)=p^x(1-p)^{1-x}'; support<-'x=0,1'; mf<-'p'; vf<-'p(1-p)'; desc<-'A single binary trial.' }
  if(kind=='binomial') { z<-base(function(x)dbinom(x,n,p),function(x)pbinom(x,n,p),function(x)pbinom(x,n,p,lower.tail=FALSE),function(q)qbinom(q,n,p),function(B)rbinom(B,n,p),n*p,n*p*(1-p),if(p==1) n else if(p==0) 0 else if((n+1)*p==floor((n+1)*p)) paste((n+1)*p-1,(n+1)*p,sep=', ') else floor((n+1)*p));label<-'Binomial';formula<-'p_X(x)=\\binom{n}{x}p^x(1-p)^{n-x}';support<-'x=0,1,\\ldots,n';mf<-'np';vf<-'np(1-p)';desc<-'Number of successes in a fixed number of independent Bernoulli trials with constant probability.' }
  if(kind=='poisson') { z<-base(function(x)dpois(x,lambda),function(x)ppois(x,lambda),function(x)ppois(x,lambda,lower.tail=FALSE),function(q)qpois(q,lambda),function(B)rpois(B,lambda),lambda,lambda,if(lambda>0 && lambda==floor(lambda)) paste(lambda-1,lambda,sep=', ') else floor(lambda));label<-'Poisson';formula<-'p_X(x)=e^{-\\lambda}\\lambda^x/x!';support<-'x=0,1,2,\\ldots';mf<-'\\lambda';vf<-mf;desc<-'Counts in a fixed exposure under a constant-rate Poisson process.' }
  if(kind=='geometric') { z<-base(function(x)dgeom(x,p),function(x)pgeom(x,p),function(x)pgeom(x,p,lower.tail=FALSE),function(q)qgeom(q,p),function(B)rgeom(B,p),(1-p)/p,(1-p)/p^2,0);label<-'Geometric';formula<-'p_X(x)=(1-p)^xp';support<-'x=0,1,2,\\ldots';mf<-'(1-p)/p';vf<-'(1-p)/p^2';desc<-'Number of failures before the first success in independent Bernoulli trials.' }
  if(kind=='negative_binomial') { z<-base(function(x)dnbinom(x,r,p),function(x)pnbinom(x,r,p),function(x)pnbinom(x,r,p,lower.tail=FALSE),function(q)qnbinom(q,r,p),function(B)rnbinom(B,r,p),r*(1-p)/p,r*(1-p)/p^2,if(p==1 || r<=1) 0 else {v<-(r-1)*(1-p)/p;if(v==floor(v)&&v>0)paste(v-1,v,sep=', ') else floor(v)});label<-'Negative Binomial';formula<-'p_X(x)=\\binom{x+r-1}{x}p^r(1-p)^x';support<-'x=0,1,2,\\ldots';mf<-'r(1-p)/p';vf<-'r(1-p)/p^2';desc<-'Number of failures before the r-th success in independent Bernoulli trials.' }
  if(kind=='hypergeometric') { mu<-n*K/N; v<-if(N==1)0 else n*(K/N)*(1-K/N)*(N-n)/(N-1); z<-base(function(x)dhyper(x,K,N-K,n),function(x)phyper(x,K,N-K,n),function(x)phyper(x,K,N-K,n,lower.tail=FALSE),function(q)qhyper(q,K,N-K,n),function(B)rhyper(B,K,N-K,n),mu,v,{t<-(n+1)*(K+1)/(N+2);if(t==floor(t)&&t-1>=max(0,n-(N-K)))paste(t-1,t,sep=', ') else floor(t)});label<-'Hypergeometric';formula<-'p_X(x)=\\frac{\\binom Kx\\binom{N-K}{n-x}}{\\binom Nn}';support<-'\\max(0,n-N+K)\\le x\\le\\min(n,K),\\quad x\\in\\mathbb Z';mf<-'nK/N';vf<-'n(K/N)(1-K/N)(N-n)/(N-1),\\ N>1';desc<-'Successes in sampling without replacement from a finite population.' }
  if(kind=='discrete_uniform') { z<-finite(seq(a,b),rep(1,b-a+1));z$mode<-'All support';label<-'Discrete Uniform';formula<-'p_X(x)=1/(b-a+1)';support<-'x=a,a+1,\\ldots,b';mf<-'(a+b)/2';vf<-'((b-a+1)^2-1)/12';desc<-'All integer outcomes in a finite interval have equal probability.' }
  if(kind=='beta_binomial') { x<-0:n; w<-exp(lchoose(n,x)+lbeta(x+alpha,n-x+beta)-lbeta(alpha,beta));z<-finite(x,w);label<-'Beta-Binomial';formula<-'p_X(x)=\\binom nx B(x+\\alpha,n-x+\\beta)/B(\\alpha,\\beta)';support<-'x=0,1,\\ldots,n';mf<-'n\\alpha/(\\alpha+\\beta)';vf<-'\\frac{n\\alpha\\beta(\\alpha+\\beta+n)}{(\\alpha+\\beta)^2(\\alpha+\\beta+1)}';desc<-'A binomial count with a beta-distributed success probability, allowing extra-binomial variation.' }
  if(kind=='logarithmic') { L<--log1p(-p); d<-function(x){v<-numeric(length(x));ok<-is.finite(x)&x>=1&x==floor(x);v[ok]<-exp(x[ok]*log(p))/x[ok]/L;v}; u<-function(x)vapply(x,function(t){if(t<1)return(1);if(t==Inf)return(0); k<-floor(t);if(p^(k+1)==0)return(0);max(0,min(1,integrate(function(z)z^k/(1-z),0,p,rel.tol=1e-9)$value/L))},numeric(1)); f<-function(x)1-u(x); q<-function(prob)vapply(prob,function(t){if(t<=0)return(1);if(t>=1)return(Inf);lo<-0;hi<-1;while(f(hi)<t)hi<-hi*2;while(hi-lo>1){mid<-floor((hi+lo)/2);if(f(mid)>=t)hi<-mid else lo<-mid};hi},numeric(1)); rr<-function(B){out<-numeric(B);i<-0L;while(i<B){k<-min(100000L,max(100L,4L*(B-i)));y<-rgeom(k,1-p)+1;y<-y[runif(k)<=1/y];j<-min(length(y),B-i);if(j>0){out[i+seq_len(j)]<-y[seq_len(j)];i<-i+j}};out};mu<-p/((1-p)*L);z<-base(d,f,u,q,rr,mu,p/((1-p)^2*L)-mu^2,1);label<-'Logarithmic';formula<-'p_X(x)=p^x/(xL),\\quad L=-\\log(1-p)';support<-'x=1,2,\\ldots';mf<-'p/((1-p)L)';vf<-'p/((1-p)^2L)-(\\mathbb E[X])^2';desc<-'Positive integer counts with probabilities proportional to p raised to x divided by x.' }
  if(kind=='custom') { z<-finite(pars$values,pars$weights);label<-'Custom Discrete';formula<-'p_X(x_i)=p_i,\\quad\\sum_i p_i=1';support<-'x\\in\\{x_1,\\ldots,x_k\\}';mf<-'\\sum_i x_i p_i';vf<-'\\sum_i(x_i-\\mu)^2p_i';desc<-'A user-defined finite probability mass function, including noninteger outcomes.' }
  z$name<-paste(label,'Distribution');z$parameters<-if(kind=='custom')paste(length(pars$values),'user-defined outcomes') else paste(paste(names(pars),unlist(pars),sep=' = '),collapse=', ')
  z$discrete<-TRUE;z$kind<-kind;z$pars<-pars;z$notation<-paste0('X\\sim\\text{',label,'}');z$support<-support;z$pdf_formula<-formula;z$mean_formula<-paste0('\\mathbb E[X]=',mf);z$variance_formula<-paste0('\\operatorname{Var}(X)=',vf);z$description<-desc;z$parameter_notes<-z$parameters;z$application<-'Use count or finite-outcome models where the stated assumptions are appropriate.';z$mode<-as.character(z$mode);z
}

ui <- fluidPage(
  
  title = "Probability Distribution & Statistical Inference Laboratory",
  
  withMathJax(),
  tags$head(tags$style(HTML("#outer_detail_tabs.nav-pills {position:static;display:flex;flex-wrap:wrap;gap:5px;margin-top:18px;} #outer_detail_tabs.nav-pills > li {float:none;} #outer_detail_tabs.nav-pills > li > a {white-space:normal;}"))),
  tags$head(tags$style(HTML(".reproduction-panel {margin:22px 0;padding:16px;border:1px solid #DCE3EB;border-radius:6px;background:#F8FAFC;} .reproduction-panel summary {cursor:pointer;color:#142D4E;font-weight:700;} .reproduction-panel pre {margin:15px 0;background:#142D4E;color:#E7EFF8;max-height:480px;overflow:auto;white-space:pre;font-size:12px;padding:16px;} .reproduction-panel p {margin-top:12px;} .reproduction-panel .btn {margin:4px 8px 4px 0;}"))),
  
  tags$head(
    
    tags$style(HTML("

      :root {
        --navy: #142D4E;
        --blue: #286C91;
        --teal: #087F75;
        --gold: #B58A45;
        --slate: #64748B;
        --border: #DCE3EB;
        --paper: #FFFFFF;
        --background: #F3F5F8;
      }

      body {
        background: var(--background);
        color: #243447;
        font-family: Arial, sans-serif;
        font-size: 14px;
        line-height: 1.7;
      }

      .container-fluid {
        max-width: 1650px;
        padding: 24px;
      }

      /* Academic masthead */

      .academic-header {
        background: var(--navy);
        color: white;
        border-bottom: 4px solid var(--gold);
        padding: 26px 30px;
        margin-bottom: 24px;
      }

      .academic-header h1 {
        font-family: Georgia, serif;
        font-size: 32px;
        font-weight: 700;
        margin: 8px 0 12px;
        line-height: 1.25;
        color: white;
      }

      .research-label {
        color: #D7B778;
        font-size: 10px;
        font-weight: 700;
        letter-spacing: 1.8px;
      }

      .subtitle {
        font-size: 14px;
        color: #D8E2ED;
      }

      .author {
        font-size: 13px;
        margin-top: 16px;
        color: white;
      }

      .author-fields {
        font-size: 11px;
        color: #D8E2ED;
      }

      /* Sidebar */

      .well {
        background: white;
        border: 1px solid var(--border);
        border-radius: 7px;
        box-shadow: none;
        padding: 20px;
      }

      h2, h3, h4, h5 {
        font-family: Georgia, serif;
        color: var(--navy);
        font-weight: 700;
      }

      .section-label {
        color: var(--teal);
        text-transform: uppercase;
        letter-spacing: 1.3px;
        font-size: 10px;
        font-weight: 700;
        margin-bottom: 7px;
      }

      .panel-box {
        background: white;
        border: 1px solid var(--border);
        border-radius: 7px;
        padding: 20px;
        margin-bottom: 20px;
      }

      .form-control {
        border-radius: 5px;
        border-color: #CBD5E1;
      }

      .selectize-input {
        border-radius: 5px;
      }

      hr {
        border-color: #E5EAF0;
      }

      input[type='number'] {
        width: 100%; height: 42px; background: #F8FAFC;
        border: 1px solid #CBD5E1; border-left: 3px solid #286C91;
        border-radius: 5px; color: #142D4E; font-weight: 600;
        font-variant-numeric: tabular-nums;
      }
      input[type='number']:focus {
        background: white; border-color: #286C91;
        box-shadow: 0 0 0 3px rgba(40,108,145,0.10);
      }

      /* Statistical summaries */

      .metric {
        background: white;
        border: 1px solid var(--border);
        border-top: 3px solid var(--blue);
        padding: 16px;
        margin-bottom: 18px;
        min-height: 125px;
        border-radius: 5px;
      }

      .metric-label {
        color: var(--slate);
        font-weight: 700;
        font-size: 10px;
        letter-spacing: 0.7px;
        text-transform: uppercase;
      }

      .metric-value {
        color: var(--navy);
        font-family: Georgia, serif;
        font-weight: 700;
        font-size: 27px;
        margin: 9px 0;
        font-variant-numeric: tabular-nums;
        overflow-wrap: anywhere;
      }

      .metric-formula {
        color: var(--slate);
        font-size: 11px;
      }

      /* Probability results */

      .result-box {
        background: #EDF5F5;
        border-left: 3px solid var(--teal);
        padding: 16px;
        margin-top: 14px;
        border-radius: 3px;
      }

      .result-value {
        color: var(--teal);
        font-size: 27px;
        font-weight: 700;
        font-variant-numeric: tabular-nums;
        overflow-wrap: anywhere;
      }

      .worked-solution {font-size:12px; line-height:1.6; overflow-wrap:anywhere;}
      .worked-solution h5 {margin-top:8px;}
      .work-line {background:#FFFFFF; padding:7px; border-radius:3px; font-variant-numeric:tabular-nums;}

      /* Academic navigation */

      .nav-tabs {
        display: grid;
        grid-template-columns: repeat(4, minmax(0, 1fr));
        gap: 5px;
        padding: 5px;
        background: #EDF1F5;
        border: 1px solid #E2E8F0;
        border-radius: 7px;
        margin-bottom: 20px;
      }

      .nav-tabs:before,
      .nav-tabs:after {
        display: none;
      }

      .nav-tabs > li {
        float: none;
        margin: 0;
        min-width: 0;
      }

      .nav-tabs > li > a {
        margin: 0;
        padding: 13px 8px;
        text-align: center;
        color: #52647B;
        background: transparent;
        border: 1px solid transparent;
        border-radius: 5px;
        font-size: 12px;
        font-weight: 600;
        line-height: 1.4;
        white-space: normal;
      }

      .nav-tabs > li > a:hover {
        background: #FFFFFF;
        color: var(--navy);
      }

      .nav-tabs > li.active > a,
      .nav-tabs > li.active > a:hover,
      .nav-tabs > li.active > a:focus {
        background: var(--navy);
        color: white;
        border: 1px solid var(--navy);
        border-radius: 5px;
      }

      .tab-content {
        padding-top: 5px;
      }


      #mainNav.nav-tabs {display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:6px;padding:7px;background:#EAF0F5;border:1px solid #DCE3EB;border-radius:10px;}
      #mainNav.nav-tabs > li > a {padding:15px 8px;font-size:14px;}
      .sub-nav-wrapper .nav-pills {display:flex;flex-wrap:wrap;gap:7px;border-bottom:1px solid #DCE3EB;padding:0 0 13px;margin:0 0 22px;}
      .sub-nav-wrapper .nav-pills > li {float:none;margin:0;}
      .sub-nav-wrapper .nav-pills > li > a {background:#F0F4F8;color:#425B76;border-radius:6px;padding:10px 14px;font-size:13px;font-weight:600;}
      .sub-nav-wrapper .nav-pills > li.active > a,.sub-nav-wrapper .nav-pills > li.active > a:hover,.sub-nav-wrapper .nav-pills > li.active > a:focus {background:#087F75;color:white;}
      #codeTabs.nav-pills > li.active > a {background:#286C91;}
      @media(max-width:768px){#mainNav.nav-tabs{grid-template-columns:repeat(2,minmax(0,1fr));}.sub-nav-wrapper .nav-pills > li{flex:1 1 40%;text-align:center;}}


 .model-config {padding:20px 24px; margin-bottom:18px;}
 .model-config h4 {font-size:18px;margin:4px 0 12px;}
 .model-config .shiny-input-container {width:100%;max-width:none;}
 .model-parameters .parameter-grid {display:flex; flex-wrap:wrap; gap:10px 14px; align-items:flex-start;}
 .model-parameters .parameter-grid > .shiny-input-container {flex:1 1 180px; min-width:0; width:auto;}
 .model-parameters .help-block {font-size:12px;margin-bottom:10px;}
 .control-grid {display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:16px;align-items:start;}
 .control-grid .shiny-input-container {width:100%;}
 .graph-settings {border:1px solid #DCE3EB;border-radius:6px;padding:12px 16px;margin:12px 0;background:#F8FAFC;}
 .graph-settings summary {cursor:pointer;font-weight:600;color:#142D4E;}
 .graph-settings .control-grid {margin-top:14px;}
 .worked-solution {font-size:15px;line-height:1.8;max-width:100%;}
 .worked-solution h5 {font-size:19px;}
 .work-line {padding:12px 16px;}
 .result-box {padding:22px;}
 @media(max-width:768px){.model-config{padding:14px;}.control-grid{grid-template-columns:1fr;}}

      /* Figures */

      .figure-label {
        color: var(--teal);
        font-size: 10px;
        font-weight: 700;
        letter-spacing: 1.3px;
        text-transform: uppercase;
        margin-top: 10px;
      }

      .figure-note {
        color: var(--slate);
        font-size: 11px;
        border-left: 2px solid #C5D2DF;
        padding: 10px 13px;
        line-height: 1.7;
      }

      .interpretation {
        background: #F6F8FB;
        border: 1px solid #E2E8F0;
        border-left: 3px solid var(--blue);
        padding: 18px;
        margin-top: 20px;
        border-radius: 4px;
      }

      .interpretation h4 {
        margin-top: 0;
      }

      /* Mathematical foundations */

      .math-document {
        max-width: 1100px;
        line-height: 1.85;
      }

      .math-heading {
        border-bottom: 1px solid #DCE3EB;
        padding-bottom: 18px;
        margin-bottom: 24px;
      }

      .math-heading h2 {
        margin-top: 8px;
        margin-bottom: 10px;
        font-size: 29px;
      }

      .math-section {
        margin-bottom: 25px;
        border-bottom: 1px solid #E8EDF2;
        padding-bottom: 20px;
      }

      .math-section h4 {
        font-size: 18px;
        margin-bottom: 12px;
      }

      .equation-box {
        background: #F6F8FB;
        border: 1px solid #E2E8F0;
        border-radius: 5px;
        padding: 12px 20px;
        margin: 12px 0;
        text-align: center;
        font-size: 17px;
        overflow-x: auto;
      }

      .property-card {
        border: 1px solid #DCE3EB;
        border-top: 3px solid var(--blue);
        border-radius: 5px;
        padding: 15px;
        margin-bottom: 15px;
        min-height: 150px;
      }

      .property-card h5 {
        margin-top: 0;
      }

      .property-value {
        color: var(--teal);
        font-family: Georgia, serif;
        font-size: 23px;
        font-weight: 700;
        text-align: center;
      }

      /* Data tables */

      .table {
        font-size: 12px;
        font-variant-numeric: tabular-nums;
      }

      .table thead {
        background: var(--navy);
        color: white;
      }

      .table thead th {
        padding: 12px;
        white-space: nowrap;
      }

      .table tbody td {
        padding: 10px;
      }

      .table-striped > tbody > tr:nth-of-type(odd) {
        background: #F2F5F9;
      }

      /* Buttons */

      .btn-default {
        background: var(--navy);
        border-color: var(--navy);
        color: white;
        font-weight: 600;
        border-radius: 5px;
      }

      .btn-default:hover {
        background: var(--blue);
        border-color: var(--blue);
        color: white;
      }

      .download-link {
        display: block;
        width: 100%;
        margin-bottom: 8px;
      }

      /* Footer */

      .footer {
        border-top: 1px solid #CBD5E1;
        padding: 22px 0;
        margin-top: 20px;
        font-size: 11px;
        color: var(--slate);
      }

      @media (max-width: 768px) {

        .container-fluid {
          padding: 12px;
        }

        .academic-header {
          padding: 20px;
        }

        .academic-header h1 {
          font-size: 24px;
        }

        .nav-tabs {
          grid-template-columns: repeat(2, minmax(0, 1fr));
        }

        .nav-tabs > li > a {
          font-size: 11px;
        }

        .panel-box {
          padding: 12px;
        }

        .metric {
          min-height: 100px;
        }

        .metric-value {
          font-size: 23px;
        }

        .equation-box {
          font-size: 14px;
        }

      }

    "))
    
  ),
  
  
  tags$head(tags$style(HTML("
/* Compact research workspace */
body {background:#f4f6fa;font-family:system-ui,-apple-system,BlinkMacSystemFont,Arial,sans-serif;font-size:14px;line-height:1.55;}
.container-fluid {max-width:1440px;padding:18px 24px;}
.academic-header {padding:17px 22px;margin-bottom:14px;border-bottom-width:3px;border-radius:10px;}
.academic-header h1 {font-family:inherit;font-size:25px;margin:4px 0 5px;letter-spacing:-.5px;}
.academic-header .subtitle {font-size:12px;}
.academic-header .author {margin-top:8px;font-size:12px;}
.academic-header .author-fields {display:none;}
.research-label {font-size:10px;}
h2,h3,h4,h5 {font-family:inherit;letter-spacing:-.25px;}
.panel-box {padding:18px;border-radius:10px;box-shadow:0 2px 8px rgba(20,45,78,.035);margin-bottom:14px;}
.model-config {padding:12px 18px;margin-bottom:12px;}
.model-config .section-label {margin-bottom:6px;}
.model-config .form-group {margin-bottom:0;}
.model-config .shiny-input-container {margin-bottom:0;}
.model-config input[type=number] {height:36px;}
.model-config .selectize-input {min-height:36px;}
.model-parameters .parameter-grid {gap:8px 14px;}
.model-parameters .parameter-grid > .shiny-input-container {flex:1 1 120px;}
.model-parameters .parameter-grid > .help-block {flex:1 0 100%;margin:0;}
.metric {min-height:0;padding:10px 14px;margin-bottom:12px;border-top-width:2px;border-radius:8px;}
.metric-value {font-family:inherit;font-size:23px;margin:3px 0;}
.metric-label {font-size:10px;}
#mainNav.nav-tabs {background:white;border:0;border-bottom:1px solid #dce3eb;border-radius:0;padding:0;gap:6px;margin-bottom:12px;}
#mainNav.nav-tabs > li > a {font-size:13px;padding:11px 8px;}
#mainNav.nav-tabs > li.active > a {background:#142d4e;}
.sub-nav-wrapper .nav-pills {gap:5px;padding-bottom:10px;margin-bottom:12px;}
.sub-nav-wrapper .nav-pills > li > a {padding:8px 11px;font-size:12px;}
.figure-label {margin-top:3px;}
.chart-tools {display:flex;flex-wrap:wrap;align-items:flex-start;gap:10px;margin:10px 0;}
.chart-tools .graph-settings {margin:0;flex:1 1 220px;padding:8px 12px;}
.chart-tools .figure-note {flex:1 0 100%;padding:5px 10px;}
.chart-tools .btn {padding:8px 12px;}
.interpretation {margin-top:12px;padding:16px;}
.math-document {max-width:960px;margin:auto;}
.worked-solution {max-width:900px;}
@media(max-width:768px){.container-fluid{padding:10px;}.academic-header h1{font-size:20px;}.model-parameters{margin-top:12px;}.metric{min-height:0;}#mainNav.nav-tabs{grid-template-columns:repeat(2,minmax(0,1fr));}}
"))),
  
  tags$head(tags$style(HTML("
/* Version 2.0: two-level sticky research navigation */
.main-nav-wrapper, .main-nav-wrapper .tabbable,
.main-nav-wrapper .tab-content, .main-nav-wrapper .tab-pane,
.sub-nav-wrapper {overflow:visible;}
#mainNav.nav-tabs {
  position:sticky; top:0; z-index:1000;
  box-sizing:border-box; height:52px;
  display:grid; grid-template-columns:repeat(4,minmax(0,1fr));
  gap:5px; padding:5px 0; margin:0 0 8px;
  background:#fff; border-bottom:1px solid #dce3eb;
  box-shadow:0 5px 8px -8px rgba(20,45,78,.4);
}
#mainNav.nav-tabs > li > a {
  height:40px; padding:10px 8px; line-height:18px;
  white-space:nowrap; overflow:hidden; text-overflow:ellipsis;
}
#analysisTabs.nav-pills, #samplingTabs.nav-pills {
  position:sticky; top:52px; z-index:999;
  display:flex; flex-wrap:nowrap; overflow-x:auto; overflow-y:hidden;
  gap:5px; padding:8px 0 10px; margin:0 0 16px;
  background:#fff; border-bottom:1px solid #dce3eb;
  box-shadow:0 5px 8px -8px rgba(20,45,78,.4);
  scrollbar-width:thin;
}
#analysisTabs.nav-pills > li, #samplingTabs.nav-pills > li {
  flex:0 0 auto; margin:0;
}
#analysisTabs.nav-pills > li > a, #samplingTabs.nav-pills > li > a {
  white-space:nowrap; padding:8px 12px;
}
#mainNav a:focus-visible, #analysisTabs a:focus-visible,
#samplingTabs a:focus-visible {outline:2px solid #286c91;outline-offset:-2px;}
.main-nav-wrapper .tab-pane {scroll-margin-top:110px;}
@media(max-width:768px){
  #mainNav.nav-tabs {display:flex;overflow-x:auto;overflow-y:hidden;}
  #mainNav.nav-tabs > li {flex:1 0 auto;}
  #mainNav.nav-tabs > li > a {font-size:12px;padding:10px 12px;}
}
"))),
  tags$head(tags$script(HTML("
(function(){
  var wasScrolled = false;
  $(document).on('show.bs.tab', '#mainNav > li > a, #analysisTabs > li > a, #samplingTabs > li > a', function(){
    var wrapper = document.querySelector('.main-nav-wrapper');
    wasScrolled = !!wrapper && wrapper.getBoundingClientRect().top < -1;
  });
  $(document).on('shown.bs.tab', '#mainNav > li > a, #analysisTabs > li > a, #samplingTabs > li > a', function(){
    if (!wasScrolled) return;
    wasScrolled = false;
    var wrapper = document.querySelector('.main-nav-wrapper');
    if (wrapper) window.scrollTo(0, Math.max(0, window.scrollY + wrapper.getBoundingClientRect().top));
  });
})();
"))),
  
  tags$head(tags$style(HTML("
.mc-workbook {max-width:1100px;margin:18px auto 28px;color:#243447;}
.mc-heading {border-bottom:1px solid #dce3eb;padding:0 0 14px;margin-bottom:18px;}
.mc-heading h3 {margin:5px 0;font-size:23px;}
.mc-heading p {color:#64748b;margin:0;}
.mc-tiles {display:grid;grid-template-columns:repeat(auto-fit,minmax(155px,1fr));gap:12px;margin:12px 0 18px;}
.mc-tile {background:#fff;border:1px solid #dce3eb;border-top:3px solid #286c91;border-radius:7px;padding:13px;min-width:0;}
.mc-label {font-size:11px;text-transform:uppercase;letter-spacing:.5px;color:#64748b;font-weight:700;}
.mc-value {font-size:24px;font-weight:700;color:#142d4e;font-variant-numeric:tabular-nums;overflow-wrap:anywhere;margin:5px 0;}
.mc-detail {font-size:12px;color:#64748b;}
.mc-section {display:flex;gap:16px;border-top:1px solid #dce3eb;padding:20px 0;}
.mc-step {flex:0 0 32px;color:#087f75;font-weight:700;font-size:15px;padding-top:3px;}
.mc-section-content {flex:1;min-width:0;}
.mc-section h4 {margin:0 0 10px;font-size:18px;}
.mc-section .equation-box {font-size:16px;background:#f8fafc;padding:8px 14px;margin:10px 0;}
.mc-answer {font-weight:700;color:#087f75;}
.mc-ci {border-left:3px solid #087f75;padding:10px 16px;background:#f5f8fa;margin:12px 0;}
@media(max-width:600px){.mc-section{gap:8px;}.mc-step{flex-basis:22px;}.mc-value{font-size:19px;}.mc-section .equation-box{font-size:14px;}}
"))),
  
  tags$head(tags$style(HTML("
/* Premium guided workspace */
body {background:#f3f5f8;color:#243447;font-size:14px;line-height:1.6;}
.container-fluid {max-width:1480px;padding:20px 28px;}
.academic-header {background:linear-gradient(115deg,#10243e,#193d57);padding:20px 26px;border-radius:12px;margin-bottom:16px;}
.academic-header h1 {font-size:clamp(20px,2.3vw,30px);letter-spacing:-.6px;}
.academic-header .subtitle {font-size:13px;}
.academic-header .author {font-size:12px;}
.model-config {padding:14px 20px;}
.model-config .section-label {letter-spacing:1px;}
.metric {border-top:1px solid #dce3eb;border-left:3px solid #286c91;padding:12px 16px;}
.metric-value {font-size:25px;}
#mainNav.nav-tabs {grid-template-columns:repeat(5,minmax(0,1fr));height:54px;gap:4px;}
#mainNav.nav-tabs > li > a {font-size:13px;height:42px;padding:11px 8px;}
#analysisTabs.nav-pills,#samplingTabs.nav-pills {top:54px;}
#mainNav.nav-tabs > li.active > a {background:#142d4e;color:white;}
.main-nav-wrapper {padding:20px 24px;}
.journey-hero {padding:22px 0 18px;max-width:850px;}
.journey-hero h2 {font-size:clamp(24px,3vw,36px);margin:6px 0 10px;line-height:1.2;letter-spacing:-.8px;}
.journey-hero p {font-size:15px;color:#53667b;max-width:720px;}
.journey-grid {display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px;margin:12px 0 24px;}
.journey-card {display:flex;flex-direction:column;align-items:flex-start;border:1px solid #dce3eb;background:white;border-radius:10px;padding:20px;min-width:0;}
.journey-card:hover {border-color:#a6bccb;box-shadow:0 4px 14px rgba(20,45,78,.06);}
.journey-number {font-size:11px;color:#087f75;font-weight:700;letter-spacing:1px;}
.journey-card h3 {font-size:19px;margin:10px 0 6px;}
.journey-card p {color:#52647b;margin-bottom:18px;flex:1;}
.journey-card .journey-action {background:#142d4e;color:white;border:0;padding:9px 13px;white-space:normal;text-align:left;}
.journey-note {background:#f5f8fa;border:1px solid #dce3eb;border-radius:8px;padding:16px 20px;margin:14px 0;}
.workspace-intro {padding:12px 0 15px;border-bottom:1px solid #e2e8f0;margin:0 0 18px;}
.workspace-intro h2 {font-size:23px;margin:4px 0 7px;}
.workspace-intro p {color:#52647b;margin:0;max-width:850px;}
.workflow-link {margin:6px 0 14px;}
.workflow-link .btn {background:white;color:#142d4e;border:1px solid #bacbd8;white-space:normal;}
.shiny-output-error-validation {color:#52647b;padding:10px 0;}
.btn:focus-visible, a:focus-visible {outline:2px solid #087f75;outline-offset:3px;}
@media(max-width:768px){.container-fluid{padding:10px;}.journey-grid{grid-template-columns:1fr;}.main-nav-wrapper{padding:12px;}.academic-header{padding:16px;}#mainNav.nav-tabs{display:flex;overflow-x:auto;}.journey-card{padding:16px;}}
"))),
  
  # ==========================================================
  # APPLICATION HEADER
  # ==========================================================
  
  div(
    
    class = "academic-header",
    
    div(
      
      class = "research-label",
      
      "COMPUTATIONAL STATISTICS | RESEARCH LABORATORY 02"
      
    ),
    
    h1("Probability Distribution & Statistical Inference Laboratory"),
    
    div(
      
      class = "subtitle",
      
      paste(
        
        "Interactive probability, inference and simulation"
        
      )
      
    ),
    
    div(
      
      class = "author",
      
      strong("Ebuka Emmanuel Ajaegbu, CIA, ACS")
      
    ),
    
    div(
      
      class = "author-fields",
      
      paste(
        
        "Applied Statistics | Mathematical Statistics",
        
        "| Statistical Inference | Computational Research"
        
      )
      
    )
    
  ),
  
  
  # ==========================================================
  # APPLICATION LAYOUT
  # ==========================================================
  
  conditionalPanel("input.mainNav != 'welcome' && input.mainNav != 'about'",
                   div(class="model-config panel-box", 
                       
                       fluidRow(column(4, div(
                         class = "section-label",
                         "Distribution"
                       ),
                       
                       
                       
                       selectInput(
                         
                         "distribution",
                         
                         NULL,
                         
                         choices = list(
                           
                           "Discrete | Binary and count models" = c("Bernoulli"="bernoulli","Binomial"="binomial","Poisson"="poisson","Geometric"="geometric","Negative Binomial"="negative_binomial","Hypergeometric"="hypergeometric"),
                           "Discrete | Finite and specialised models" = c("Discrete Uniform"="discrete_uniform","Beta-Binomial"="beta_binomial","Logarithmic"="logarithmic","Custom Discrete"="custom"),
                           "Continuous | Foundational distributions" = c(
                             
                             "Normal Distribution" = "normal",
                             
                             "Standard Normal Distribution" = "standard_normal",
                             
                             "Continuous Uniform Distribution" = "uniform"
                             
                           ),
                           
                           "Continuous | Statistical inference" = c(
                             
                             "Student's t Distribution" = "student_t",
                             
                             "Chi-Squared Distribution" = "chisquare",
                             
                             "F Distribution" = "f_distribution"
                             
                           ),
                           
                           "Continuous | Positive and bounded" = c(
                             
                             "Exponential Distribution" = "exponential",
                             
                             "Gamma Distribution" = "gamma",
                             
                             "Beta Distribution" = "beta",
                             
                             "Weibull Distribution" = "weibull",
                             
                             "Lognormal Distribution" = "lognormal",
                             
                             "Rayleigh Distribution" = "rayleigh"
                             
                           ),
                           
                           "Continuous | Location, scale and heavy tails" = c(
                             
                             "Cauchy Distribution" = "cauchy",
                             
                             "Logistic Distribution" = "logistic",
                             
                             "Laplace Distribution" = "laplace",
                             
                             "Pareto Distribution" = "pareto",
                             
                             "Triangular Distribution" = "triangular"
                             
                           )
                           
                         ),
                         
                         selected = "normal"
                         
                       )), column(8, div(class="model-parameters", div(
                         class = "section-label",
                         "Parameters"
                       ),
                       
                       
                       
                       
                       
                       model_parameter_panel("input.distribution == 'bernoulli'", numericInput("d_bernoulli_p", "Success probability (p)", 0.12, step="any")),
                       model_parameter_panel("input.distribution == 'binomial'", numericInput("d_binomial_n", "Trials per outcome", 20, step="any"), numericInput("d_binomial_p", "Success probability (p)", 0.12, step="any")),
                       model_parameter_panel("input.distribution == 'poisson'", numericInput("d_poisson_lambda", "Rate (lambda)", 4, step="any")),
                       model_parameter_panel("input.distribution == 'geometric'", numericInput("d_geometric_p", "Success probability (p)", 0.3, step="any")),
                       model_parameter_panel("input.distribution == 'negative_binomial'", numericInput("d_negative_binomial_r", "Required successes (r)", 5, step="any"), numericInput("d_negative_binomial_p", "Success probability (p)", 0.3, step="any")),
                       model_parameter_panel("input.distribution == 'hypergeometric'", numericInput("d_hypergeometric_N", "Population size (N)", 100, step="any"), numericInput("d_hypergeometric_K", "Population successes (K)", 20, step="any"), numericInput("d_hypergeometric_n", "Draws per outcome", 10, step="any")),
                       model_parameter_panel("input.distribution == 'discrete_uniform'", numericInput("d_discrete_uniform_a", "Lower integer", 1, step="any"), numericInput("d_discrete_uniform_b", "Upper integer", 6, step="any")),
                       model_parameter_panel("input.distribution == 'beta_binomial'", numericInput("d_beta_binomial_n", "Trials per outcome", 20, step="any"), numericInput("d_beta_binomial_alpha", "Shape alpha", 2, step="any"), numericInput("d_beta_binomial_beta", "Shape beta", 5, step="any")),
                       model_parameter_panel("input.distribution == 'logarithmic'", numericInput("d_logarithmic_p", "Probability parameter (p)", 0.6, step="any")),
                       model_parameter_panel("input.distribution == 'custom'", textInput("d_values","Outcomes (comma separated)","0,1,2,3"),textInput("d_weights","Probabilities (sum to 1)","0.1,0.2,0.3,0.4")),
                       # NORMAL ----------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'normal'",
                         
                         numericInput(
                           "normal_mu",
                           "Mean (mu)",
                           value = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "normal_sd",
                           "Standard deviation (sigma)",
                           value = 1,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # STANDARD NORMAL -------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'standard_normal'",
                         
                         helpText(
                           "The standard normal distribution has mean zero and variance one."
                         )
                         
                       ),
                       
                       
                       # STUDENT T -------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'student_t'",
                         
                         numericInput(
                           "t_df",
                           "Degrees of freedom (nu)",
                           value = 5,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # CHI-SQUARED -----------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'chisquare'",
                         
                         numericInput(
                           "chi_df",
                           "Degrees of freedom (nu)",
                           value = 5,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # F DISTRIBUTION --------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'f_distribution'",
                         
                         numericInput(
                           "f_df1",
                           "Numerator degrees of freedom",
                           value = 5,
                           min = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "f_df2",
                           "Denominator degrees of freedom",
                           value = 10,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # UNIFORM ---------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'uniform'",
                         
                         numericInput(
                           "uniform_a",
                           "Lower endpoint (a)",
                           value = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "uniform_b",
                           "Upper endpoint (b)",
                           value = 10,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # EXPONENTIAL -----------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'exponential'",
                         
                         numericInput(
                           "exponential_rate",
                           "Rate (lambda)",
                           value = 1,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # GAMMA -----------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'gamma'",
                         
                         numericInput(
                           "gamma_shape",
                           "Shape (alpha)",
                           value = 3,
                           min = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "gamma_rate",
                           "Rate (beta)",
                           value = 1,
                           min = 0,
                           step = "any"
                         ),
                         
                         helpText(
                           "The Gamma distribution uses the shape-rate parameterisation."
                         )
                         
                       ),
                       
                       
                       # BETA ------------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'beta'",
                         
                         numericInput(
                           "beta_alpha",
                           "Shape (alpha)",
                           value = 2,
                           min = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "beta_beta",
                           "Shape (beta)",
                           value = 5,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # WEIBULL ---------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'weibull'",
                         
                         numericInput(
                           "weibull_shape",
                           "Shape (k)",
                           value = 2,
                           min = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "weibull_scale",
                           "Scale (lambda)",
                           value = 3,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # LOGNORMAL -------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'lognormal'",
                         
                         numericInput(
                           "lognormal_mu",
                           "Log-scale mean (mu)",
                           value = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "lognormal_sd",
                           "Log-scale standard deviation",
                           value = 0.5,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # CAUCHY ----------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'cauchy'",
                         
                         numericInput(
                           "cauchy_location",
                           "Location (x0)",
                           value = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "cauchy_scale",
                           "Scale (gamma)",
                           value = 1,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # LOGISTIC --------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'logistic'",
                         
                         numericInput(
                           "logistic_location",
                           "Location (mu)",
                           value = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "logistic_scale",
                           "Scale (s)",
                           value = 1,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # LAPLACE ---------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'laplace'",
                         
                         numericInput(
                           "laplace_location",
                           "Location (mu)",
                           value = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "laplace_scale",
                           "Scale (b)",
                           value = 1,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # RAYLEIGH --------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'rayleigh'",
                         
                         numericInput(
                           "rayleigh_sigma",
                           "Scale (sigma)",
                           value = 2,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # PARETO ----------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'pareto'",
                         
                         numericInput(
                           "pareto_xm",
                           "Minimum value (xm)",
                           value = 1,
                           min = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "pareto_alpha",
                           "Shape (alpha)",
                           value = 3,
                           min = 0,
                           step = "any"
                         )
                         
                       ),
                       
                       
                       # TRIANGULAR ------------------------------------------
                       
                       model_parameter_panel(
                         
                         "input.distribution == 'triangular'",
                         
                         numericInput(
                           "triangular_a",
                           "Minimum (a)",
                           value = 0,
                           step = "any"
                         ),
                         
                         numericInput(
                           "triangular_b",
                           "Maximum (b)",
                           value = 10,
                           step = "any"
                         ),
                         
                         numericInput(
                           "triangular_c",
                           "Mode (c)",
                           value = 5,
                           step = "any"
                         )
                         
                       ))))),
                   fluidRow(
                     
                     column(
                       
                       3,
                       
                       metric_card(
                         
                         "Expected Value",
                         
                         "meanValue",
                         
                         "E[X]"
                         
                       )
                       
                     ),
                     
                     column(
                       
                       3,
                       
                       metric_card(
                         
                         "Variance",
                         
                         "varianceValue",
                         
                         "Var(X)"
                         
                       )
                       
                     ),
                     
                     column(
                       
                       3,
                       
                       metric_card(
                         
                         "Standard Deviation",
                         
                         "sdValue",
                         
                         "SD(X)"
                         
                       )
                       
                     ),
                     
                     column(
                       
                       3,
                       
                       metric_card(
                         
                         "Mode",
                         
                         "modeValue",
                         
                         "Most likely outcome / density peak"
                         
                       )
                       
                     )
                     
                   )),
  
  
  # ======================================================
  # ANALYTICAL NAVIGATION
  #
  # Mathematical Foundations appears first.
  # Probability Density is selected by default.
  # ======================================================
  
  div(
    
    class = "panel-box main-nav-wrapper",
    
    tabsetPanel(id = "mainNav", selected = "welcome",
                tabPanel("Start Here", value="welcome",
                         div(class="journey-hero",div(class="section-label","YOUR LEARNING JOURNEY"),
                             h2("Explore probability. Understand inference."),
                             p("Choose a task to begin. This laboratory connects mathematical probability with numerical calculations, random sampling and reproducible simulation. No programming is required.")),
                         div(class="journey-grid",
                             journey_card("DISCRETE / COUNTS","Discrete distributions","Countable outcomes: Bernoulli, Binomial, Poisson and seven other models.","go_discrete","Open discrete laboratory"),
                             journey_card("CONTINUOUS / MEASUREMENTS","Continuous distributions","Measured outcomes: Normal, Gamma, Beta and fourteen other models.","go_continuous","Open continuous laboratory")),
                         div(class="journey-grid",
                             journey_card("01 / LEARN","Understand a distribution","Start with definitions, parameters, density functions, moments and mathematical derivations.","go_foundations","Explore mathematical foundations"),
                             journey_card("02 / EXPLORE","Visualise and calculate","Choose a population model, see its density and calculate interval or tail probabilities with worked solutions.","go_density","Explore a distribution"),
                             journey_card("03 / EXPERIMENT","Generate a random sample","Draw observations from your model, examine sample statistics and compare empirical and theoretical distributions.","go_sample","Generate a sample"),
                             journey_card("04 / INVESTIGATE","Study statistical inference","Repeat sampling to investigate estimator variability, then use Monte Carlo to estimate probabilities and study precision.","go_sampling","Explore sampling distributions")),
                         div(class="journey-note",h4("Already familiar with probability?"),
                             p("Jump directly to a calculator or simulation. The model configuration is shared across the analytical workspaces. Simulation outputs retain the settings from the last completed run."),
                             div(class="workflow-link",actionButton("go_probability","Calculate a probability")," ",actionButton("go_mc","Run a Monte Carlo experiment"))),
                         div(class="journey-note",h4("Reproduce your work"),p("Use the R Code tabs to copy or download standalone scripts. Data and figure exports are available in their corresponding workspaces."))),
                
                tabPanel("Foundations", value = "foundations_group",
                         div(class = "math-document", workspace_intro("01 / Learn", "Mathematical foundations", "Understand the selected model before exploring its probability and sampling behaviour."), uiOutput("methodology"))),
                tabPanel("Distribution Analysis", value = "analysis_group",
                         div(class = "sub-nav-wrapper", tabsetPanel(id = "analysisTabs", type = "pills", selected = "density",
                                                                    tabPanel(
                                                                      
                                                                      title = "PMF / PDF",
                                                                      
                                                                      value = "density",
                                                                      workspace_intro("02 / Explore", "Explore your population model", "Select a distribution and adjust its parameters above. To change the shaded event, open Probability Calculator."),
                                                                      div(class="workflow-link",actionButton("density_to_probability","Calculate a probability")),
                                                                      div(
                                                                        
                                                                        class = "figure-label",
                                                                        
                                                                        "Figure 01 / Probability mass or density"
                                                                        
                                                                      ),
                                                                      
                                                                      plotOutput(
                                                                        
                                                                        "densityPlot",
                                                                        
                                                                        height = "460px"
                                                                        
                                                                      ),
                                                                      
                                                                      div(class="chart-tools", tags$details(class="graph-settings", tags$summary("Graph settings"),
                                                                                                            div(class="control-grid", checkboxInput(
                                                                                                              
                                                                                                              "showMean",
                                                                                                              
                                                                                                              "Display theoretical mean",
                                                                                                              
                                                                                                              value = TRUE
                                                                                                              
                                                                                                            ),
                                                                                                            
                                                                                                            checkboxInput(
                                                                                                              
                                                                                                              "showMedian",
                                                                                                              
                                                                                                              "Display median",
                                                                                                              
                                                                                                              value = FALSE
                                                                                                              
                                                                                                            ),
                                                                                                            
                                                                                                            checkboxInput(
                                                                                                              
                                                                                                              "showBounds",
                                                                                                              
                                                                                                              "Display event boundaries",
                                                                                                              
                                                                                                              value = TRUE
                                                                                                              
                                                                                                            ),
                                                                                                            
                                                                                                            sliderInput(
                                                                                                              
                                                                                                              "plot_coverage",
                                                                                                              
                                                                                                              "Central probability coverage",
                                                                                                              
                                                                                                              min = 0.90,
                                                                                                              
                                                                                                              max = 0.999,
                                                                                                              
                                                                                                              value = 0.99,
                                                                                                              
                                                                                                              step = 0.001
                                                                                                              
                                                                                                            ),
                                                                                                            
                                                                                                            helpText(
                                                                                                              
                                                                                                              paste(
                                                                                                                
                                                                                                                "The graph displays a central probability window.",
                                                                                                                
                                                                                                                "Calculations use the full distribution."
                                                                                                                
                                                                                                              )
                                                                                                              
                                                                                                            ))),
                                                                          downloadButton("downloadFigure", "Export Distribution Figure (PDF)"),
                                                                          div(class="figure-note", "Change the shaded event in Distribution Analysis > Probability Calculator. Graph coverage also applies to the CDF, data and new Monte Carlo runs.")),
                                                                      div(
                                                                        
                                                                        class = "figure-note",
                                                                        
                                                                        paste(
                                                                          
                                                                          "Shaded areas or highlighted bars represent the selected event.",
                                                                          
                                                                          "Continuous density height is not a point probability; discrete mass is.",
                                                                          
                                                                          "Dashed reference lines identify selected distributional properties."
                                                                          
                                                                        )
                                                                        
                                                                      ),
                                                                      
                                                                      div(
                                                                        
                                                                        class = "interpretation",
                                                                        
                                                                        h4("Statistical Interpretation"),
                                                                        
                                                                        uiOutput("interpretation")
                                                                        
                                                                      )
                                                                      
                                                                    ),
                                                                    tabPanel(
                                                                      
                                                                      title = "Cumulative Distribution",
                                                                      
                                                                      value = "cdf",
                                                                      
                                                                      div(
                                                                        
                                                                        class = "figure-label",
                                                                        
                                                                        "Figure 02 / Cumulative probability"
                                                                        
                                                                      ),
                                                                      
                                                                      plotOutput(
                                                                        
                                                                        "cdfPlot",
                                                                        
                                                                        height = "460px"
                                                                        
                                                                      ),
                                                                      
                                                                      div(
                                                                        
                                                                        class = "interpretation",
                                                                        
                                                                        h4("Cumulative Probability Analysis"),
                                                                        
                                                                        uiOutput("cdfInterpretation")
                                                                        
                                                                      )
                                                                      
                                                                    ),
                                                                    tabPanel("Probability Calculator", value="probability_calculator",
                                                                             workspace_intro("02 / Calculate", "Find the probability of an event", "Choose an event, enter its boundary values, and follow the mathematical solution below. These settings also define the event for Monte Carlo simulation."),
                                                                             div(
                                                                               class = "section-label",
                                                                               "03 / Probability query"
                                                                             ),
                                                                             
                                                                             h4("Probability Calculator"),
                                                                             actionButton("resetBounds", "Use model quantiles"),
                                                                             helpText("Reset the bounds to the central 68.27% of the current model when needed."),
                                                                             
                                                                             div(class="control-grid", selectInput(
                                                                               
                                                                               "event",
                                                                               
                                                                               "Probability event",
                                                                               
                                                                               choices = c(
                                                                                 
                                                                                 "Between two values" = "between",
                                                                                 
                                                                                 "Less than or equal to x" = "lower",
                                                                                 
                                                                                 "Greater than x" = "upper",
                                                                                 
                                                                                 "Outside an interval" = "outside",
                                                                                 
                                                                                 "Exactly x" = "exact"
                                                                                 
                                                                               ),
                                                                               
                                                                               selected = "between"
                                                                               
                                                                             ),
                                                                             
                                                                             numericInput(
                                                                               
                                                                               "bound_a",
                                                                               
                                                                               "Value / lower bound (a)",
                                                                               
                                                                               value = -1,
                                                                               
                                                                               step = "any"
                                                                               
                                                                             ),
                                                                             
                                                                             conditionalPanel(
                                                                               
                                                                               "input.event == 'between' || input.event == 'outside'",
                                                                               
                                                                               numericInput(
                                                                                 
                                                                                 "bound_b",
                                                                                 
                                                                                 "Upper bound (b)",
                                                                                 
                                                                                 value = 1,
                                                                                 
                                                                                 step = "any"
                                                                                 
                                                                               )
                                                                               
                                                                             )),
                                                                             div(
                                                                               
                                                                               class = "result-box",
                                                                               
                                                                               div(
                                                                                 class = "section-label",
                                                                                 "Calculated probability"
                                                                               ),
                                                                               
                                                                               uiOutput("probabilityWorking"),
                                                                               tags$hr(),
                                                                               div(class = "section-label", "Final result"),
                                                                               textOutput("eventNotation"),
                                                                               
                                                                               div(
                                                                                 
                                                                                 class = "result-value",
                                                                                 
                                                                                 textOutput("eventProbability")
                                                                                 
                                                                               )
                                                                               
                                                                             )),
                                                                    tabPanel("Quantile Calculator", value="quantile_calculator",
                                                                             workspace_intro("02 / Calculate", "Find a value from a probability", "Choose a cumulative probability to find its corresponding quantile under the selected model."),
                                                                             div(
                                                                               class = "section-label",
                                                                               "04 / Inverse probability"
                                                                             ),
                                                                             
                                                                             h4("Quantile Calculator"),
                                                                             
                                                                             sliderInput(
                                                                               
                                                                               "quantile_p",
                                                                               
                                                                               "Cumulative probability",
                                                                               
                                                                               min = 0.001,
                                                                               
                                                                               max = 0.999,
                                                                               
                                                                               value = 0.975,
                                                                               
                                                                               step = 0.001
                                                                               
                                                                             ),
                                                                             
                                                                             div(
                                                                               
                                                                               class = "result-box",
                                                                               
                                                                               textOutput("quantileNotation"),
                                                                               
                                                                               div(
                                                                                 
                                                                                 class = "result-value",
                                                                                 
                                                                                 textOutput("quantileResult")
                                                                                 
                                                                               )
                                                                               
                                                                             )),
                                                                    tabPanel(
                                                                      
                                                                      title = "Probability Data",
                                                                      
                                                                      value = "data",
                                                                      
                                                                      div(
                                                                        
                                                                        class = "figure-label",
                                                                        
                                                                        "Numerical distribution results"
                                                                        
                                                                      ),
                                                                      
                                                                      h3("Probability Mass, Density and Cumulative Data"),
                                                                      downloadButton("downloadData", "Download Distribution Data"),
                                                                      
                                                                      div(
                                                                        
                                                                        class = "figure-note",
                                                                        
                                                                        textOutput("validation")
                                                                        
                                                                      ),
                                                                      
                                                                      br(),
                                                                      
                                                                      div(
                                                                        
                                                                        style = paste(
                                                                          
                                                                          "max-height:600px;",
                                                                          
                                                                          "overflow-y:auto;",
                                                                          
                                                                          "overflow-x:auto;"
                                                                          
                                                                        ),
                                                                        
                                                                        tableOutput("probabilityTable")
                                                                        
                                                                      ),
                                                                      
                                                                      hr(),
                                                                      
                                                                      h3("Selected Distribution Quantiles"),
                                                                      
                                                                      tableOutput("quantileTable"),
                                                                      
                                                                      div(
                                                                        
                                                                        class = "figure-note",
                                                                        
                                                                        paste(
                                                                          
                                                                          "Continuous density values are not point probabilities; discrete masses are.",
                                                                          
                                                                          "The probability of any individual point",
                                                                          
                                                                          "is zero under an absolutely continuous distribution."
                                                                          
                                                                        )
                                                                        
                                                                      )
                                                                      
                                                                    ),
                                                                    tabPanel("R Code", value="distribution_code", reproduction_panel("probability", "Reproduce the current probability calculation, quantile and distribution curves."))
                         ))),
                tabPanel("Sampling & Simulation", value = "sampling_group",
                         div(class = "sub-nav-wrapper", tabsetPanel(id = "samplingTabs", type = "pills", selected = "sample_analysis",
                                                                    tabPanel(
                                                                      title = "Sample Analysis", value = "sample_analysis",
                                                                      div(class = "figure-label", "Experiment 01 / Individual random sample"),
                                                                      h3("Generate and analyse a random sample"),
                                                                      p("Draw independent observations from the selected population model. Compare the empirical sample distribution with the theoretical population distribution."),
                                                                      fluidRow(
                                                                        column(4, numericInput("sample_n", "Sample size (n)", 30, min = 2, step = 1)),
                                                                        column(4, numericInput("sample_seed", "Random seed", 2026, min = 1, step = 1)),
                                                                        column(4, br(), actionButton("generate_sample", "Generate Sample"))
                                                                      ),
                                                                      div(class = "figure-note", textOutput("sample_status")),
                                                                      tableOutput("sample_summary"),
                                                                      plotOutput("sample_histogram", height = "420px"),
                                                                      plotOutput("sample_ecdf", height = "380px"),
                                                                      div(class = "interpretation", h4("Sample interpretation"), textOutput("sample_interpretation")),
                                                                      h4("Generated observations"),
                                                                      div(style = "max-height:420px;overflow:auto;", tableOutput("sample_preview")),
                                                                      p("The table previews up to 200 observations. The CSV contains the complete sample."),
                                                                      downloadButton("sample_csv", "Download Sample CSV")
                                                                    ),
                                                                    tabPanel(
                                                                      title = "Sampling Distributions", value = "sampling_distributions",
                                                                      div(class = "figure-label", "Experiment 02 / Repeated random sampling"),
                                                                      h3("Sampling distributions and the Central Limit Theorem"),
                                                                      p("Generate B independent samples, each containing n observations. Compute the mean, variance, standard deviation and median of every sample, and compare all four sampling distributions from the same experiment."),
                                                                      fluidRow(
                                                                        column(4, numericInput("sampling_n", "Sample size (n)", 30, min = 2, step = 1)),
                                                                        column(4, numericInput("sampling_B", "Independent samples (B)", 5000, min = 2, step = 1)),
                                                                        column(4, numericInput("sampling_seed", "Random seed", 2027, min = 1, step = 1))
                                                                      ),
                                                                      actionButton("run_sampling", "Run Repeated Sampling"),
                                                                      div(class = "figure-note", textOutput("sampling_status")),
                                                                      uiOutput("sampling_dashboard"),
                                                                      h4("Monte Carlo sample statistics"),
                                                                      div(style = "max-height:400px;overflow:auto;", tableOutput("sampling_preview")),
                                                                      p("First 100 summary rows are shown. Export all replicate statistics using the CSV button, or inspect any replication in the Replication Data tab."),
                                                                      downloadButton("sampling_csv", "Download Replication Statistics"),
                                                                      hr(),
                                                                      p(class="figure-note", "Open Replication Data to inspect the original observations from this experiment."),
                                                                      hr(),
                                                                      withMathJax(tagList(
                                                                        h4("Mathematical foundations of repeated sampling"),
                                                                        equation("X_{b1},\\ldots,X_{bn}\\overset{iid}{\\sim}F,\\qquad b=1,\\ldots,B"),
                                                                        equation("\\bar X_b=\\frac{1}{n}\\sum_{i=1}^n X_{bi}"),
                                                                        equation("S_b^2=\\frac{1}{n-1}\\sum_{i=1}^n(X_{bi}-\\bar X_b)^2"),
                                                                        equation("\\mathbb E[\\bar X]=\\mu,\\qquad \\operatorname{Var}(\\bar X)=\\frac{\\sigma^2}{n}"),
                                                                        equation("\\frac{\\sqrt n(\\bar X-\\mu)}{\\sigma}\\xrightarrow{d}\\mathcal N(0,1)"),
                                                                        p("The classical Central Limit Theorem requires independent identically distributed observations with finite, positive variance. It describes the sampling distribution of the mean, not the shape of the original observations.")
                                                                      ))
                                                                    ),
                                                                    tabPanel(
                                                                      
                                                                      title = "Monte Carlo Simulation",
                                                                      
                                                                      value = "simulation",
                                                                      workspace_intro("04 / Simulate", "Estimate probability by simulation", "First set the probability event, then run independent observations. Compare the estimate with the mathematical probability and inspect convergence."),
                                                                      div(class="workflow-link",actionButton("mc_to_probability","Set probability event")),
                                                                      
                                                                      div(
                                                                        
                                                                        class = "figure-label",
                                                                        
                                                                        "Computational experiment"
                                                                        
                                                                      ),
                                                                      
                                                                      h3("Monte Carlo Experiment"),
                                                                      div(class="figure-note", "Probability estimation: each replication generates one observation (n = 1). Total observations = n x B. For samples with n > 1, use Sampling Distributions. The selected event is configured in Distribution Analysis > Probability Calculator."),
                                                                      
                                                                      p(
                                                                        
                                                                        paste(
                                                                          
                                                                          "Generate independent random observations",
                                                                          
                                                                          "and compare their empirical distribution",
                                                                          
                                                                          "with the theoretical probability density."
                                                                          
                                                                        )
                                                                        
                                                                      ),
                                                                      
                                                                      fluidRow(
                                                                        
                                                                        column(
                                                                          
                                                                          5,
                                                                          
                                                                          selectInput(
                                                                            
                                                                            "replications",
                                                                            
                                                                            "Independent replications (B)",
                                                                            
                                                                            choices = c(
                                                                              
                                                                              "100" = 100,
                                                                              
                                                                              "1,000" = 1000,
                                                                              
                                                                              "5,000" = 5000,
                                                                              
                                                                              "10,000" = 10000,
                                                                              
                                                                              "50,000" = 50000,
                                                                              
                                                                              "100,000" = 100000
                                                                              
                                                                            ),
                                                                            
                                                                            selected = 10000
                                                                            
                                                                          )
                                                                          
                                                                        ),
                                                                        
                                                                        column(
                                                                          
                                                                          4,
                                                                          
                                                                          numericInput(
                                                                            
                                                                            "seed",
                                                                            
                                                                            "Random seed",
                                                                            
                                                                            value = 2026,
                                                                            
                                                                            min = 1,
                                                                            
                                                                            max = 2147483647,
                                                                            
                                                                            step = 1
                                                                            
                                                                          )
                                                                          
                                                                        ),
                                                                        
                                                                        column(
                                                                          
                                                                          3,
                                                                          
                                                                          br(),
                                                                          
                                                                          actionButton(
                                                                            
                                                                            "runSimulation",
                                                                            
                                                                            "Run Simulation"
                                                                            
                                                                          )
                                                                          
                                                                        )
                                                                        
                                                                      ),
                                                                      
                                                                      sliderInput(
                                                                        
                                                                        "histogram_bins",
                                                                        
                                                                        "Histogram bins",
                                                                        
                                                                        min = 10,
                                                                        
                                                                        max = 100,
                                                                        
                                                                        value = 35,
                                                                        
                                                                        step = 5
                                                                        
                                                                      ),
                                                                      
                                                                      div(
                                                                        
                                                                        class = "figure-note",
                                                                        
                                                                        textOutput("simulationStatus")
                                                                        
                                                                      ),
                                                                      
                                                                      plotOutput(
                                                                        
                                                                        "simulationPlot",
                                                                        
                                                                        height = "450px"
                                                                        
                                                                      ),
                                                                      
                                                                      uiOutput("mc_design"),
                                                                      h4("Empirical probability and Bernoulli indicators"),
                                                                      uiOutput("mc_working"),
                                                                      div(style="max-height:320px;overflow:auto;", tableOutput("mc_indicators")),
                                                                      p(class="figure-note", "First 100 observations; download the complete CSV below."),
                                                                      h4("Convergence of the probability estimator"),
                                                                      plotOutput("mc_convergence", height="360px"),
                                                                      h4("Theoretical and Empirical Statistics"),
                                                                      
                                                                      div(
                                                                        
                                                                        style = "overflow-x:auto;",
                                                                        
                                                                        tableOutput("simulationTable")
                                                                        
                                                                      ),
                                                                      
                                                                      div(
                                                                        
                                                                        class = "interpretation",
                                                                        
                                                                        h4("Monte Carlo Interpretation"),
                                                                        
                                                                        uiOutput("simulationInterpretation")
                                                                        
                                                                      ),
                                                                      
                                                                      br(),
                                                                      
                                                                      downloadButton(
                                                                        
                                                                        "downloadSimulation",
                                                                        
                                                                        "Download Simulated Observations"
                                                                        
                                                                      ),
                                                                      div(class="workflow-link",actionButton("mc_to_outer","Continue to repeated Monte Carlo"))
                                                                    ),
                                                                    tabPanel("Repeated Monte Carlo", value="mc_repeated",
                                                                             workspace_intro("05 / Evaluate precision", "Advanced Monte Carlo inference laboratory", "Repeat the last completed probability experiment and examine the behaviour of its estimator, from original observations to interval coverage."),
                                                                             div(class="workflow-link",actionButton("outer_to_mc","Open base Monte Carlo experiment")),
                                                                             fluidRow(column(4,numericInput("mc_runs", "Independent experiments (M)", 1000, min=2, step=1)),
                                                                                      column(4,numericInput("mc_outer_seed", "Experiment seed", 2028, min=1, max=2147483647, step=1)),
                                                                                      column(4,br(),actionButton("mc_repeat", "Run independent experiments"))),
                                                                             p(class="figure-note", "Limit: 20 million observations. Each experiment uses B independent draws from the completed base model. Changing the settings requires a new run."),
                                                                             textOutput("mc_repeat_status"),
                                                                             uiOutput("outer_design"),
                                                                             tabsetPanel(id="outer_detail_tabs",type="pills",
                                                                                         tabPanel("Performance", h4("Estimator performance"), div(style="overflow-x:auto",tableOutput("mc_repeat_summary")), uiOutput("outer_interpretation")),
                                                                                         tabPanel("Visual analysis", plotOutput("mc_repeat_plot",height="400px"),plotOutput("outer_convergence",height="350px"),plotOutput("outer_qq",height="350px"),plotOutput("outer_error",height="350px"),plotOutput("outer_precision",height="350px")),
                                                                                         tabPanel("Experiment inspector", uiOutput("outer_inspector_controls"), uiOutput("outer_inspector_summary"), plotOutput("outer_inner_convergence",height="320px"),div(style="overflow:auto;max-height:500px",tableOutput("outer_raw_preview")),downloadButton("outer_raw_csv","Download selected experiment"),p(class="figure-note","The exact original draws are regenerated from a saved RNG checkpoint; switching experiments does not alter the completed results.")),
                                                                                         tabPanel("Interval coverage", fluidRow(column(6,selectInput("outer_level","Interval level",choices=c("90%"=.90,"95%"=.95,"99%"=.99),selected=.95)),column(6,selectInput("outer_method","Method to inspect",choices=c("Wald","Wilson","Clopper-Pearson","Jeffreys"),selected="Wilson"))),p("Compare frequentist confidence intervals and Jeffreys equal-tailed Bayesian credible intervals. Coverage here is the repeated-experiment fraction containing the fixed true probability."),div(style="overflow-x:auto",tableOutput("outer_coverage_table")),plotOutput("outer_coverage_plot",height="430px"),downloadButton("outer_intervals_csv","Download all interval results")),
                                                                                         tabPanel("Experiment data",uiOutput("outer_data_controls"),div(style="overflow:auto;max-height:560px",tableOutput("outer_data_table")),downloadButton("mc_repeat_csv","Download all experiment estimates")),
                                                                                         tabPanel("Mathematical workings",uiOutput("outer_workings")),
                                                                                         tabPanel("R code",reproduction_panel("mc_outer", "Reproduce the last completed repeated Monte Carlo experiment and interval comparison in a fresh R session."))
                                                                             )
                                                                    ),
                                                                    tabPanel("Replication Data", value="replication_data", div(class = "panel-box replication-explorer",
                                                                                                                               div(class = "figure-label", "EXPERIMENT DATA / REPLICATION EXPLORER"),
                                                                                                                               h3("Raw sample observations by replication"),
                                                                                                                               p("Inspect the actual observations used to calculate each sample statistic. Selecting another replication does not generate new data."),
                                                                                                                               uiOutput("replication_controls"),
                                                                                                                               div(class = "figure-note", textOutput("replication_status")),
                                                                                                                               h4("Statistics for the selected sample"),
                                                                                                                               tableOutput("replication_summary"),
                                                                                                                               h4("Original sample observations"),
                                                                                                                               div(style = "max-height:480px;overflow:auto;", tableOutput("replication_values")),
                                                                                                                               downloadButton("replication_csv", "Download Selected Sample (CSV)"),
                                                                                                                               downloadButton("all_replication_csv", "Download All Raw Observations (CSV)"),
                                                                                                                               p(class = "figure-note", "The complete CSV contains one row per observation, with replication and observation identifiers. Large exports may take longer.")
                                                                    )),
                                                                    tabPanel("R Code", value="sampling_code", h3("Reproduce your experiments in R"),
                                                                             p("Select the experiment below. Run the corresponding experiment first; the code records its completed settings."),
                                                                             tabsetPanel(id="codeTabs", type="pills", selected="sample_code_view",
                                                                                         tabPanel("Individual sample", value="sample_code_view", reproduction_panel("sample", "Uses the last generated sample and its original seed.")),
                                                                                         tabPanel("Repeated sampling", value="repeated_code_view", reproduction_panel("sampling", "Recreates all four sample statistics in the original draw order.")),
                                                                                         tabPanel("Monte Carlo", value="mc_code_view", reproduction_panel("montecarlo", "Recreates the last Monte Carlo experiment and its event probability."))
                                                                             ))))),
                tabPanel(
                  
                  title = "About",
                  
                  value = "about",
                  
                  div(
                    
                    class = "math-document",
                    
                    h3("About the Laboratory"),
                    
                    p(
                      
                      paste(
                        
                        "The Probability Distribution & Statistical Inference Laboratory",
                        
                        "is an interactive computational statistics application",
                        
                        "designed to facilitate the mathematical and empirical",
                        
                        "study of discrete and continuous random variables."
                        
                      )
                      
                    ),
                    
                    h4("Research Objectives"),
                    
                    tags$ul(
                      
                      tags$li(
                        "Explore discrete and continuous probability distributions."
                      ),
                      
                      tags$li(
                        "Understand density and cumulative probability functions."
                      ),
                      
                      tags$li(
                        "Evaluate interval and tail probabilities."
                      ),
                      
                      tags$li(
                        "Investigate statistical distributional properties."
                      ),
                      
                      tags$li(
                        "Perform reproducible Monte Carlo experiments."
                      ),
                      
                      tags$li(
                        "Connect probability theory with statistical inference."
                      )
                      
                    ),
                    
                    hr(),
                    
                    h4("About the Author"),
                    
                    strong("Ebuka Emmanuel Ajaegbu, CIA, ACS"),
                    
                    p("B.Tech. Statistics"),
                    
                    p(
                      
                      paste(
                        
                        "A statistics graduate, Certified Internal Auditor",
                        
                        "and Associate Stockbroker with research interests",
                        
                        "in mathematical statistics, statistical inference,",
                        
                        "computational statistics and risk analytics."
                        
                      )
                      
                    ),
                    
                    h4("Research Interests"),
                    
                    tags$ul(
                      
                      tags$li("Mathematical Statistics"),
                      
                      tags$li("Applied Statistical Inference"),
                      
                      tags$li("Monte Carlo Simulation"),
                      
                      tags$li("Bayesian Inference"),
                      
                      tags$li("Bootstrap Methodology"),
                      
                      tags$li("Measurement Error Modelling"),
                      
                      tags$li("Small-Sample Statistical Inference"),
                      
                      tags$li("Internal Audit and Risk Analytics")
                      
                    ),
                    
                    hr(),
                    
                    h4("Previous standalone application"),
                    
                    tags$a(
                      
                      href = paste0(
                        
                        "https://ebukaajaegbu.shinyapps.io/",
                        
                        "DiscreteDistribution/"
                        
                      ),
                      
                      target = "_blank",
                      
                      "Discrete Probability Distribution Laboratory"
                      
                    ),
                    
                    hr(),
                    
                    h4("Suggested Citation"),
                    
                    div(
                      
                      class = "equation-box",
                      
                      style = "font-size:14px;text-align:left;",
                      
                      paste(
                        
                        "Ajaegbu, E. E. (2026).",
                        
                        "Probability Distribution & Statistical Inference Laboratory",
                        
                        "(Version 3.1.1) [Computer software]."
                        
                      )
                      
                    ),
                    
                    h4("References"),
                    
                    p(
                      
                      "Casella, G. and Berger, R. L. (2002).",
                      
                      "Statistical Inference. Second Edition. Duxbury."
                      
                    ),
                    
                    p(
                      
                      "Ross, S. M. (2019).",
                      
                      "A First Course in Probability. Tenth Edition. Pearson."
                      
                    ),
                    
                    p(
                      
                      "Robert, C. P. and Casella, G. (2004).",
                      
                      "Monte Carlo Statistical Methods. Second Edition. Springer."
                      
                    ),
                    
                    tags$a(
                      
                      href = "https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Distributions.html",
                      
                      target = "_blank",
                      
                      "R Statistical Documentation: Probability Distributions"
                      
                    ),
                    
                    hr(),
                    
                    h4("Software Environment"),
                    
                    p(
                      
                      paste(
                        
                        "Developed in R using Shiny for interactive",
                        
                        "application development and ggplot2 for",
                        
                        "publication-style statistical graphics."
                        
                      )
                      
                    )
                    
                  )
                  
                )
    )
    
  ),
  
  
  # ==========================================================
  # FOOTER
  # ==========================================================
  
  div(
    
    class = "footer",
    
    strong("Probability Distribution & Statistical Inference Laboratory"),
    
    br(),
    
    "Ebuka Emmanuel Ajaegbu, CIA, ACS | 2026",
    
    br(),
    
    "Applied Statistics and Computational Research",
    
    br(),
    
    "Research Laboratory 02 | Version 3.1.1 | R and Shiny"
    
  )
  
)


# ============================================================
# 6. SERVER
# ============================================================

server <- function(input, output, session) {
  
  # Guided navigation: existing statistical inputs and outputs remain unchanged.
  navigate <- function(main, sub = NULL) {
    updateTabsetPanel(session, "mainNav", selected = main)
    if (!is.null(sub)) updateTabsetPanel(session, if (main == "analysis_group") "analysisTabs" else "samplingTabs", selected = sub)
  }
  observeEvent(input$go_discrete,{updateSelectInput(session,"distribution",selected="binomial");navigate("analysis_group","density")})
  observeEvent(input$go_continuous,{updateSelectInput(session,"distribution",selected="normal");navigate("analysis_group","density")})
  observeEvent(input$go_foundations, navigate("foundations_group"))
  observeEvent(input$go_density, navigate("analysis_group", "density"))
  observeEvent(input$go_sample, navigate("sampling_group", "sample_analysis"))
  observeEvent(input$go_sampling, navigate("sampling_group", "sampling_distributions"))
  observeEvent(input$go_probability, navigate("analysis_group", "probability_calculator"))
  observeEvent(input$go_mc, navigate("sampling_group", "simulation"))
  observeEvent(input$density_to_probability, navigate("analysis_group", "probability_calculator"))
  observeEvent(input$mc_to_probability, navigate("analysis_group", "probability_calculator"))
  observeEvent(input$outer_to_mc, navigate("sampling_group", "simulation"))
  observeEvent(input$mc_to_outer, navigate("sampling_group", "mc_repeated"))
  
  
  
  # ==========================================================
  # DISTRIBUTION ENGINE
  # ==========================================================
  
  distribution_model <- reactive({
    
    req(input$distribution)
    
    selected <- input$distribution
    if (selected %in% c("bernoulli","binomial","poisson","geometric","negative_binomial","hypergeometric","discrete_uniform","beta_binomial","logarithmic","custom")) {
      pars <- switch(selected,bernoulli=list(p=input$d_bernoulli_p),binomial=list(n=input$d_binomial_n,p=input$d_binomial_p),poisson=list(lambda=input$d_poisson_lambda),geometric=list(p=input$d_geometric_p),negative_binomial=list(r=input$d_negative_binomial_r,p=input$d_negative_binomial_p),hypergeometric=list(N=input$d_hypergeometric_N,K=input$d_hypergeometric_K,n=input$d_hypergeometric_n),discrete_uniform=list(a=input$d_discrete_uniform_a,b=input$d_discrete_uniform_b),beta_binomial=list(n=input$d_beta_binomial_n,alpha=input$d_beta_binomial_alpha,beta=input$d_beta_binomial_beta),logarithmic=list(p=input$d_logarithmic_p),custom=list(values=suppressWarnings(as.numeric(trimws(strsplit(input$d_values,",",fixed=TRUE)[[1]]))),weights=suppressWarnings(as.numeric(trimws(strsplit(input$d_weights,",",fixed=TRUE)[[1]])))))
      validate(need(length(unlist(pars))>0 && all(is.finite(unlist(pars))),"Enter finite numeric parameters."))
      whole <- function(x) length(x)==1 && x==floor(x)
      if(!is.null(pars$p)) validate(need(pars$p>=0 && pars$p<=1 && (!selected %in% c("geometric","negative_binomial","logarithmic") || pars$p>0) && (selected!="logarithmic" || pars$p<=.99),"Check p: geometric and negative binomial require p > 0; logarithmic requires 0 < p <= .99."))
      if(!is.null(pars$n)) validate(need(whole(pars$n) && pars$n>=1 && pars$n<=100000,"Trials/draws must be integers from 1 to 100,000."))
      if(!is.null(pars$lambda)) validate(need(pars$lambda>=0 && pars$lambda<=1e7,"Rate must be between 0 and 10 million."))
      if(!is.null(pars$r)) validate(need(whole(pars$r)&&pars$r>=1,"Required successes must be a positive integer."))
      if(selected=="hypergeometric") validate(need(whole(pars$N)&&whole(pars$K)&&pars$N>=1&&pars$K>=0&&pars$K<=pars$N&&pars$n<=pars$N,"Require integer N >= 1, 0 <= K <= N, and n <= N."))
      if(selected=="discrete_uniform") validate(need(whole(pars$a)&&whole(pars$b)&&pars$b>=pars$a&&pars$b-pars$a<=100000,"Enter ordered integers spanning at most 100,001 outcomes."))
      if(selected=="beta_binomial") validate(need(pars$alpha>0&&pars$beta>0,"Both shapes must be positive."))
      if(selected=="custom") validate(need(length(pars$values)>0&&length(pars$values)==length(pars$weights)&&!anyDuplicated(pars$values)&&all(pars$weights>=0)&&abs(sum(pars$weights)-1)<1e-8,"Use distinct outcomes, nonnegative weights summing to one, and matching lengths."))
      return(discrete_factory(selected,pars))
    }
    
    
    # ========================================================
    # MODEL 1: NORMAL DISTRIBUTION
    # ========================================================
    
    if (selected == "normal") {
      
      mu <- input$normal_mu
      
      sigma <- input$normal_sd
      
      validate(
        
        need(
          finite_number(mu),
          "Mean must be finite."
        ),
        
        need(
          positive_number(sigma),
          "Standard deviation must be positive."
        )
        
      )
      
      return(
        
        make_model(
          
          name = "Normal Distribution",
          
          parameters = sprintf(
            "mu = %.8g, sigma = %.8g",
            mu, sigma
          ),
          
          density = function(x) {
            dnorm(x, mu, sigma)
          },
          
          cdf = function(x) {
            pnorm(x, mu, sigma)
          },
          
          upper = function(x) {
            pnorm(x, mu, sigma, lower.tail = FALSE)
          },
          
          quantile = function(p) {
            qnorm(p, mu, sigma)
          },
          
          random = function(n) {
            rnorm(n, mu, sigma)
          },
          
          mean = mu,
          
          variance = sigma^2,
          
          mode = format_number(mu),
          
          notation = "X\\sim\\mathcal{N}(\\mu,\\sigma^2)",
          
          support = "x\\in\\mathbb{R},\\quad\\sigma>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{1}{\\sigma\\sqrt{2\\pi}}",
            
            "\\exp\\left[-\\frac{(x-\\mu)^2}",
            
            "{2\\sigma^2}\\right]"
            
          ),
          
          mean_formula = "\\mathbb{E}[X]=\\mu",
          
          variance_formula = "\\operatorname{Var}(X)=\\sigma^2",
          
          description = paste(
            
            "The normal distribution is a symmetric, bell-shaped",
            
            "continuous distribution characterised by its mean",
            
            "and standard deviation."
            
          ),
          
          parameter_notes = c(
            
            "mu: Location parameter and expected value.",
            
            "sigma: Positive standard deviation.",
            
            "The distribution is symmetric about mu."
            
          ),
          
          application = paste(
            
            "Normal distributions are widely used in measurement",
            
            "error modelling, regression analysis, statistical",
            
            "inference and the approximation of sampling distributions."
            
          ),
          
          plot_points = mu
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 2: STANDARD NORMAL DISTRIBUTION
    # ========================================================
    
    if (selected == "standard_normal") {
      
      return(
        
        make_model(
          
          name = "Standard Normal Distribution",
          
          parameters = "mu = 0, sigma = 1",
          
          density = function(x) dnorm(x),
          
          cdf = function(x) pnorm(x),
          
          upper = function(x) {
            pnorm(x, lower.tail = FALSE)
          },
          
          quantile = function(p) qnorm(p),
          
          random = function(n) rnorm(n),
          
          mean = 0,
          
          variance = 1,
          
          mode = "0",
          
          notation = "Z\\sim\\mathcal{N}(0,1)",
          
          support = "z\\in\\mathbb{R}",
          
          pdf_formula = paste0(
            
            "\\phi(z)=\\frac{1}{\\sqrt{2\\pi}}",
            
            "e^{-z^2/2}"
            
          ),
          
          mean_formula = "\\mathbb{E}[Z]=0",
          
          variance_formula = "\\operatorname{Var}(Z)=1",
          
          description = paste(
            
            "The standard normal distribution is the normal",
            
            "distribution with zero mean and unit variance.",
            
            "A normally distributed variable can be standardised",
            
            "by subtracting its mean and dividing by its standard deviation."
            
          ),
          
          parameter_notes = c(
            
            "The mean is fixed at zero.",
            
            "The standard deviation is fixed at one.",
            
            "Standardisation: Z = (X - mu) / sigma."
            
          ),
          
          application = paste(
            
            "Used in Z-scores, normal probability calculations,",
            
            "large-sample hypothesis tests and confidence intervals."
            
          ),
          
          plot_points = 0
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 3: STUDENT'S T DISTRIBUTION
    # ========================================================
    
    if (selected == "student_t") {
      
      nu <- input$t_df
      
      validate(
        
        need(
          positive_number(nu),
          "Degrees of freedom must be positive."
        )
        
      )
      
      mu <- if (nu > 1) 0 else NA_real_
      
      variance <- if (nu > 2) {
        
        nu / (nu - 2)
        
      } else if (nu > 1) {
        
        Inf
        
      } else {
        
        NA_real_
        
      }
      
      return(
        
        make_model(
          
          name = "Student's t Distribution",
          
          parameters = paste("df =", nu),
          
          density = function(x) dt(x, nu),
          
          cdf = function(x) pt(x, nu),
          
          upper = function(x) {
            pt(x, nu, lower.tail = FALSE)
          },
          
          quantile = function(p) qt(p, nu),
          
          random = function(n) rt(n, nu),
          
          mean = mu,
          
          variance = variance,
          
          mode = "0",
          
          notation = "T\\sim t_{\\nu}",
          
          support = "t\\in\\mathbb{R},\\quad\\nu>0",
          
          pdf_formula = paste0(
            
            "f_T(t)=",
            
            "\\frac{\\Gamma((\\nu+1)/2)}",
            
            "{\\sqrt{\\nu\\pi}\\,\\Gamma(\\nu/2)}",
            
            "\\left(1+\\frac{t^2}{\\nu}\\right)",
            
            "^{-(\\nu+1)/2}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[T]=0",
            
            "\\quad\\text{if }\\nu>1"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(T)=",
            
            "\\frac{\\nu}{\\nu-2}",
            
            "\\quad\\text{if }\\nu>2"
            
          ),
          
          description = paste(
            
            "Student's t distribution is symmetric with heavier",
            
            "tails than the normal distribution. The distribution",
            
            "approaches the standard normal as the degrees",
            
            "of freedom increase."
            
          ),
          
          parameter_notes = c(
            
            "nu: Degrees of freedom.",
            
            "The mean is undefined when nu is at most one.",
            
            "Variance is infinite for 1 < nu <= 2.",
            
            "Variance is undefined when nu is at most one."
            
          ),
          
          application = paste(
            
            "Particularly important for small-sample inference",
            
            "about a normal population mean when the population",
            
            "variance is unknown."
            
          ),
          
          plot_points = 0,
          
          moment_note = paste(
            
            "The existence of moments depends on the degrees",
            
            "of freedom. A simulated sample mean may exist",
            
            "numerically even when the theoretical mean is undefined."
            
          )
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 4: CHI-SQUARED DISTRIBUTION
    # ========================================================
    
    if (selected == "chisquare") {
      
      nu <- input$chi_df
      
      validate(
        
        need(
          positive_number(nu),
          "Degrees of freedom must be positive."
        )
        
      )
      
      return(
        
        make_model(
          
          name = "Chi-Squared Distribution",
          
          parameters = paste("df =", nu),
          
          density = function(x) dchisq(x, nu),
          
          cdf = function(x) pchisq(x, nu),
          
          upper = function(x) {
            pchisq(x, nu, lower.tail = FALSE)
          },
          
          quantile = function(p) qchisq(p, nu),
          
          random = function(n) rchisq(n, nu),
          
          mean = nu,
          
          variance = 2 * nu,
          
          mode = format_number(max(0, nu - 2)),
          
          notation = "X\\sim\\chi^2_{\\nu}",
          
          support = "x>0,\\quad\\nu>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=",
            
            "\\frac{x^{\\nu/2-1}e^{-x/2}}",
            
            "{2^{\\nu/2}\\Gamma(\\nu/2)}"
            
          ),
          
          mean_formula = "\\mathbb{E}[X]=\\nu",
          
          variance_formula = "\\operatorname{Var}(X)=2\\nu",
          
          description = paste(
            
            "For integer degrees of freedom, a chi-squared",
            
            "random variable is the sum of squares of",
            
            "independent standard normal random variables."
            
          ),
          
          parameter_notes = c(
            
            "nu: Degrees of freedom.",
            
            "The distribution has nonnegative support.",
            
            "The shape depends on the degrees of freedom."
            
          ),
          
          application = paste(
            
            "Used in inference concerning population variance,",
            
            "goodness-of-fit tests and tests of independence."
            
          ),
          
          plot_points = max(0, nu - 2)
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 5: F DISTRIBUTION
    # ========================================================
    
    if (selected == "f_distribution") {
      
      d1 <- input$f_df1
      
      d2 <- input$f_df2
      
      validate(
        
        need(
          
          positive_number(d1) && positive_number(d2),
          
          "Both degrees of freedom must be positive."
          
        )
        
      )
      
      mu <- if (d2 > 2) {
        
        d2 / (d2 - 2)
        
      } else {
        
        Inf
        
      }
      
      variance <- if (d2 > 4) {
        
        2 * d2^2 * (d1 + d2 - 2) /
          
          (d1 * (d2 - 2)^2 * (d2 - 4))
        
      } else if (d2 > 2) {
        
        Inf
        
      } else {
        
        NA_real_
        
      }
      
      mode <- if (d1 > 2) {
        
        d2 * (d1 - 2) /
          
          (d1 * (d2 + 2))
        
      } else {
        
        0
        
      }
      
      return(
        
        make_model(
          
          name = "F Distribution",
          
          parameters = paste0(
            
            "df1 = ", d1,
            
            ", df2 = ", d2
            
          ),
          
          density = function(x) df(x, d1, d2),
          
          cdf = function(x) pf(x, d1, d2),
          
          upper = function(x) {
            
            pf(x, d1, d2, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qf(p, d1, d2),
          
          random = function(n) rf(n, d1, d2),
          
          mean = mu,
          
          variance = variance,
          
          mode = format_number(mode),
          
          notation = "X\\sim F_{\\nu_1,\\nu_2}",
          
          support = "x>0,\\quad\\nu_1,\\nu_2>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{",
            
            "(\\nu_1/\\nu_2)^{\\nu_1/2}",
            
            "x^{\\nu_1/2-1}}",
            
            "{B(\\nu_1/2,\\nu_2/2)",
            
            "(1+\\nu_1x/\\nu_2)^{(\\nu_1+\\nu_2)/2}}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]=\\frac{\\nu_2}{\\nu_2-2}",
            
            "\\quad\\text{if }\\nu_2>2"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "\\frac{2\\nu_2^2(\\nu_1+\\nu_2-2)}",
            
            "{\\nu_1(\\nu_2-2)^2(\\nu_2-4)}",
            
            "\\quad\\text{if }\\nu_2>4"
            
          ),
          
          description = paste(
            
            "The F distribution arises from the ratio of",
            
            "two independent chi-squared random variables",
            
            "after dividing each by its degrees of freedom."
            
          ),
          
          parameter_notes = c(
            
            "nu1: Numerator degrees of freedom.",
            
            "nu2: Denominator degrees of freedom.",
            
            "The mean is infinite when nu2 <= 2.",
            
            "A finite variance requires nu2 > 4."
            
          ),
          
          application = paste(
            
            "Used in analysis of variance, regression model",
            
            "significance testing and comparison of variances",
            
            "under appropriate assumptions."
            
          ),
          
          plot_points = mode
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 6: CONTINUOUS UNIFORM DISTRIBUTION
    # ========================================================
    
    if (selected == "uniform") {
      
      a <- input$uniform_a
      
      b <- input$uniform_b
      
      validate(
        
        need(
          
          finite_number(a) && finite_number(b) && b > a,
          
          "The upper endpoint must exceed the lower endpoint."
          
        ),
        
        need(
          
          is.finite(b - a),
          
          "The interval width must be finite."
          
        )
        
      )
      
      return(
        
        make_model(
          
          name = "Continuous Uniform Distribution",
          
          parameters = paste0("a = ", a, ", b = ", b),
          
          density = function(x) dunif(x, a, b),
          
          cdf = function(x) punif(x, a, b),
          
          upper = function(x) {
            
            punif(x, a, b, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qunif(p, a, b),
          
          random = function(n) runif(n, a, b),
          
          mean = a + (b - a) / 2,
          
          variance = (b - a)^2 / 12,
          
          mode = "All support",
          
          notation = "X\\sim\\operatorname{Uniform}(a,b)",
          
          support = "a\\leq x\\leq b,\\quad a<b",
          
          pdf_formula = "\\displaystyle f_X(x)=\\frac{1}{b-a}",
          
          mean_formula = "\\mathbb{E}[X]=\\frac{a+b}{2}",
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "\\frac{(b-a)^2}{12}"
            
          ),
          
          description = paste(
            
            "The continuous uniform distribution assigns",
            
            "constant probability density over a finite interval.",
            
            "Intervals of equal length within the support",
            
            "have equal probabilities."
            
          ),
          
          parameter_notes = c(
            
            "a: Lower endpoint.",
            
            "b: Upper endpoint, with b greater than a.",
            
            "The density is constant throughout the interval."
            
          ),
          
          application = paste(
            
            "Used in random-number generation, simulation,",
            
            "bounded uncertainty modelling and inverse",
            
            "transform sampling."
            
          ),
          
          plot_points = c(a, b)
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 7: EXPONENTIAL DISTRIBUTION
    # ========================================================
    
    if (selected == "exponential") {
      
      rate <- input$exponential_rate
      
      validate(
        
        need(
          positive_number(rate),
          "Rate must be positive."
        )
        
      )
      
      return(
        
        make_model(
          
          name = "Exponential Distribution",
          
          parameters = paste("lambda =", rate),
          
          density = function(x) dexp(x, rate),
          
          cdf = function(x) pexp(x, rate),
          
          upper = function(x) {
            
            pexp(x, rate, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qexp(p, rate),
          
          random = function(n) rexp(n, rate),
          
          mean = 1 / rate,
          
          variance = 1 / rate^2,
          
          mode = "0",
          
          notation = "X\\sim\\operatorname{Exp}(\\lambda)",
          
          support = "x\\geq0,\\quad\\lambda>0",
          
          pdf_formula = "f_X(x)=\\lambda e^{-\\lambda x}",
          
          mean_formula = "\\mathbb{E}[X]=\\frac{1}{\\lambda}",
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "\\frac{1}{\\lambda^2}"
            
          ),
          
          description = paste(
            
            "The exponential distribution models waiting times",
            
            "between successive events in a homogeneous Poisson",
            
            "process. It has the memoryless property."
            
          ),
          
          parameter_notes = c(
            
            "lambda: Positive event rate.",
            
            "The expected waiting time is 1/lambda.",
            
            "The distribution has nonnegative support."
            
          ),
          
          application = paste(
            
            "Useful for modelling time between operational",
            
            "incidents, customer arrivals and failures",
            
            "under a constant hazard assumption."
            
          ),
          
          plot_points = 0
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 8: GAMMA DISTRIBUTION
    # ========================================================
    
    if (selected == "gamma") {
      
      alpha <- input$gamma_shape
      
      beta <- input$gamma_rate
      
      validate(
        
        need(
          
          positive_number(alpha) &&
            
            positive_number(beta),
          
          "Shape and rate must be positive."
          
        )
        
      )
      
      mode <- max(
        
        0,
        
        (alpha - 1) / beta
        
      )
      
      return(
        
        make_model(
          
          name = "Gamma Distribution",
          
          parameters = paste0(
            
            "alpha = ", alpha,
            
            ", beta = ", beta
            
          ),
          
          density = function(x) {
            
            dgamma(x, shape = alpha, rate = beta)
            
          },
          
          cdf = function(x) {
            
            pgamma(x, shape = alpha, rate = beta)
            
          },
          
          upper = function(x) {
            
            pgamma(
              
              x,
              
              shape = alpha,
              
              rate = beta,
              
              lower.tail = FALSE
              
            )
            
          },
          
          quantile = function(p) {
            
            qgamma(p, shape = alpha, rate = beta)
            
          },
          
          random = function(n) {
            
            rgamma(n, shape = alpha, rate = beta)
            
          },
          
          mean = alpha / beta,
          
          variance = alpha / beta^2,
          
          mode = format_number(mode),
          
          notation = paste0(
            
            "X\\sim\\operatorname{Gamma}(\\alpha,\\beta)"
            
          ),
          
          support = "x>0,\\quad\\alpha,\\beta>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{\\beta^\\alpha}{\\Gamma(\\alpha)}",
            
            "x^{\\alpha-1}e^{-\\beta x}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]=\\frac{\\alpha}{\\beta}"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "\\frac{\\alpha}{\\beta^2}"
            
          ),
          
          description = paste(
            
            "The Gamma distribution is a flexible family",
            
            "of positive continuous distributions.",
            
            "For integer shape, it describes the waiting",
            
            "time until a specified number of Poisson events."
            
          ),
          
          parameter_notes = c(
            
            "alpha: Positive shape parameter.",
            
            "beta: Positive rate parameter.",
            
            "This application uses rate, not scale.",
            
            "Scale is equal to 1/beta."
            
          ),
          
          application = paste(
            
            "Applied to waiting-time analysis, insurance modelling",
            
            "and Bayesian prior distributions for positive rate parameters."
            
          ),
          
          plot_points = mode
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 9: BETA DISTRIBUTION
    # ========================================================
    
    if (selected == "beta") {
      
      alpha <- input$beta_alpha
      
      beta <- input$beta_beta
      
      validate(
        
        need(
          
          positive_number(alpha) &&
            
            positive_number(beta),
          
          "Both shape parameters must be positive."
          
        )
        
      )
      
      if (alpha == 1 && beta == 1) {
        
        mode <- "All support"
        
        mode_points <- numeric(0)
        
      } else if (alpha < 1 && beta < 1) {
        
        mode <- "0 and 1"
        
        mode_points <- c(0, 1)
        
      } else if (alpha <= 1 && beta >= 1) {
        
        mode <- "0"
        
        mode_points <- 0
        
      } else if (alpha >= 1 && beta <= 1) {
        
        mode <- "1"
        
        mode_points <- 1
        
      } else {
        
        mode_points <- (alpha - 1) /
          
          (alpha + beta - 2)
        
        mode <- format_number(mode_points)
        
      }
      
      return(
        
        make_model(
          
          name = "Beta Distribution",
          
          parameters = paste0(
            
            "alpha = ", alpha,
            
            ", beta = ", beta
            
          ),
          
          density = function(x) dbeta(x, alpha, beta),
          
          cdf = function(x) pbeta(x, alpha, beta),
          
          upper = function(x) {
            
            pbeta(x, alpha, beta, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qbeta(p, alpha, beta),
          
          random = function(n) rbeta(n, alpha, beta),
          
          mean = alpha / (alpha + beta),
          
          variance = alpha * beta /
            
            ((alpha + beta)^2 * (alpha + beta + 1)),
          
          mode = mode,
          
          notation = "X\\sim\\operatorname{Beta}(\\alpha,\\beta)",
          
          support = "0<x<1,\\quad\\alpha,\\beta>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{x^{\\alpha-1}",
            
            "(1-x)^{\\beta-1}}{B(\\alpha,\\beta)}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]=",
            
            "\\frac{\\alpha}{\\alpha+\\beta}"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "\\frac{\\alpha\\beta}",
            
            "{(\\alpha+\\beta)^2(\\alpha+\\beta+1)}"
            
          ),
          
          description = paste(
            
            "The Beta distribution is a flexible continuous",
            
            "distribution on the unit interval.",
            
            "Its shape can be symmetric, skewed, uniform",
            
            "or U-shaped depending on its parameters."
            
          ),
          
          parameter_notes = c(
            
            "alpha: Positive shape parameter.",
            
            "beta: Positive shape parameter.",
            
            "Outcomes are bounded between zero and one.",
            
            "Modes at singular endpoints describe limiting density peaks."
            
          ),
          
          application = paste(
            
            "Particularly relevant to Bayesian inference",
            
            "for unknown probabilities, proportions and",
            
            "control exception rates."
            
          ),
          
          plot_points = mode_points
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 10: WEIBULL DISTRIBUTION
    # ========================================================
    
    if (selected == "weibull") {
      
      k <- input$weibull_shape
      
      lambda <- input$weibull_scale
      
      validate(
        
        need(
          
          positive_number(k) &&
            
            positive_number(lambda),
          
          "Shape and scale must be positive."
          
        )
        
      )
      
      mu <- lambda * gamma(1 + 1 / k)
      
      variance <- lambda^2 *
        
        (gamma(1 + 2 / k) -
           
           gamma(1 + 1 / k)^2)
      
      mode <- if (k > 1) {
        
        lambda * ((k - 1) / k)^(1 / k)
        
      } else {
        
        0
        
      }
      
      return(
        
        make_model(
          
          name = "Weibull Distribution",
          
          parameters = paste0(
            
            "shape = ", k,
            
            ", scale = ", lambda
            
          ),
          
          density = function(x) dweibull(x, k, lambda),
          
          cdf = function(x) pweibull(x, k, lambda),
          
          upper = function(x) {
            
            pweibull(x, k, lambda, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qweibull(p, k, lambda),
          
          random = function(n) rweibull(n, k, lambda),
          
          mean = mu,
          
          variance = variance,
          
          mode = format_number(mode),
          
          notation = "X\\sim\\operatorname{Weibull}(k,\\lambda)",
          
          support = "x>0,\\quad k,\\lambda>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{k}{\\lambda}",
            
            "\\left(\\frac{x}{\\lambda}\\right)^{k-1}",
            
            "e^{-(x/\\lambda)^k}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]=",
            
            "\\lambda\\Gamma(1+1/k)"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=\\lambda^2",
            
            "\\left[\\Gamma(1+2/k)-\\Gamma(1+1/k)^2\\right]"
            
          ),
          
          description = paste(
            
            "The Weibull distribution is widely used to model",
            
            "lifetimes and failure times. Its shape parameter",
            
            "determines whether the hazard rate increases,",
            
            "decreases or remains constant over time."
            
          ),
          
          parameter_notes = c(
            
            "k: Positive shape parameter.",
            
            "lambda: Positive scale parameter.",
            
            "k < 1 implies decreasing hazard.",
            
            "k = 1 gives an exponential model.",
            
            "k > 1 implies increasing hazard."
            
          ),
          
          application = paste(
            
            "Useful in reliability engineering, survival",
            
            "analysis, operational resilience and equipment",
            
            "failure modelling."
            
          ),
          
          plot_points = mode
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 11: LOGNORMAL DISTRIBUTION
    # ========================================================
    
    if (selected == "lognormal") {
      
      mu <- input$lognormal_mu
      
      sigma <- input$lognormal_sd
      
      validate(
        
        need(
          
          finite_number(mu) && positive_number(sigma),
          
          "Enter a finite log mean and positive log standard deviation."
          
        )
        
      )
      
      expected <- exp(mu + sigma^2 / 2)
      
      variance <- expm1(sigma^2) *
        
        exp(2 * mu + sigma^2)
      
      mode <- exp(mu - sigma^2)
      
      return(
        
        make_model(
          
          name = "Lognormal Distribution",
          
          parameters = paste0(
            
            "meanlog = ", mu,
            
            ", sdlog = ", sigma
            
          ),
          
          density = function(x) dlnorm(x, mu, sigma),
          
          cdf = function(x) plnorm(x, mu, sigma),
          
          upper = function(x) {
            
            plnorm(x, mu, sigma, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qlnorm(p, mu, sigma),
          
          random = function(n) rlnorm(n, mu, sigma),
          
          mean = expected,
          
          variance = variance,
          
          mode = format_number(mode),
          
          notation = paste0(
            
            "\\log X\\sim\\mathcal{N}(\\mu,\\sigma^2)"
            
          ),
          
          support = "x>0,\\quad\\sigma>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{1}{x\\sigma\\sqrt{2\\pi}}",
            
            "\\exp\\left[-\\frac{(\\log x-\\mu)^2}",
            
            "{2\\sigma^2}\\right]"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]=e^{\\mu+\\sigma^2/2}"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "(e^{\\sigma^2}-1)e^{2\\mu+\\sigma^2}"
            
          ),
          
          description = paste(
            
            "A random variable is lognormally distributed",
            
            "when its natural logarithm is normally distributed.",
            
            "The resulting distribution is positive and",
            
            "typically right-skewed."
            
          ),
          
          parameter_notes = c(
            
            "mu: Mean of the natural logarithm of X.",
            
            "sigma: Standard deviation of the logarithm of X.",
            
            "These are not the arithmetic mean and standard deviation of X."
            
          ),
          
          application = paste(
            
            "Used to model transaction amounts, financial",
            
            "losses, income and positive quantities generated",
            
            "by multiplicative processes."
            
          ),
          
          plot_points = mode
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 12: CAUCHY DISTRIBUTION
    # ========================================================
    
    if (selected == "cauchy") {
      
      location <- input$cauchy_location
      
      scale <- input$cauchy_scale
      
      validate(
        
        need(
          
          finite_number(location) &&
            
            positive_number(scale),
          
          "Location must be finite and scale positive."
          
        )
        
      )
      
      return(
        
        make_model(
          
          name = "Cauchy Distribution",
          
          parameters = paste0(
            
            "location = ", location,
            
            ", scale = ", scale
            
          ),
          
          density = function(x) {
            
            dcauchy(x, location, scale)
            
          },
          
          cdf = function(x) {
            
            pcauchy(x, location, scale)
            
          },
          
          upper = function(x) {
            
            pcauchy(
              
              x,
              
              location,
              
              scale,
              
              lower.tail = FALSE
              
            )
            
          },
          
          quantile = function(p) {
            
            qcauchy(p, location, scale)
            
          },
          
          random = function(n) {
            
            rcauchy(n, location, scale)
            
          },
          
          mean = NA_real_,
          
          variance = NA_real_,
          
          mode = format_number(location),
          
          notation = paste0(
            
            "X\\sim\\operatorname{Cauchy}(x_0,\\gamma)"
            
          ),
          
          support = "x\\in\\mathbb{R},\\quad\\gamma>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{1}{\\pi\\gamma",
            
            "\\left[1+\\left(\\frac{x-x_0}{\\gamma}",
            
            "\\right)^2\\right]}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]\\;\\text{is undefined}"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)\\;\\text{is undefined}"
            
          ),
          
          description = paste(
            
            "The Cauchy distribution is a symmetric heavy-tailed",
            
            "distribution. Unlike the normal distribution,",
            
            "it does not possess a defined expected value",
            
            "or variance."
            
          ),
          
          parameter_notes = c(
            
            "x0: Location, median and mode.",
            
            "gamma: Positive scale parameter.",
            
            "The scale is not a standard deviation.",
            
            "The theoretical mean and variance are undefined."
            
          ),
          
          application = paste(
            
            "Used to investigate robustness of estimators",
            
            "and the effects of heavy tails and extreme",
            
            "observations on statistical inference."
            
          ),
          
          plot_points = location,
          
          moment_note = paste(
            
            "Sample means and variances can be calculated",
            
            "for finite simulated samples, but they are not",
            
            "estimates of existing finite population moments."
            
          )
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 13: LOGISTIC DISTRIBUTION
    # ========================================================
    
    if (selected == "logistic") {
      
      mu <- input$logistic_location
      
      s <- input$logistic_scale
      
      validate(
        
        need(
          
          finite_number(mu) && positive_number(s),
          
          "Location must be finite and scale positive."
          
        )
        
      )
      
      return(
        
        make_model(
          
          name = "Logistic Distribution",
          
          parameters = paste0(
            
            "mu = ", mu,
            
            ", scale = ", s
            
          ),
          
          density = function(x) dlogis(x, mu, s),
          
          cdf = function(x) plogis(x, mu, s),
          
          upper = function(x) {
            
            plogis(x, mu, s, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qlogis(p, mu, s),
          
          random = function(n) rlogis(n, mu, s),
          
          mean = mu,
          
          variance = pi^2 * s^2 / 3,
          
          mode = format_number(mu),
          
          notation = "X\\sim\\operatorname{Logistic}(\\mu,s)",
          
          support = "x\\in\\mathbb{R},\\quad s>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{e^{-(x-\\mu)/s}}",
            
            "{s\\left(1+e^{-(x-\\mu)/s}\\right)^2}"
            
          ),
          
          mean_formula = "\\mathbb{E}[X]=\\mu",
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=\\frac{\\pi^2s^2}{3}"
            
          ),
          
          description = paste(
            
            "The logistic distribution is a symmetric",
            
            "location-scale distribution with somewhat",
            
            "heavier tails than a normal distribution",
            
            "of comparable variance."
            
          ),
          
          parameter_notes = c(
            
            "mu: Location and expected value.",
            
            "s: Positive scale parameter.",
            
            "Its CDF is the logistic sigmoid function."
            
          ),
          
          application = paste(
            
            "Provides mathematical foundations for logistic",
            
            "response modelling and certain latent-variable",
            
            "statistical models."
            
          ),
          
          plot_points = mu
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 14: LAPLACE DISTRIBUTION
    # ========================================================
    
    if (selected == "laplace") {
      
      mu <- input$laplace_location
      
      b <- input$laplace_scale
      
      validate(
        
        need(
          
          finite_number(mu) && positive_number(b),
          
          "Location must be finite and scale positive."
          
        )
        
      )
      
      return(
        
        make_model(
          
          name = "Laplace Distribution",
          
          parameters = paste0("mu = ", mu, ", b = ", b),
          
          density = function(x) dlaplace(x, mu, b),
          
          cdf = function(x) plaplace(x, mu, b),
          
          upper = function(x) {
            
            plaplace(x, mu, b, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qlaplace(p, mu, b),
          
          random = function(n) rlaplace(n, mu, b),
          
          mean = mu,
          
          variance = 2 * b^2,
          
          mode = format_number(mu),
          
          notation = "X\\sim\\operatorname{Laplace}(\\mu,b)",
          
          support = "x\\in\\mathbb{R},\\quad b>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{1}{2b}",
            
            "e^{-|x-\\mu|/b}"
            
          ),
          
          mean_formula = "\\mathbb{E}[X]=\\mu",
          
          variance_formula = "\\operatorname{Var}(X)=2b^2",
          
          description = paste(
            
            "The Laplace distribution is a symmetric",
            
            "double-exponential distribution with a sharp",
            
            "central peak and heavier tails than the normal."
            
          ),
          
          parameter_notes = c(
            
            "mu: Location, mean and median.",
            
            "b: Positive scale parameter.",
            
            "The distribution has a sharp density peak at mu."
            
          ),
          
          application = paste(
            
            "Relevant to robust regression, absolute-error",
            
            "loss functions and modelling measurement errors",
            
            "that depart from normality."
            
          ),
          
          plot_points = mu
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 15: RAYLEIGH DISTRIBUTION
    # ========================================================
    
    if (selected == "rayleigh") {
      
      sigma <- input$rayleigh_sigma
      
      validate(
        
        need(
          positive_number(sigma),
          "Scale must be positive."
        )
        
      )
      
      return(
        
        make_model(
          
          name = "Rayleigh Distribution",
          
          parameters = paste("sigma =", sigma),
          
          density = function(x) drayleigh(x, sigma),
          
          cdf = function(x) prayleigh(x, sigma),
          
          upper = function(x) {
            
            prayleigh(x, sigma, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qrayleigh(p, sigma),
          
          random = function(n) rrayleigh(n, sigma),
          
          mean = sigma * sqrt(pi / 2),
          
          variance = (2 - pi / 2) * sigma^2,
          
          mode = format_number(sigma),
          
          notation = "X\\sim\\operatorname{Rayleigh}(\\sigma)",
          
          support = "x\\geq0,\\quad\\sigma>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{x}{\\sigma^2}",
            
            "e^{-x^2/(2\\sigma^2)}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]=\\sigma\\sqrt{\\frac{\\pi}{2}}"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "\\left(2-\\frac{\\pi}{2}\\right)\\sigma^2"
            
          ),
          
          description = paste(
            
            "The Rayleigh distribution describes the magnitude",
            
            "of two independent zero-mean normal components",
            
            "with equal variance."
            
          ),
          
          parameter_notes = c(
            
            "sigma: Positive scale parameter.",
            
            "Outcomes are nonnegative.",
            
            "The distribution is a special case of the Weibull family."
            
          ),
          
          application = paste(
            
            "Applied in signal processing, reliability analysis",
            
            "and modelling magnitudes of two-dimensional errors."
            
          ),
          
          plot_points = sigma
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 16: PARETO DISTRIBUTION
    # ========================================================
    
    if (selected == "pareto") {
      
      xm <- input$pareto_xm
      
      alpha <- input$pareto_alpha
      
      validate(
        
        need(
          
          positive_number(xm) &&
            
            positive_number(alpha),
          
          "Minimum value and shape must be positive."
          
        )
        
      )
      
      mu <- if (alpha > 1) {
        
        alpha * xm / (alpha - 1)
        
      } else {
        
        Inf
        
      }
      
      variance <- if (alpha > 2) {
        
        xm^2 * alpha /
          
          ((alpha - 1)^2 * (alpha - 2))
        
      } else if (alpha > 1) {
        
        Inf
        
      } else {
        
        NA_real_
        
      }
      
      return(
        
        make_model(
          
          name = "Pareto Distribution",
          
          parameters = paste0(
            
            "xm = ", xm,
            
            ", alpha = ", alpha
            
          ),
          
          density = function(x) dpareto(x, xm, alpha),
          
          cdf = function(x) ppareto(x, xm, alpha),
          
          upper = function(x) {
            
            ppareto(x, xm, alpha, lower.tail = FALSE)
            
          },
          
          quantile = function(p) qpareto(p, xm, alpha),
          
          random = function(n) rpareto(n, xm, alpha),
          
          mean = mu,
          
          variance = variance,
          
          mode = format_number(xm),
          
          notation = "X\\sim\\operatorname{Pareto}(x_m,\\alpha)",
          
          support = "x\\geq x_m>0,\\quad\\alpha>0",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\frac{\\alpha x_m^\\alpha}",
            
            "{x^{\\alpha+1}}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]=\\frac{\\alpha x_m}{\\alpha-1}",
            
            "\\quad\\text{if }\\alpha>1"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "\\frac{x_m^2\\alpha}",
            
            "{(\\alpha-1)^2(\\alpha-2)}",
            
            "\\quad\\text{if }\\alpha>2"
            
          ),
          
          description = paste(
            
            "The Type I Pareto distribution is a positive",
            
            "heavy-tailed distribution characterised by",
            
            "power-law decay in its upper-tail probabilities."
            
          ),
          
          parameter_notes = c(
            
            "xm: Positive minimum value.",
            
            "alpha: Positive tail shape parameter.",
            
            "Finite mean requires alpha > 1.",
            
            "Finite variance requires alpha > 2."
            
          ),
          
          application = paste(
            
            "Useful for modelling extreme financial losses,",
            
            "wealth distributions and heavy-tailed operational",
            
            "risk exposures."
            
          ),
          
          plot_points = xm,
          
          moment_note = paste(
            
            "When alpha is small, extreme observations can",
            
            "dominate Monte Carlo results. Standard moment-based",
            
            "inference requires careful evaluation."
            
          )
          
        )
        
      )
      
    }
    
    
    # ========================================================
    # MODEL 17: TRIANGULAR DISTRIBUTION
    # ========================================================
    
    if (selected == "triangular") {
      
      a <- input$triangular_a
      
      b <- input$triangular_b
      
      c <- input$triangular_c
      
      validate(
        
        need(
          
          finite_number(a) &&
            
            finite_number(b) &&
            
            finite_number(c),
          
          "All three parameters must be finite."
          
        ),
        
        need(
          
          b > a && c >= a && c <= b,
          
          "Require a < b and a <= mode <= b."
          
        ),
        
        need(
          
          is.finite((b - a)^2),
          
          "The specified interval is too large."
          
        )
        
      )
      
      mu <- (a + b + c) / 3
      
      variance <- (
        
        (a - b)^2 +
          
          (a - c)^2 +
          
          (b - c)^2
        
      ) / 36
      
      return(
        
        make_model(
          
          name = "Triangular Distribution",
          
          parameters = paste0(
            
            "a = ", a,
            
            ", b = ", b,
            
            ", c = ", c
            
          ),
          
          density = function(x) dtriangular(x, a, b, c),
          
          cdf = function(x) ptriangular(x, a, b, c),
          
          upper = function(x) {
            
            ptriangular(
              
              x, a, b, c,
              
              lower.tail = FALSE
              
            )
            
          },
          
          quantile = function(p) qtriangular(p, a, b, c),
          
          random = function(n) rtriangular(n, a, b, c),
          
          mean = mu,
          
          variance = variance,
          
          mode = format_number(c),
          
          notation = "X\\sim\\operatorname{Triangular}(a,b,c)",
          
          support = "a\\leq x\\leq b,\\quad a\\leq c\\leq b",
          
          pdf_formula = paste0(
            
            "f_X(x)=\\begin{cases}",
            
            "\\frac{2(x-a)}{(b-a)(c-a)},&a\\leq x<c,\\\\[6pt]",
            
            "\\frac{2}{b-a},&x=c,\\\\[6pt]",
            
            "\\frac{2(b-x)}{(b-a)(b-c)},&c<x\\leq b,\\\\[6pt]",
            
            "0,&\\text{otherwise}",
            
            "\\end{cases}"
            
          ),
          
          mean_formula = paste0(
            
            "\\mathbb{E}[X]=\\frac{a+b+c}{3}"
            
          ),
          
          variance_formula = paste0(
            
            "\\operatorname{Var}(X)=",
            
            "\\frac{a^2+b^2+c^2-ab-ac-bc}{18}"
            
          ),
          
          description = paste(
            
            "The triangular distribution is a bounded",
            
            "continuous distribution specified by a minimum,",
            
            "maximum and most likely value."
            
          ),
          
          parameter_notes = c(
            
            "a: Minimum possible outcome.",
            
            "b: Maximum possible outcome.",
            
            "c: Most likely outcome or mode.",
            
            "When c equals an endpoint, the corresponding empty density branch is omitted."
            
          ),
          
          application = paste(
            
            "Useful in risk assessment, cost estimation and",
            
            "scenario modelling when minimum, maximum and",
            
            "most likely estimates are available."
            
          ),
          
          plot_points = c(a, c, b)
          
        )
        
      )
      
    }
    
    validate(
      
      need(FALSE, "Select a valid distribution.")
      
    )
    
  })
  
  
  # ==========================================================
  # 7. PROBABILITY EVENT SPECIFICATION
  # ==========================================================
  
  event_specification <- reactive({
    
    a <- input$bound_a
    
    b <- input$bound_b
    
    event <- input$event
    
    req(event)
    
    validate(
      
      need(
        
        finite_number(a),
        
        "Enter a valid finite probability boundary."
        
      )
      
    )
    
    if (event %in% c("between", "outside")) {
      
      validate(
        
        need(
          
          finite_number(b) && a <= b,
          
          "Upper bound must be greater than or equal to lower bound."
          
        )
        
      )
      
    }
    
    list(
      
      a = a,
      
      b = b,
      
      event = event
      
    )
    
  })
  
  
  event_membership <- function(x, spec) {
    
    a <- spec$a
    
    b <- spec$b
    
    switch(
      
      spec$event,
      
      between = x >= a & x <= b,
      
      lower = x <= a,
      
      upper = x > a,
      
      outside = x < a | x > b,
      
      exact = x == a
      
    )
    
  }
  
  
  calculate_probability <- function(model, spec) {
    
    a <- spec$a
    
    b <- spec$b
    
    if(isTRUE(model$discrete)) {
      pa <- model$density(a)
      result <- switch(spec$event, between=if(model$cdf(a)>0.5) model$upper(a)+pa-model$upper(b) else model$cdf(b)-model$cdf(a)+pa, lower=model$cdf(a), upper=model$upper(a), outside=model$cdf(a)-pa+model$upper(b), exact=pa)
      return(max(0,min(1,result)))
    }
    probability <- switch(
      
      spec$event,
      
      between = {
        
        fa <- model$cdf(a)
        
        fb <- model$cdf(b)
        
        # Use survival probabilities in the upper tail
        # to reduce cancellation error.
        
        if (fa > 0.5) {
          
          model$upper(a) - model$upper(b)
          
        } else {
          
          fb - fa
          
        }
        
      },
      
      lower = model$cdf(a),
      
      upper = model$upper(a),
      
      outside = model$cdf(a) + model$upper(b),
      
      exact = 0
      
    )
    
    max(0, min(1, probability))
    
  }
  
  
  event_notation <- function(spec) {
    
    a <- format_number(spec$a)
    
    b <- if (is.null(spec$b)) {
      
      ""
      
    } else {
      
      format_number(spec$b)
      
    }
    
    switch(
      
      spec$event,
      
      between = paste0(
        
        "P(", a, " <= X <= ", b, ")"
        
      ),
      
      lower = paste0(
        
        "P(X <= ", a, ")"
        
      ),
      
      upper = paste0(
        
        "P(X > ", a, ")"
        
      ),
      
      outside = paste0(
        
        "P(X < ", a, " or X > ", b, ")"
        
      ),
      
      exact = paste0(
        
        "P(X = ", a, ")"
        
      )
      
    )
    
  }
  
  
  event_probability <- reactive({
    
    calculate_probability(
      
      distribution_model(),
      
      event_specification()
      
    )
    
  })
  
  
  # Worked solution: shares the existing probability engine.
  output$probabilityWorking <- renderUI({
    model <- distribution_model()
    spec <- event_specification()
    a <- spec$a
    b <- spec$b
    fmt <- function(x) format(x, digits = 12, trim = TRUE)
    # Scientific notation for small nonzero probabilities.
    f <- function(x) if (x != 0 && abs(x) < 1e-8) {
      format(x, digits = 10, scientific = TRUE, trim = TRUE)
    } else fmt(x)
    fa <- model$cdf(a)
    sa <- model$upper(a)
    formula <- switch(spec$event,
                      between = if (fa > 0.5) "S(a) - S(b)" else "F(b) - F(a)",
                      lower = "F(a)", upper = "S(a) = 1 - F(a)",
                      outside = "F(a) + S(b)", exact = "P(X = a) = 0")
    evaluations <- switch(spec$event,
                          between = if (fa > 0.5) c(
                            paste0("S(", fmt(a), ") = ", f(sa)),
                            paste0("S(", fmt(b), ") = ", f(model$upper(b)))
                          ) else c(
                            paste0("F(", fmt(b), ") = ", f(model$cdf(b))),
                            paste0("F(", fmt(a), ") = ", f(fa))
                          ),
                          lower = paste0("F(", fmt(a), ") = ", f(fa)),
                          upper = c(paste0("F(", fmt(a), ") = ", f(fa)),
                                    paste0("S(", fmt(a), ") = ", f(sa))),
                          outside = c(paste0("F(", fmt(a), ") = ", f(fa)),
                                      paste0("S(", fmt(b), ") = ", f(model$upper(b)))),
                          exact = "A single point has zero probability under a continuous density.")
    arithmetic <- switch(spec$event,
                         between = if (fa > 0.5) paste(f(sa), "-", f(model$upper(b)))
                         else paste(f(model$cdf(b)), "-", f(fa)),
                         lower = f(fa), upper = f(sa),
                         outside = paste(f(fa), "+", f(model$upper(b))), exact = "0")
    if(isTRUE(model$discrete)) return(withMathJax(div(class="worked-solution",h5("Step-by-step working"),p(model$name,model$parameters),p(event_notation(spec)),equation(switch(spec$event,between="P(a\\le X\\le b)=F(b)-F(a)+p_X(a)",lower="P(X\\le a)=F(a)",upper="P(X>a)=1-F(a)",outside="P(X<a\\text{ or }X>b)=F(a)-p_X(a)+1-F(b)",exact="P(X=a)=p_X(a)")),p(paste("F(a) =",f(fa)," | P(X = a) =",f(model$density(a)))),if(spec$event %in% c("between","outside")) p(paste("F(b) =",f(model$cdf(b)))),p(paste("Final probability =",f(event_probability()),"=",format_percentage(event_probability()))))))
    normal_steps <- NULL
    if (input$distribution %in% c("normal", "standard_normal") && spec$event != "exact") {
      mu <- if (input$distribution == "normal") input$normal_mu else 0
      sigma <- if (input$distribution == "normal") input$normal_sd else 1
      bounds <- if (spec$event %in% c("between", "outside")) c(a,b) else a
      normal_steps <- tagList(
        p(strong("Standardise the boundaries")),
        p("z = (x - mu) / sigma"),
        lapply(bounds, function(x) p(paste0("z = (", fmt(x), " - (", fmt(mu), ")) / ", fmt(sigma), " = ", fmt((x-mu)/sigma)))),
        p("Evaluate the standard normal CDF at these z-scores."))
    }
    div(class = "worked-solution",
        h5("Step-by-step working"),
        p(strong("1. Model"), br(), model$name, br(), model$parameters),
        p(strong("2. Event"), br(), event_notation(spec)),
        p(strong("3. Formula"), br(), formula),
        p("F(x) = cumulative probability; S(x) = upper-tail probability."),
        normal_steps,
        p(strong("4. Evaluate the probabilities")),
        lapply(evaluations, function(x) p(class = "work-line", x)),
        if (spec$event == "between" && fa > 0.5) p("Upper-tail subtraction avoids numerical cancellation."),
        p(strong("5. Substitute and simplify")),
        p(class = "work-line", paste(arithmetic, "=", f(event_probability()))),
        p(class = "work-line", paste(f(event_probability()), "x 100 =", format_percentage(event_probability()))),
        p(class = "figure-note", "Intermediate values are rounded for display; the final result uses full numerical precision.")
    )
  })
  
  output$eventNotation <- renderText({
    
    event_notation(
      
      event_specification()
      
    )
    
  })
  
  
  output$eventProbability <- renderText({
    
    format_percentage(
      
      event_probability()
      
    )
    
  })
  
  
  # ==========================================================
  # 8. UPDATE DEFAULT BOUNDS ON MODEL SELECTION
  # ==========================================================
  
  observeEvent(list(input$distribution, input$resetBounds), {
    
    model <- distribution_model()
    
    bounds <- model$quantile(
      
      c(0.1586553, 0.8413447)
      
    )
    
    if (all(is.finite(bounds))) {
      
      updateNumericInput(
        
        session,
        
        "bound_a",
        
        value = bounds[1]
        
      )
      
      updateNumericInput(
        
        session,
        
        "bound_b",
        
        value = bounds[2]
        
      )
      
    }
    
  }, ignoreInit = TRUE)
  
  
  # ==========================================================
  # 9. QUANTILE CALCULATOR
  # ==========================================================
  
  output$quantileNotation <- renderText({
    
    paste0(
      
      "Q(",
      
      input$quantile_p,
      
      ")"
      
    )
    
  })
  
  
  output$quantileResult <- renderText({
    
    model <- distribution_model()
    
    value <- model$quantile(
      
      input$quantile_p
      
    )
    
    format_number(value, 6)
    
  })
  
  
  # ==========================================================
  # 10. STATISTICAL SUMMARY CARDS
  # ==========================================================
  
  output$meanValue <- renderText({
    
    model <- distribution_model()
    
    format_number(model$mean)
    
  })
  
  
  output$varianceValue <- renderText({
    
    model <- distribution_model()
    
    format_number(model$variance)
    
  })
  
  
  output$sdValue <- renderText({
    
    model <- distribution_model()
    
    format_number(
      
      sqrt(model$variance)
      
    )
    
  })
  
  
  output$modeValue <- renderText({
    
    distribution_model()$mode
    
  })
  
  
  # ==========================================================
  # 11. GRAPH WINDOW
  #
  # Infinite distributions are displayed over a central
  # probability interval without altering their densities.
  # ==========================================================
  
  plot_window <- reactive({
    
    model <- distribution_model()
    
    coverage <- input$plot_coverage
    
    if(isTRUE(model$discrete)) {
      limits <- model$quantile(c((1-coverage)/2,1-(1-coverage)/2))
      validate(need(all(is.finite(limits)),"Unable to construct a finite plot window."))
      return(limits)
    }
    tail_probability <- (1 - coverage) / 2
    
    limits <- model$quantile(
      
      c(
        
        tail_probability,
        
        1 - tail_probability
        
      )
      
    )
    
    validate(
      
      need(
        
        all(is.finite(limits)) &&
          
          limits[2] > limits[1],
        
        "Unable to construct a finite plotting interval."
        
      )
      
    )
    
    limits
    
  })
  
  
  # ==========================================================
  # 12. NUMERICAL DISTRIBUTION DATA
  # ==========================================================
  
  discrete_grid <- function(m, limits) {
    if(!is.null(m$points)) return(m$points[m$points>=limits[1]&m$points<=limits[2]])
    validate(need(diff(limits)<=5000,"Plot window exceeds 5,001 integer outcomes; reduce coverage or model spread."))
    seq(ceiling(limits[1]),floor(limits[2]))
  }
  discrete_comparison <- function(m, values, limits, spec=NULL) {
    x <- discrete_grid(m,limits); emp <- tabulate(match(values,x),nbins=length(x))/length(values)
    df <- data.frame(x=x,theory=m$density(x),emp=emp)
    df$event <- if(is.null(spec)) FALSE else event_membership(x,spec)
    ggplot(df,aes(x=x)) + geom_col(aes(y=emp,fill="Empirical"),alpha=.7,width=if(length(x)>1) .75*min(diff(x)) else .75) + geom_point(aes(y=theory,colour="Theoretical"),size=2) + geom_point(data=df[df$event,,drop=FALSE],aes(y=theory),colour=TEAL,shape=21,size=3,stroke=1.2) + scale_fill_manual(values=c(Empirical=BLUE)) + scale_colour_manual(values=c(Theoretical=GOLD)) + labs(title="Empirical and theoretical probability mass",subtitle=m$name,x="Outcome",y="Probability",caption="Bars use the full simulated sample as denominator; teal rings identify selected event outcomes.") + academic_theme()
  }
  distribution_data <- reactive({
    
    model <- distribution_model()
    
    limits <- plot_window()
    if(isTRUE(model$discrete)) { x<-discrete_grid(model,limits);return(data.frame(x=x,density=model$density(x),cumulative=model$cdf(x),upper_tail=model$upper(x))) }
    x <- seq(
      
      limits[1],
      
      limits[2],
      
      length.out = 1200
      
    )
    
    # Add quantile-based points to improve resolution
    # near sharp density peaks and heavy tails.
    
    probabilities <- seq(
      
      (1 - input$plot_coverage) / 2,
      
      1 - (1 - input$plot_coverage) / 2,
      
      length.out = 600
      
    )
    
    extra_points <- model$quantile(
      
      probabilities
      
    )
    
    special_points <- model$plot_points
    
    special_points <- special_points[
      
      is.finite(special_points) &
        
        special_points >= limits[1] &
        
        special_points <= limits[2]
      
    ]
    
    x <- sort(
      
      unique(
        
        c(x, extra_points, special_points)
        
      )
      
    )
    
    x <- x[
      
      is.finite(x) &
        
        x >= limits[1] &
        
        x <= limits[2]
      
    ]
    
    density <- model$density(x)
    
    data.frame(
      
      x = x,
      
      density = density,
      
      cumulative = model$cdf(x),
      
      upper_tail = model$upper(x)
      
    )
    
  })
  
  
  # ==========================================================
  # 13. ACADEMIC GGPLOT THEME
  # ==========================================================
  
  academic_theme <- function() {
    
    theme_minimal(base_size = 13) +
      
      theme(
        
        plot.title = element_text(
          
          face = "bold",
          
          size = 17,
          
          colour = NAVY
          
        ),
        
        plot.subtitle = element_text(
          
          size = 11,
          
          colour = SLATE,
          
          margin = margin(b = 15)
          
        ),
        
        axis.title = element_text(
          
          face = "bold",
          
          colour = INK,
          
          size = 11
          
        ),
        
        axis.text = element_text(
          
          colour = SLATE,
          
          size = 10
          
        ),
        
        panel.grid.minor = element_blank(),
        
        panel.grid.major.x = element_blank(),
        
        panel.grid.major.y = element_line(
          
          colour = "#E2E8F0",
          
          size = 0.4
          
        ),
        
        legend.position = "bottom",
        
        legend.title = element_blank(),
        
        legend.text = element_text(size = 10),
        
        plot.caption = element_text(
          
          colour = SLATE,
          
          size = 9,
          
          hjust = 0,
          
          margin = margin(t = 14)
          
        ),
        
        plot.background = element_rect(
          
          fill = WHITE,
          
          colour = NA
          
        ),
        
        plot.margin = margin(
          
          15, 20, 15, 15
          
        )
        
      )
    
  }
  
  
  # ==========================================================
  # 14. SHADED PROBABILITY INTERVALS
  # ==========================================================
  
  event_intervals <- function(spec, limits) {
    
    left <- limits[1]
    
    right <- limits[2]
    
    a <- spec$a
    
    b <- spec$b
    
    intervals <- switch(
      
      spec$event,
      
      between = list(c(a, b)),
      
      lower = list(c(-Inf, a)),
      
      upper = list(c(a, Inf)),
      
      outside = list(c(-Inf, a), c(b, Inf)),
      
      exact = list()
      
    )
    
    clipped <- lapply(
      
      intervals,
      
      function(z) {
        
        c(
          
          max(left, z[1]),
          
          min(right, z[2])
          
        )
        
      }
      
    )
    
    Filter(
      
      function(z) {
        
        all(is.finite(z)) && z[2] > z[1]
        
      },
      
      clipped
      
    )
    
  }
  
  
  # ==========================================================
  # 15. PROBABILITY DENSITY GRAPH
  # ==========================================================
  
  density_plot <- reactive({
    
    model <- distribution_model()
    
    df <- distribution_data()
    
    limits <- plot_window()
    
    spec <- event_specification()
    if(isTRUE(model$discrete)) {
      df$event<-event_membership(df$x,spec)
      return(ggplot(df,aes(x=x,y=density,fill=event))+geom_col(width=if(nrow(df)>1).75*min(diff(df$x)) else .75)+scale_fill_manual(values=c("TRUE"=TEAL,"FALSE"=BLUE),guide="none")+scale_y_continuous(labels=percentage_axis)+labs(title="Probability Mass Function",subtitle=paste(model$name,model$parameters,sep=" | "),x="Outcome (x)",y="Probability P(X = x)",caption="Teal bars identify the selected event. Full distribution used for probability calculations.")+academic_theme())
    }
    df <- df[
      
      is.finite(df$density),
      
      ,
      
      drop = FALSE
      
    ]
    
    validate(
      
      need(
        
        nrow(df) > 1,
        
        "Insufficient finite density values for plotting."
        
      )
      
    )
    
    graph <- ggplot(
      
      df,
      
      aes(x = x, y = density)
      
    )
    
    intervals <- event_intervals(
      
      spec,
      
      limits
      
    )
    
    if (length(intervals) > 0) {
      
      for (interval in intervals) {
        
        inside <- df$x[
          
          df$x >= interval[1] &
            
            df$x <= interval[2]
          
        ]
        
        shaded_x <- sort(
          
          unique(
            
            c(
              
              interval[1],
              
              inside,
              
              seq(
                
                interval[1],
                
                interval[2],
                
                length.out = 300
                
              ),
              
              interval[2]
              
            )
            
          )
          
        )
        
        shaded_data <- data.frame(
          
          x = shaded_x,
          
          density = model$density(shaded_x)
          
        )
        
        shaded_data <- shaded_data[
          
          is.finite(shaded_data$density),
          
          ,
          
          drop = FALSE
          
        ]
        
        graph <- graph +
          
          geom_area(
            
            data = shaded_data,
            
            aes(x = x, y = density),
            
            fill = BLUE,
            
            alpha = 0.27
            
          )
        
      }
      
    }
    
    
    # Main density curve
    
    graph <- graph +
      
      geom_line(
        
        colour = BLUE,
        
        size = 1.1
        
      ) +
      
      scale_y_continuous(
        
        expand = c(0, 0.05)
        
      ) +
      
      labs(
        
        title = "Probability Density Function",
        
        subtitle = paste(
          
          model$name,
          
          "|",
          
          model$parameters
          
        ),
        
        x = "Continuous random variable (x)",
        
        y = "Probability density, f(x)",
        
        caption = paste(
          
          "Figure 1. Theoretical density and selected probability region.",
          
          "Ebuka Emmanuel Ajaegbu."
          
        )
        
      ) +
      
      academic_theme()
    
    
    # Expected value reference
    
    if (
      
      isTRUE(input$showMean) &&
      
      is.finite(model$mean) &&
      
      model$mean >= limits[1] &&
      
      model$mean <= limits[2]
      
    ) {
      
      graph <- graph +
        
        geom_vline(
          
          aes(
            
            xintercept = model$mean,
            
            colour = "Expected value"
            
          ),
          
          linetype = "dashed",
          
          size = 0.8
          
        )
      
    }
    
    
    # Median reference
    
    median <- model$quantile(0.5)
    
    if (
      
      isTRUE(input$showMedian) &&
      
      is.finite(median) &&
      
      median >= limits[1] &&
      
      median <= limits[2]
      
    ) {
      
      graph <- graph +
        
        geom_vline(
          
          aes(
            
            xintercept = median,
            
            colour = "Median"
            
          ),
          
          linetype = "dotdash",
          
          size = 0.8
          
        )
      
    }
    
    
    # Event boundaries
    
    if (isTRUE(input$showBounds)) {
      
      bounds <- if (
        
        spec$event %in% c("between", "outside")
        
      ) {
        
        c(spec$a, spec$b)
        
      } else {
        
        spec$a
        
      }
      
      bounds <- bounds[
        
        bounds >= limits[1] &
          
          bounds <= limits[2]
        
      ]
      
      if (length(bounds) > 0) {
        
        boundary_data <- data.frame(
          
          boundary = bounds
          
        )
        
        graph <- graph +
          
          geom_vline(
            
            data = boundary_data,
            
            aes(
              
              xintercept = boundary,
              
              colour = "Event boundary"
              
            ),
            
            linetype = "dotted",
            
            size = 0.75
            
          )
        
      }
      
    }
    
    
    graph +
      
      scale_colour_manual(
        
        values = c(
          
          "Expected value" = GOLD,
          
          "Median" = TEAL,
          
          "Event boundary" = NAVY
          
        )
        
      ) +
      
      coord_cartesian(
        
        xlim = limits
        
      )
    
  })
  
  
  output$densityPlot <- renderPlot({
    
    print(
      
      density_plot()
      
    )
    
  })
  
  
  # ==========================================================
  # 16. CUMULATIVE DISTRIBUTION GRAPH
  # ==========================================================
  
  output$cdfPlot <- renderPlot({
    
    model <- distribution_model()
    
    df <- distribution_data()
    
    limits <- plot_window()
    
    spec <- event_specification()
    
    target <- spec$a
    if(isTRUE(model$discrete)) {
      d<-data.frame(x=df$x,y=df$cumulative)
      return(print(ggplot(d,aes(x=x,y=y))+geom_step(colour=TEAL,size=1)+geom_point(colour=TEAL,size=2)+scale_y_continuous(labels=percentage_axis,limits=c(0,1))+labs(title="Cumulative Distribution Function",subtitle=model$name,x="Outcome",y="P(X <= x)")+academic_theme()))
    }
    probability <- model$cdf(target)
    
    graph <- ggplot(
      
      df,
      
      aes(
        
        x = x,
        
        y = cumulative
        
      )
      
    ) +
      
      geom_line(
        
        colour = TEAL,
        
        size = 1.2
        
      ) +
      
      scale_y_continuous(
        
        breaks = seq(0, 1, 0.25),
        
        labels = percentage_axis,
        
        limits = c(0, 1)
        
      ) +
      
      labs(
        
        title = "Cumulative Distribution Function",
        
        subtitle = paste(
          
          model$name,
          
          "|",
          
          model$parameters
          
        ),
        
        x = "Continuous random variable (x)",
        
        y = "Cumulative probability, F(x)",
        
        caption = paste(
          
          "Figure 2. The cumulative probability function",
          
          "is evaluated over a finite plotting window."
          
        )
        
      ) +
      
      academic_theme()
    
    
    if (
      
      target >= limits[1] &&
      
      target <= limits[2]
      
    ) {
      
      graph <- graph +
        
        annotate(
          
          "segment",
          
          x = target,
          
          xend = target,
          
          y = 0,
          
          yend = probability,
          
          colour = GOLD,
          
          linetype = "dashed"
          
        ) +
        
        annotate(
          
          "segment",
          
          x = limits[1],
          
          xend = target,
          
          y = probability,
          
          yend = probability,
          
          colour = GOLD,
          
          linetype = "dashed"
          
        ) +
        
        annotate(
          
          "point",
          
          x = target,
          
          y = probability,
          
          colour = GOLD,
          
          size = 3.5
          
        )
      
    }
    
    print(graph)
    
  })
  
  
  # ==========================================================
  # 17. STATISTICAL INTERPRETATION
  # ==========================================================
  
  output$interpretation <- renderUI({
    
    model <- distribution_model()
    
    spec <- event_specification()
    
    limits <- plot_window()
    
    probability <- event_probability()
    
    if(isTRUE(model$discrete)) return(tagList(p(strong(model$name)," | ",model$parameters),p(model$description),p(strong("Selected event: "),event_notation(spec)," = ",format_percentage(probability)),p("Unlike continuous densities, each discrete bar is an individual outcome probability. The graph may omit tail outcomes, but calculations use the full model.")))
    displayed_mass <- model$cdf(limits[2]) -
      
      model$cdf(limits[1])
    
    tagList(
      
      p(
        
        strong("Selected model: "),
        
        model$name
        
      ),
      
      p(
        
        strong("Model parameters: "),
        
        model$parameters
        
      ),
      
      p(
        
        strong("Distributional description: "),
        
        model$description
        
      ),
      
      p(
        
        strong("Expected value: "),
        
        format_number(model$mean)
        
      ),
      
      p(
        
        strong("Variance: "),
        
        format_number(model$variance)
        
      ),
      
      p(
        
        strong("Standard deviation: "),
        
        format_number(sqrt(model$variance))
        
      ),
      
      p(
        
        strong("Median: "),
        
        format_number(model$quantile(0.5))
        
      ),
      
      p(
        
        strong("Selected probability: "),
        
        paste(
          
          event_notation(spec),
          
          "=",
          
          format_percentage(probability)
          
        )
        
      ),
      
      if (spec$event == "exact") {
        
        p(
          
          paste(
            
            "For an absolutely continuous random variable,",
            
            "the probability of any individual point is zero,",
            
            "regardless of the density height at that point."
            
          )
          
        )
        
      } else {
        
        p(
          
          paste(
            
            "The shaded region represents the portion of the",
            
            "selected probability event visible within the graph.",
            
            "The reported probability uses the entire distribution."
            
          )
          
        )
        
      },
      
      p(
        
        strong("Displayed probability mass: "),
        
        format_percentage(displayed_mass)
        
      ),
      
      if (!is.null(model$moment_note)) {
        
        p(
          
          strong("Moment considerations: "),
          
          model$moment_note
          
        )
        
      },
      
      hr(),
      
      p(
        
        strong("Practical statistical application: "),
        
        model$application
        
      ),
      
      p(
        
        style = "font-size:11px;color:#64748B;",
        
        paste(
          
          "The model parameters are assumptions specified by the user.",
          
          "The application does not estimate parameters from observed data."
          
        )
        
      )
      
    )
    
  })
  
  
  # ==========================================================
  # 18. CUMULATIVE PROBABILITY INTERPRETATION
  # ==========================================================
  
  output$cdfInterpretation <- renderUI({
    
    model <- distribution_model()
    
    target <- event_specification()$a
    
    tagList(
      
      p(
        
        strong("Selected threshold: "),
        
        format_number(target)
        
      ),
      
      p(
        
        strong("Cumulative probability: "),
        
        paste0(
          
          "P(X <= ",
          
          target,
          
          ") = ",
          
          format_percentage(
            
            model$cdf(target)
            
          )
          
        )
        
      ),
      
      p(
        
        strong("Upper-tail probability: "),
        
        paste0(
          
          "P(X > ",
          
          target,
          
          ") = ",
          
          format_percentage(
            
            model$upper(target)
            
          )
          
        )
        
      ),
      
      p(
        
        strong("Median: "),
        
        format_number(
          
          model$quantile(0.5)
          
        )
        
      ),
      
      p(
        
        strong("Central 95% probability interval: "),
        
        paste0(
          
          "[",
          
          format_number(model$quantile(0.025)),
          
          ", ",
          
          format_number(model$quantile(0.975)),
          
          "]"
          
        )
        
      ),
      
      p(
        
        style = "font-size:11px;color:#64748B;",
        
        paste(
          
          "This is a probability interval for individual",
          
          "observations under the specified distribution.",
          
          "It is not automatically a confidence interval",
          
          "for an unknown population parameter."
          
        )
        
      )
      
    )
    
  })
  
  
  # ==========================================================
  # 19. PROBABILITY DATA TABLE
  # ==========================================================
  
  table_data <- reactive({
    
    model <- distribution_model()
    
    limits <- plot_window()
    
    if(isTRUE(model$discrete)) return(distribution_data())
    x <- seq(
      
      limits[1],
      
      limits[2],
      
      length.out = 201
      
    )
    
    data.frame(
      
      x = x,
      
      density = model$density(x),
      
      cumulative = model$cdf(x),
      
      upper_tail = model$upper(x)
      
    )
    
  })
  
  
  output$probabilityTable <- renderTable({
    
    df <- table_data()
    
    data.frame(
      
      "Outcome (x)" = formatC(
        
        df$x,
        
        digits = 7,
        
        format = "g"
        
      ),
      
      "Mass or density" = formatC(
        
        df$density,
        
        digits = 8,
        
        format = "g"
        
      ),
      
      "Cumulative F(x)" = sprintf(
        
        "%.8f",
        
        df$cumulative
        
      ),
      
      "Upper-tail probability" = sprintf(
        
        "%.8f",
        
        df$upper_tail
        
      ),
      
      check.names = FALSE
      
    )
    
  },
  
  striped = TRUE,
  
  bordered = FALSE,
  
  hover = TRUE,
  
  rownames = FALSE,
  
  width = "100%"
  
  )
  
  
  # ==========================================================
  # 20. QUANTILE TABLE
  # ==========================================================
  
  output$quantileTable <- renderTable({
    
    model <- distribution_model()
    
    probabilities <- c(
      
      0.01,
      
      0.025,
      
      0.05,
      
      0.10,
      
      0.25,
      
      0.50,
      
      0.75,
      
      0.90,
      
      0.95,
      
      0.975,
      
      0.99
      
    )
    
    data.frame(
      
      "Cumulative Probability" = sprintf(
        
        "%.1f%%",
        
        probabilities * 100
        
      ),
      
      "Quantile" = vapply(
        
        model$quantile(probabilities),
        
        format_number,
        
        character(1),
        
        digits = 7
        
      ),
      
      check.names = FALSE
      
    )
    
  },
  
  striped = TRUE,
  
  hover = TRUE,
  
  rownames = FALSE,
  
  width = "100%"
  
  )
  
  
  # ==========================================================
  # 21. DISTRIBUTION VALIDATION
  # ==========================================================
  
  output$validation <- renderText({
    
    model <- distribution_model()
    
    limits <- plot_window()
    
    displayed_mass <- model$cdf(limits[2])-model$cdf(limits[1])+if(isTRUE(model$discrete)) model$density(limits[1]) else 0
    omitted_mass <- 1-displayed_mass
    
    paste0(
      
      "Displayed range: [",
      
      format_number(limits[1]),
      
      ", ",
      
      format_number(limits[2]),
      
      "] | Probability coverage: ",
      
      format_percentage(displayed_mass),
      
      " | Omitted mass: ",
      
      format_percentage(omitted_mass),
      
      " | Total probability: ",
      
      sprintf("%.8f", displayed_mass + omitted_mass)
      
    )
    
  })
  
  
  # ==========================================================
  # 22. MATHEMATICAL FOUNDATIONS
  # ==========================================================
  
  detailed_reference <- list(
    normal = list(cdf="F(x)=\\Phi((x-\\mu)/\\sigma)", quantile="Q(p)=\\mu+\\sigma\\Phi^{-1}(p)", derivation="X=\\mu+\\sigma Z,\\quad Z\\sim\\mathcal N(0,1)", explanation="Standardisation reduces any Normal probability to the standard Normal CDF. By linearity of expectation and the variance scaling rule, E[X]=mu and Var(X)=sigma squared. The Gaussian integral supplies the normalising constant."),
    standard_normal = list(cdf="\\Phi(z)=\\frac12[1+\\operatorname{erf}(z/\\sqrt2)]", quantile="Q(p)=\\Phi^{-1}(p)", derivation="\\int_{-\\infty}^{\\infty}e^{-z^2/2}\\,dz=\\sqrt{2\\pi}", explanation="Symmetry gives mean zero; integration by parts gives second moment one. The CDF and inverse generally require numerical evaluation."),
    student_t = list(cdf="F(t)=\\frac12+\\frac{\\operatorname{sgn}(t)}2 I_{t^2/(\\nu+t^2)}(1/2,\\nu/2)", quantile="Q(p)=t_\\nu^{-1}(p)", derivation="T=Z/\\sqrt{V/\\nu},\\quad Z\\perp V,\\ V\\sim\\chi^2_\\nu", explanation="The independent Normal and chi-square representation explains heavy tails. Symmetry yields mean zero only when the absolute first moment exists; the inverse chi-square moment gives variance nu/(nu-2)."),
    chisquare = list(cdf="F(x)=P(\\nu/2,x/2)", quantile="Q(p)=2P^{-1}(\\nu/2,p)", derivation="X\\sim\\operatorname{Gamma}(\\nu/2,\\text{rate}=1/2)", explanation="For integer degrees of freedom, sum independent squared standard Normals. Gamma moments give mean nu and variance 2nu; the Gamma representation also extends to positive noninteger degrees of freedom."),
    f_distribution = list(cdf="F(x)=I_{\\nu_1x/(\\nu_1x+\\nu_2)}(\\nu_1/2,\\nu_2/2)", quantile="Q(p)=\\frac{\\nu_2 u}{\\nu_1(1-u)},\\quad u=I^{-1}_p(\\nu_1/2,\\nu_2/2)", derivation="X=\\frac{U/\\nu_1}{V/\\nu_2},\\quad U\\perp V", explanation="U and V are independent chi-square variables with the indicated degrees of freedom. Inverse moments of V determine whether the mean and variance exist."),
    uniform = list(cdf="F(x)=(x-a)/(b-a),\\quad a\\le x\\le b", quantile="Q(p)=a+(b-a)p", derivation="\\mathbb E[X^j]=\\frac{b^{j+1}-a^{j+1}}{(j+1)(b-a)},\\quad j=1,2", explanation="Integrate x and x squared against the constant density. Subtract the squared mean from the second moment to obtain (b-a)^2/12."),
    exponential = list(cdf="F(x)=1-e^{-\\lambda x},\\quad x\\ge0", quantile="Q(p)=-\\log(1-p)/\\lambda", derivation="P(X>s+t\\mid X>s)=e^{-\\lambda t},\\quad s,t\\ge0", explanation="Integrating the density gives the CDF; solving it for x gives the quantile. Integration by parts gives E[X]=1/lambda and E[X^2]=2/lambda^2. The memoryless property follows from the survival function."),
    gamma = list(cdf="F(x)=P(\\alpha,\\beta x)", quantile="Q(p)=P^{-1}(\\alpha,p)/\\beta", derivation="\\mathbb E[X^j]=\\frac{\\Gamma(\\alpha+j)}{\\beta^j\\Gamma(\\alpha)}", explanation="Substitute u=beta*x in the moment integral. The identity Gamma(alpha+1)=alpha*Gamma(alpha) gives the first two moments and hence the variance."),
    beta = list(cdf="F(x)=I_x(\\alpha,\\beta)", quantile="Q(p)=I^{-1}_p(\\alpha,\\beta)", derivation="\\mathbb E[X^j]=\\frac{B(\\alpha+j,\\beta)}{B(\\alpha,\\beta)}", explanation="The beta integral normalises the density. The beta-function ratio for j=1 and j=2 yields the mean and variance. Shape parameters below one can create singular endpoint densities."),
    weibull = list(cdf="F(x)=1-e^{-(x/\\lambda)^k}", quantile="Q(p)=\\lambda[-\\log(1-p)]^{1/k}", derivation="\\mathbb E[X^j]=\\lambda^j\\Gamma(1+j/k),\\quad j\\ge0", explanation="The transformation (X/lambda)^k has unit-rate Exponential distribution. Its moments give the Weibull moments. The hazard is k/lambda times (x/lambda)^(k-1)."),
    lognormal = list(cdf="F(x)=\\Phi((\\log x-\\mu)/\\sigma)", quantile="Q(p)=\\exp[\\mu+\\sigma\\Phi^{-1}(p)]", derivation="\\mathbb E[X^j]=e^{j\\mu+j^2\\sigma^2/2}", explanation="Write X=exp(Y) with Y Normal. The Normal moment-generating function evaluated at j gives the raw moments of X. The log-scale parameters must not be confused with original-scale moments."),
    cauchy = list(cdf="F(x)=\\frac12+\\frac1\\pi\\arctan((x-x_0)/\\gamma)", quantile="Q(p)=x_0+\\gamma\\tan[\\pi(p-1/2)]", derivation="f_X(x)\\propto |x|^{-2}\\quad (|x|\\to\\infty)", explanation="The antiderivative of 1/(1+z^2) is arctangent. The first absolute moment diverges, so symmetry does not justify assigning a mean of x0. Variance is undefined."),
    logistic = list(cdf="F(x)=[1+e^{-(x-\\mu)/s}]^{-1}", quantile="Q(p)=\\mu+s\\log[p/(1-p)]", derivation="X=\\mu+s\\log[U/(1-U)],\\quad U\\sim U(0,1)", explanation="Differentiating the sigmoid gives the density. The inverse-transform representation gives a direct simulation method; symmetry gives the mean and the logit integral gives variance pi squared times s squared divided by three."),
    laplace = list(cdf="F(x)=\\begin{cases}\\frac12e^{(x-\\mu)/b}&x<\\mu\\\\1-\\frac12e^{-(x-\\mu)/b}&x\\ge\\mu\\end{cases}", quantile="Q(p)=\\begin{cases}\\mu+b\\log(2p)&p<1/2\\\\\\mu-b\\log(2(1-p))&p\\ge1/2\\end{cases}", derivation="|X-\\mu|\\sim\\operatorname{Exp}(1/b)", explanation="Integrate the two exponential branches separately. Symmetry gives mean mu, and the second moment of the absolute deviation gives variance 2b squared."),
    rayleigh = list(cdf="F(x)=1-e^{-x^2/(2\\sigma^2)},\\quad x\\ge0", quantile="Q(p)=\\sigma\\sqrt{-2\\log(1-p)}", derivation="\\mathbb E[X^j]=\\sigma^j2^{j/2}\\Gamma(1+j/2)", explanation="The transformation X squared divided by 2sigma squared is unit-rate Exponential. This yields the moments and the inverse CDF."),
    pareto = list(cdf="F(x)=1-(x_m/x)^\\alpha,\\quad x\\ge x_m", quantile="Q(p)=x_m(1-p)^{-1/\\alpha}", derivation="\\mathbb E[X^j]=\\frac{\\alpha x_m^j}{\\alpha-j},\\quad 0<j<\\alpha", explanation="Integrate the power-law density multiplied by x^j. The integral converges only when j is below alpha. This explains the existence thresholds for mean and variance."),
    triangular = list(cdf="F(x)=\\begin{cases}(x-a)^2/[(b-a)(c-a)]&a\\le x<c\\\\1-(b-x)^2/[(b-a)(b-c)]&c\\le x\\le b\\end{cases}", quantile="Q(p)=\\begin{cases}a+\\sqrt{p(b-a)(c-a)}&p<(c-a)/(b-a)\\\\b-\\sqrt{(1-p)(b-a)(b-c)}&\\text{otherwise}\\end{cases}", derivation="\\mathbb E[X^j]=\\int_a^c x^j f(x)\\,dx+\\int_c^b x^j f(x)\\,dx", explanation="Integrate each linear density branch separately for the CDF and moments. Invert the quadratic branches for the quantile. When the mode equals an endpoint, omit the zero-width branch; use F(a)=0 and F(b)=1.")
  )
  output$methodology <- renderUI({
    model <- distribution_model()
    if(isTRUE(model$discrete)) return(withMathJax(div(class="math-document",h2(model$name),p(model$description),h4("01. Parameters and support"),p(model$parameters),equation(model$support),h4("02. Probability mass function"),equation(model$pdf_formula),equation("\\sum_x p_X(x)=1,\\quad p_X(x)\\ge0"),h4("03. Mathematical moments"),equation("\\mathbb E[X]=\\sum_x xp_X(x)"),equation(model$mean_formula),p(paste("Expected value:",format_number(model$mean))),equation("\\operatorname{Var}(X)=\\sum_x(x-\\mu)^2p_X(x)"),equation(model$variance_formula),p(paste("Variance:",format_number(model$variance),"| Mode:",model$mode)),h4("04. Cumulative distribution and quantiles"),equation("F(t)=\\sum_{x\\le t}p_X(x)"),equation("Q(p)=\\inf\\{x:F(x)\\ge p\\}"),h4("05. Probability events"),equation("P(a\\le X\\le b)=F(b)-F(a)+p_X(a)"),equation("P(X=a)=p_X(a)"),h4("06. Sampling and Monte Carlo"),equation("\\operatorname{Var}(\\bar X)=\\sigma^2/n"),p("The sample mean has a discrete sampling distribution for finite samples; a Normal approximation may be appropriate for large samples with finite positive variance."),equation("\\hat p=B^{-1}\\sum_{b=1}^B\\mathbf 1\\{X_b\\in A\\}"),p("Repeated simulation estimates the variability of sample statistics and event probabilities. Use R Code to reproduce experiments."))))
    
    withMathJax(
      
      tagList(
        
        # Mathematical title
        
        div(
          
          class = "math-heading",
          
          div(
            
            class = "section-label",
            
            "Mathematical statistics / Distribution reference"
            
          ),
          
          h2(model$name),
          
          p(
            
            "Definition, mathematical specification and distributional properties."
            
          ),
          
          equation(model$notation)
          
        ),
        
        
        # Definition
        
        div(
          
          class = "math-section",
          
          h4("01. Definition"),
          
          p(model$description)
          
        ),
        
        
        # Parameters and support
        
        div(
          
          class = "math-section",
          
          h4("02. Parameters and Support"),
          
          equation(model$support),
          
          tags$ul(
            
            lapply(
              
              model$parameter_notes,
              
              function(x) tags$li(x)
              
            )
            
          ),
          
          div(
            
            class = "figure-note",
            
            strong("Current parameter specification: "),
            
            model$parameters
            
          )
          
        ),
        
        
        # Probability density function
        
        div(
          
          class = "math-section",
          
          h4("03. Probability Density Function"),
          
          equation(model$pdf_formula),
          
          p(
            
            paste(
              
              "The probability density function describes",
              
              "the distribution of probability over the",
              
              "continuous support of the random variable."
              
            )
            
          ),
          
          equation(
            
            "f_X(x)\\geq0"
            
          ),
          
          equation(
            
            "\\int_{-\\infty}^{\\infty}f_X(x)\\,dx=1"
            
          ),
          
          p(
            
            "The displayed distribution-specific density formula applies on its stated support and is zero outside that support."
            
          )
          
        ),
        
        
        # Distributional properties
        
        div(
          
          class = "math-section",
          
          h4("04. Distributional Properties"),
          
          fluidRow(
            
            column(
              
              6,
              
              div(
                
                class = "property-card",
                
                h5("Expected Value"),
                
                equation(model$mean_formula),
                
                div(
                  
                  class = "property-value",
                  
                  format_number(model$mean)
                  
                )
                
              )
              
            ),
            
            column(
              
              6,
              
              div(
                
                class = "property-card",
                
                h5("Variance"),
                
                equation(model$variance_formula),
                
                div(
                  
                  class = "property-value",
                  
                  format_number(model$variance)
                  
                )
                
              )
              
            )
            
          ),
          
          fluidRow(
            
            column(
              
              6,
              
              div(
                
                class = "property-card",
                
                h5("Standard Deviation"),
                
                equation(
                  
                  "\\sigma_X=\\sqrt{\\operatorname{Var}(X)}"
                  
                ),
                
                div(
                  
                  class = "property-value",
                  
                  format_number(
                    
                    sqrt(model$variance)
                    
                  )
                  
                )
                
              )
              
            ),
            
            column(
              
              6,
              
              div(
                
                class = "property-card",
                
                h5("Median"),
                
                equation(
                  
                  "m=F_X^{-1}(0.5)"
                  
                ),
                
                div(
                  
                  class = "property-value",
                  
                  format_number(
                    
                    model$quantile(0.5)
                    
                  )
                  
                )
                
              )
              
            )
            
          ),
          
          p(
            
            paste(
              
              "Expected value and variance describe the",
              
              "location and dispersion of a distribution",
              
              "when the corresponding moments exist."
              
            )
            
          ),
          
          if (!is.null(model$moment_note)) {
            
            div(
              
              class = "figure-note",
              
              model$moment_note
              
            )
            
          }
          
        ),
        
        
        div(class="math-section",
            h4("Distribution-specific CDF, quantile and derivation"),
            p("The following expressions apply on the stated support. Outside a bounded support the CDF is zero below it and one above it. Quantile probabilities satisfy 0 < p < 1."),
            h5("Cumulative distribution"), equation(detailed_reference[[input$distribution]]$cdf),
            h5("Inverse distribution"), equation(detailed_reference[[input$distribution]]$quantile),
            h5("Derivation and structural relationships"), equation(detailed_reference[[input$distribution]]$derivation),
            p(detailed_reference[[input$distribution]]$explanation),
            p(class="figure-note", "Phi denotes the standard Normal CDF; P(a,z) is the regularised lower incomplete gamma function; I_x(a,b) is the regularised incomplete beta function. Inverses are with respect to the argument representing cumulative probability or the integration limit, as appropriate."),
            h5("Numerical check using the current model"),
            p(paste("At the median x =", format_number(model$quantile(.5), 7), ", the CDF is", format_number(model$cdf(model$quantile(.5)), 7))),
            h5("Sampling implications"),
            equation("\\operatorname{Var}(\\bar X)=\\sigma^2/n"),
            p("For independent identically distributed observations with finite variance, the sample mean has variance sigma squared divided by n. The classical CLT requires finite positive variance; it does not imply that the population is Normal."),
            p("For Normal populations, the sample mean is exactly Normal and the sample variance has a scaled chi-square distribution. For other populations the variance and median sampling distributions generally depend on the population shape.")),
        
        # General mathematical moments
        
        div(
          
          class = "math-section",
          
          h4("05. Mathematical Moments"),
          
          equation(
            
            paste0(
              
              "\\mathbb{E}[X]=",
              
              "\\int_{-\\infty}^{\\infty}x f_X(x)\\,dx"
              
            )
            
          ),
          
          equation(
            
            paste0(
              
              "\\operatorname{Var}(X)=",
              
              "\\mathbb{E}[X^2]-(\\mathbb{E}[X])^2"
              
            )
            
          ),
          
          p(
            
            paste(
              
              "These expressions require appropriate moment",
              
              "existence conditions. The variance identity",
              
              "requires a finite second moment."
              
            )
            
          )
          
        ),
        
        
        # Cumulative distribution
        
        div(
          
          class = "math-section",
          
          h4("06. Cumulative Distribution Function"),
          
          equation(
            
            paste0(
              
              "F_X(t)=P(X\\leq t)=",
              
              "\\int_{-\\infty}^{t}f_X(x)\\,dx"
              
            )
            
          ),
          
          equation(
            
            "P(X>t)=1-F_X(t)"
            
          ),
          
          p(
            
            paste(
              
              "The cumulative distribution function is",
              
              "nondecreasing and ranges from zero to one."
              
            )
            
          )
          
        ),
        
        
        # Probability calculations
        
        div(
          
          class = "math-section",
          
          h4("07. Interval and Tail Probabilities"),
          
          equation(
            
            paste0(
              
              "P(a\\leq X\\leq b)=",
              
              "\\int_a^b f_X(x)\\,dx",
              
              "=F_X(b)-F_X(a)"
              
            )
            
          ),
          
          equation(
            
            "P(X<a\\ \\text{or}\\ X>b)=F_X(a)+1-F_X(b)"
            
          ),
          
          equation(
            
            "P(X=x)=0"
            
          ),
          
          p(
            
            paste(
              
              "For absolutely continuous random variables,",
              
              "probability is represented by area under the",
              
              "density curve, not by density height."
              
            )
            
          )
          
        ),
        
        
        # Quantiles
        
        div(
          
          class = "math-section",
          
          h4("08. Quantile Function"),
          
          equation(
            
            paste0(
              
              "Q(p)=F_X^{-1}(p)",
              
              "=\\inf\\{x:F_X(x)\\geq p\\}"
              
            )
            
          ),
          
          equation(
            
            "0<p<1"
            
          ),
          
          p(
            
            paste(
              
              "A quantile identifies the value associated",
              
              "with a specified cumulative probability.",
              
              "Quantiles are fundamental to statistical",
              
              "inference and probability interval construction."
              
            )
            
          )
          
        ),
        
        
        # Monte Carlo theory
        
        div(
          
          class = "math-section",
          
          h4("09. Monte Carlo Methodology"),
          
          equation(
            
            "X_1,X_2,\\ldots,X_B\\overset{iid}{\\sim}F_X"
            
          ),
          
          equation(
            
            paste0(
              
              "\\widehat{P}(A)=",
              
              "\\frac{1}{B}\\sum_{i=1}^{B}",
              
              "\\mathbf{1}\\{X_i\\in A\\}"
              
            )
            
          ),
          
          equation(
            
            paste0(
              
              "\\widehat{\\operatorname{MCSE}}=",
              
              "\\sqrt{\\frac{\\widehat{P}(A)",
              
              "[1-\\widehat{P}(A)]}{B}}"
              
            )
            
          ),
          
          p(
            
            paste(
              
              "Monte Carlo experiments estimate probabilities",
              
              "using repeated independent observations.",
              
              "Increasing the replication count generally",
              
              "reduces Monte Carlo variability."
              
            )
            
          )
          
        ),
        
        
        # Applications
        
        div(
          
          class = "math-section",
          
          h4("10. Practical Statistical Application"),
          
          p(model$application)
          
        ),
        
        
        # Model limitations
        
        div(
          
          class = "math-section",
          
          h4("11. Model Limitations"),
          
          tags$ul(
            
            tags$li(
              
              "All probabilities depend on the selected model and parameters."
              
            ),
            
            tags$li(
              
              "Continuous density height is not a point probability; discrete mass is."
              
            ),
            
            tags$li(
              
              "Heavy-tailed distributions may lack finite moments."
              
            ),
            
            tags$li(
              
              "Finite graph windows omit some probability mass."
              
            ),
            
            tags$li(
              
              "Density singularities may occur at support boundaries."
              
            ),
            
            tags$li(
              
              "Monte Carlo results are subject to simulation error."
              
            )
            
          )
          
        )
        
      )
      
    )
    
  })
  
  
  # ==========================================================
  # 23. MONTE CARLO SIMULATION
  # ==========================================================
  
  simulation_results <- eventReactive(
    
    input$runSimulation,
    
    {
      
      model <- distribution_model()
      
      spec <- event_specification()
      
      limits <- plot_window()
      
      B <- as.integer(input$replications)
      
      seed <- input$seed
      
      validate(
        
        need(
          
          finite_number(B) &&
            
            B >= 100 &&
            
            B <= 100000,
          
          "Select a valid number of replications."
          
        ),
        
        need(
          
          finite_number(seed) &&
            
            seed == floor(seed) &&
            
            seed >= 1 &&
            
            seed <= 2147483647,
          
          "Enter a valid positive integer seed."
          
        )
        
      )
      
      
      # Preserve the previous random-number state.
      
      had_seed <- exists(
        
        ".Random.seed",
        
        envir = .GlobalEnv,
        
        inherits = FALSE
        
      )
      
      if (had_seed) {
        
        previous_seed <- get(
          
          ".Random.seed",
          
          envir = .GlobalEnv,
          
          inherits = FALSE
          
        )
        
      }
      
      
      # Generate reproducible random observations.
      
      simulated_values <- tryCatch(
        
        {
          
          set.seed(
            
            as.integer(seed)
            
          )
          
          model$random(1L * B)
          
        },
        
        finally = {
          
          if (had_seed) {
            
            assign(
              
              ".Random.seed",
              
              previous_seed,
              
              envir = .GlobalEnv
              
            )
            
          } else if (
            
            exists(
              
              ".Random.seed",
              
              envir = .GlobalEnv,
              
              inherits = FALSE
              
            )
            
          ) {
            
            rm(
              
              ".Random.seed",
              
              envir = .GlobalEnv
              
            )
            
          }
          
        }
        
      )
      
      
      validate(
        
        need(
          
          all(is.finite(simulated_values)),
          
          paste(
            
            "The simulation produced nonfinite values.",
            
            "Adjust the distribution parameters."
            
          )
          
        )
        
      )
      
      
      # Empirical event probability
      
      membership <- event_membership(
        
        simulated_values,
        
        spec
        
      )
      
      empirical_probability <- mean(membership)
      
      theoretical_probability <- calculate_probability(
        
        model,
        
        spec
        
      )
      
      mcse <- sqrt(
        
        empirical_probability *
          
          (1 - empirical_probability) /
          
          B
        
      )
      
      list(
        
        model = model,
        
        values = simulated_values,
        
        specification = spec,
        
        limits = limits,
        
        B = B,
        
        seed = seed,
        
        empirical_probability = empirical_probability,
        
        theoretical_probability = theoretical_probability,
        
        rng = RNGkind(),
        mcse = mcse
        
      )
      
    },
    
    ignoreNULL = TRUE
    
  )
  
  
  # ==========================================================
  # 24. SIMULATION STATUS
  # ==========================================================
  
  output$simulationStatus <- renderText({
    
    if (input$runSimulation == 0) {
      
      return(
        
        paste(
          
          "Specify the distribution and click",
          
          "Run Simulation to begin the experiment."
          
        )
        
      )
      
    }
    
    result <- simulation_results()
    
    paste(
      
      "Last completed experiment:",
      
      result$model$name,
      
      "|",
      
      result$model$parameters,
      
      "| Replications:",
      
      format(result$B, big.mark = ","),
      
      "| Seed:",
      
      result$seed,
      
      "| Rerun after changing distribution parameters or probability bounds."
      
    )
    
  })
  
  
  # ==========================================================
  # 25. MONTE CARLO VISUALISATION
  # ==========================================================
  
  output$simulationPlot <- renderPlot({
    
    result <- simulation_results()
    
    model <- result$model
    
    limits <- result$limits
    
    B <- result$B
    if(isTRUE(model$discrete)) return(print(discrete_comparison(model,result$values,limits,result$specification)))
    bins <- input$histogram_bins
    
    breaks <- seq(
      
      limits[1],
      
      limits[2],
      
      length.out = bins + 1
      
    )
    
    inside <- result$values >= limits[1] &
      
      result$values <= limits[2]
    
    observed <- result$values[inside]
    
    if (length(observed) > 0) {
      
      h <- hist(
        
        observed,
        
        breaks = breaks,
        
        include.lowest = TRUE,
        
        plot = FALSE
        
      )
      
      histogram_data <- data.frame(
        
        xmin = head(h$breaks, -1),
        
        xmax = tail(h$breaks, -1),
        
        density = h$counts /
          
          (B * diff(h$breaks))
        
      )
      
    } else {
      
      histogram_data <- data.frame(
        
        xmin = head(breaks, -1),
        
        xmax = tail(breaks, -1),
        
        density = rep(0, bins)
        
      )
      
    }
    
    
    # The histogram denominator is the full sample size.
    # Observations outside the plotting window are not
    # redistributed into the visible histogram.
    
    curve_x <- sort(
      
      unique(
        
        c(
          
          seq(
            
            limits[1],
            
            limits[2],
            
            length.out = 1500
            
          ),
          
          model$plot_points[
            
            model$plot_points >= limits[1] &
              
              model$plot_points <= limits[2]
            
          ]
          
        )
        
      )
      
    )
    
    theoretical_data <- data.frame(
      
      x = curve_x,
      
      density = model$density(curve_x)
      
    )
    
    theoretical_data <- theoretical_data[
      
      is.finite(theoretical_data$density),
      
      ,
      
      drop = FALSE
      
    ]
    
    regions <- event_intervals(result$specification, limits)
    shade <- lapply(seq_along(regions), function(j) {
      xx <- seq(regions[[j]][1], regions[[j]][2], length.out=500)
      data.frame(x=xx, density=model$density(xx), region=j)
    })
    graph <- ggplot()
    if (length(shade)) {
      shade <- do.call(rbind, shade)
      shade <- shade[is.finite(shade$density), , drop=FALSE]
      graph <- graph + geom_area(data=shade, aes(x=x,y=density,group=region),
                                 fill=TEAL, alpha=.35)
    }
    graph +
      
      geom_rect(
        
        data = histogram_data,
        
        aes(
          
          xmin = xmin,
          
          xmax = xmax,
          
          ymin = 0,
          
          ymax = density,
          
          fill = "Empirical density"
          
        ),
        
        colour = WHITE,
        
        alpha = 0.75
        
      ) +
      
      geom_line(
        
        data = theoretical_data,
        
        aes(
          
          x = x,
          
          y = density,
          
          colour = "Theoretical density"
          
        ),
        
        size = 1.2
        
      ) +
      
      scale_fill_manual(
        
        values = c(
          
          "Empirical density" = BLUE
          
        )
        
      ) +
      
      scale_colour_manual(
        
        values = c(
          
          "Theoretical density" = GOLD
          
        )
        
      ) +
      
      labs(
        
        title = "Theoretical versus Empirical Distribution",
        
        subtitle = paste(
          
          model$name,
          
          "| B =",
          
          format(B, big.mark = ","),
          
          "| Seed =",
          
          result$seed
          
        ),
        
        x = "Simulated outcome (x)",
        
        y = "Probability density",
        
        caption = paste(
          
          "Figure 3. Teal shading: selected theoretical event within the graph window.",
          
          "Histogram is normalised using the complete sample size."
          
        )
        
      ) +
      
      coord_cartesian(
        
        xlim = limits
        
      ) +
      
      academic_theme()
    
  })
  
  
  # ==========================================================
  # 26. SIMULATION COMPARISON TABLE
  # ==========================================================
  
  output$simulationTable <- renderTable({
    
    result <- simulation_results()
    
    model <- result$model
    
    theoretical <- c(
      
      model$mean,
      
      model$variance,
      
      sqrt(model$variance),
      
      model$quantile(0.5),
      
      result$theoretical_probability
      
    )
    
    empirical <- c(
      
      mean(result$values),
      
      var(result$values),
      
      sd(result$values),
      
      median(result$values),
      
      result$empirical_probability
      
    )
    
    differences <- ifelse(
      
      is.finite(theoretical) &
        
        is.finite(empirical),
      
      empirical - theoretical,
      
      NA_real_
      
    )
    
    data.frame(
      
      Statistic = c(
        
        "Mean",
        
        "Variance",
        
        "Standard deviation",
        
        "Median",
        
        "Selected event probability"
        
      ),
      
      Theoretical = vapply(
        
        theoretical,
        
        format_number,
        
        character(1),
        
        digits = 7
        
      ),
      
      Empirical = vapply(
        
        empirical,
        
        format_number,
        
        character(1),
        
        digits = 7
        
      ),
      
      Difference = vapply(
        
        differences,
        
        function(x) {
          
          if (is.na(x)) {
            
            "Not applicable"
            
          } else {
            
            format_number(x, 7)
            
          }
          
        },
        
        character(1)
        
      ),
      
      check.names = FALSE
      
    )
    
  },
  
  striped = TRUE,
  
  hover = TRUE,
  
  rownames = FALSE,
  
  width = "100%"
  
  )
  
  
  # ==========================================================
  # 27. SIMULATION INTERPRETATION
  # ==========================================================
  
  output$simulationInterpretation <- renderUI({
    
    result <- simulation_results()
    
    model <- result$model
    
    error <- result$empirical_probability -
      
      result$theoretical_probability
    
    visible_mass <- mean(
      
      result$values >= result$limits[1] &
        
        result$values <= result$limits[2]
      
    )
    
    theoretical_mass <- (if(isTRUE(model$discrete)) model$density(result$limits[1]) else 0) + model$cdf(result$limits[2]) -
      
      model$cdf(result$limits[1])
    
    tagList(
      
      p(
        
        strong("Distribution: "),
        
        model$name
        
      ),
      
      p(
        
        strong("Experiment parameters: "),
        
        model$parameters
        
      ),
      
      p(
        
        strong("Independent replications (B): "),
        
        format(result$B, big.mark = ",")
        
      ),
      
      p(
        
        strong("Selected probability event: "),
        
        event_notation(
          
          result$specification
          
        )
        
      ),
      
      p(
        
        strong("Theoretical probability: "),
        
        format_percentage(
          
          result$theoretical_probability
          
        )
        
      ),
      
      p(
        
        strong("Empirical probability: "),
        
        format_percentage(
          
          result$empirical_probability
          
        )
        
      ),
      
      p(
        
        strong("Monte Carlo probability error: "),
        
        sprintf("%.6f", error)
        
      ),
      
      p(
        
        strong("Estimated Monte Carlo standard error: "),
        
        sprintf("%.6f", result$mcse)
        
      ),
      
      p(
        
        strong("Theoretical probability within graph window: "),
        
        format_percentage(theoretical_mass)
        
      ),
      
      p(
        
        strong("Simulated proportion within graph window: "),
        
        format_percentage(visible_mass)
        
      ),
      
      if (
        
        !is.finite(model$mean) ||
        
        !is.finite(model$variance)
        
      ) {
        
        p(
          
          strong("Important moment limitation: "),
          
          paste(
            
            "This distribution does not possess all finite",
            
            "theoretical moments. Numerical sample statistics",
            
            "must not be interpreted as estimates of",
            
            "nonexistent finite population moments."
            
          )
          
        )
        
      },
      
      p(
        
        paste(
          
          "The empirical event probability generally becomes",
          
          "more stable as the number of independent replications",
          
          "increases, although the realised simulation error",
          
          "need not decrease in every individual experiment."
          
        )
        
      ),
      
      p(
        
        style = "font-size:11px;color:#64748B;",
        
        paste(
          
          "A zero estimated Monte Carlo standard error may",
          
          "occur when all or none of the simulated observations",
          
          "belong to the event. For rare events, this does not",
          
          "necessarily establish the absence of uncertainty."
          
        )
        
      )
      
    )
    
  })
  
  
  # ==========================================================
  # 28. DOWNLOAD DISTRIBUTION DATA
  # ==========================================================
  
  output$downloadData <- downloadHandler(
    
    filename = function() {
      
      paste0(
        
        input$distribution,
        
        "_probability_data.csv"
        
      )
      
    },
    
    content = function(file) {
      
      model <- distribution_model()
      
      df <- distribution_data()
      
      df$distribution <- model$name
      
      df$parameters <- model$parameters
      
      write.csv(
        
        df,
        
        file = file,
        
        row.names = FALSE
        
      )
      
    }
    
  )
  
  
  # ==========================================================
  # 29. DOWNLOAD SIMULATED OBSERVATIONS
  # ==========================================================
  
  output$downloadSimulation <- downloadHandler(
    
    filename = function() {
      
      result <- simulation_results()
      
      paste0(
        
        gsub(" ", "_", result$model$name),
        
        "_Monte_Carlo_",
        
        result$B,
        
        ".csv"
        
      )
      
    },
    
    content = function(file) {
      
      result <- simulation_results()
      
      df <- data.frame(
        
        replication = seq_len(result$B),
        
        simulated_value = result$values,
        
        selected_event = event_membership(
          
          result$values,
          
          result$specification
          
        ),
        
        indicator = as.integer(event_membership(result$values, result$specification)),
        distribution = result$model$name,
        
        parameters = result$model$parameters,
        
        seed = result$seed
        
      )
      
      write.csv(
        
        df,
        
        file = file,
        
        row.names = FALSE
        
      )
      
    }
    
  )
  
  
  # ==========================================================
  # 30. EXPORT ACADEMIC DENSITY FIGURE
  # ==========================================================
  
  output$downloadFigure <- downloadHandler(
    
    filename = function() {
      
      paste0(
        
        input$distribution,
        
        "_density_figure.pdf"
        
      )
      
    },
    
    content = function(file) {
      
      ggsave(
        
        filename = file,
        
        plot = density_plot(),
        
        device = "pdf",
        
        width = 10,
        
        height = 6,
        
        units = "in",
        
        bg = "white"
        
      )
      
    }
    
  )
  
  # ==========================================================
  # SAMPLE ANALYSIS AND REPEATED SAMPLING (VERSION 1.3)
  # ==========================================================
  check_count <- function(x, minimum, maximum, label) {
    validate(need(finite_number(x) && x == floor(x) && x >= minimum && x <= maximum,
                  paste0(label, " must be an integer from ", minimum, " to ", maximum, ".")))
    as.integer(x)
  }
  
  # Restore the session's previous random state after each experiment.
  with_sample_seed <- function(seed, code) {
    had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had) old <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (had) assign(".Random.seed", old, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(seed)
    force(code)
  }
  
  sample_result <- eventReactive(input$generate_sample, {
    model <- distribution_model()
    n <- check_count(input$sample_n, 2, 100000, "Sample size")
    seed <- check_count(input$sample_seed, 1, 2147483647, "Seed")
    values <- with_sample_seed(seed, model$random(n))
    validate(need(length(values) == n && all(is.finite(values)),
                  "The model produced nonfinite observations. Adjust parameters."))
    list(model = model, values = values, n = n, seed = seed, rng = RNGkind())
  }, ignoreNULL = TRUE)
  
  output$sample_status <- renderText({
    if (input$generate_sample == 0) return("Click Generate Sample to begin. Maximum sample size: 100,000 observations.")
    z <- sample_result()
    paste("Last generated sample:", z$model$name, "|", z$model$parameters,
          "| n =", z$n, "| Seed =", z$seed, "| Generate again to apply changed parameters.")
  })
  
  output$sample_summary <- renderTable({
    z <- sample_result(); x <- z$values; m <- z$model
    data.frame(Statistic = c("Mean", "Variance (n-1 denominator)", "Standard deviation", "Median", "Minimum", "Maximum", "Estimated standard error of mean"),
               Population = vapply(c(m$mean, m$variance, sqrt(m$variance), m$quantile(.5), NA_real_, NA_real_, sqrt(m$variance/z$n)), format_number, character(1)),
               Sample = vapply(c(mean(x), var(x), sd(x), median(x), min(x), max(x), sd(x)/sqrt(z$n)), format_number, character(1)))
  }, striped = TRUE, width = "100%")
  
  # Histograms show density, not raw counts; all sample values are used.
  output$sample_histogram <- renderPlot({
    z <- sample_result(); x <- z$values; m <- z$model
    if(isTRUE(m$discrete)) return(print(discrete_comparison(m,x,range(x))))
    validate(need(diff(range(x)) > 0 && is.finite(diff(range(x))), "Sample has no representable spread; inspect the table or change parameters."))
    lim <- range(x)
    grid <- sort(unique(c(seq(lim[1], lim[2], length.out = 1000), m$quantile(seq(.001,.999,length.out=500)))))
    grid <- grid[is.finite(grid) & grid >= lim[1] & grid <= lim[2]]
    curve <- data.frame(x = grid, y = m$density(grid)); curve <- curve[is.finite(curve$y), , drop = FALSE]
    ggplot(data.frame(x=x), aes(x=x)) +
      geom_histogram(aes(y=after_stat(density), fill="Sample density"), bins=min(60,max(8,ceiling(sqrt(z$n)))), colour=WHITE, alpha=.8) +
      geom_line(data=curve, aes(x=x,y=y,colour="Population density"), inherit.aes=FALSE, size=1.1) +
      geom_vline(xintercept=mean(x), colour=TEAL, linetype="dashed") +
      scale_fill_manual(values=c("Sample density"=BLUE)) + scale_colour_manual(values=c("Population density"=GOLD)) +
      labs(title="Empirical sample distribution", subtitle=paste(m$name,"| n =",z$n,"| dashed line: sample mean"), x="Observed value", y="Density", caption="Histogram uses the full sample; theoretical curve shown over observed range.") + academic_theme()
  })
  
  output$sample_ecdf <- renderPlot({
    z <- sample_result(); x <- z$values; m <- z$model
    if(isTRUE(m$discrete)) {
      grid<-discrete_grid(m,range(x)); d<-data.frame(x=grid,y=m$cdf(grid))
      return(print(ggplot(data.frame(x=x),aes(x=x))+stat_ecdf(aes(colour="Empirical"),geom="step")+geom_step(data=d,aes(x=x,y=y,colour="Theoretical"),inherit.aes=FALSE)+geom_point(data=d,aes(x=x,y=y,colour="Theoretical"),inherit.aes=FALSE)+scale_colour_manual(values=c(Empirical=BLUE,Theoretical=GOLD))+labs(title="Empirical versus theoretical CDF",x="Outcome",y="Cumulative probability")+academic_theme()))
    }
    limits <- range(x)
    validate(need(diff(limits)>0 && is.finite(diff(limits)), "Sample has no representable spread."))
    grid <- seq(limits[1], limits[2], length.out=1000)
    ggplot(data.frame(x=x), aes(x=x)) +
      stat_ecdf(aes(colour="Empirical CDF"), geom="step", pad=FALSE, size=1) +
      geom_line(data=data.frame(x=grid,y=m$cdf(grid)), aes(x=x,y=y,colour="Population CDF"), inherit.aes=FALSE,size=1) +
      scale_colour_manual(values=c("Empirical CDF"=BLUE,"Population CDF"=GOLD)) +
      scale_y_continuous(labels=percentage_axis,limits=c(0,1)) +
      labs(title="Empirical versus theoretical CDF", x="Observed value", y="Cumulative probability") + academic_theme()
  })
  
  output$sample_interpretation <- renderText({
    z <- sample_result(); x <- z$values
    paste0("The ",z$n," observations have sample mean ",format_number(mean(x)),
           " and sample standard deviation ",format_number(sd(x)),". These statistics vary with the random sample. ",
           if (is.finite(z$model$variance)) "The sample need not exactly reproduce the population distribution." else "Population variance is not finite or defined; sample dispersion does not estimate a finite population variance.")
  })
  output$sample_preview <- renderTable({
    z <- sample_result(); i <- seq_len(min(z$n,200L)); data.frame(Observation=i, Value=z$values[i])
  }, digits=8, striped=TRUE, width="100%")
  output$sample_csv <- downloadHandler(filename=function() "generated_sample.csv", content=function(file) {
    z <- sample_result(); write.csv(data.frame(observation=seq_len(z$n),value=z$values,distribution=z$model$name,parameters=z$model$parameters,seed=z$seed),file,row.names=FALSE)
  })
  
  repeated_result <- eventReactive(input$run_sampling, {
    model <- distribution_model()
    n <- check_count(input$sampling_n,2,100000,"Sample size")
    B <- check_count(input$sampling_B,2,100000,"Replications")
    seed <- check_count(input$sampling_seed,1,2147483647,"Seed")
    validate(need(as.double(n)*B <= 5000000,"Use at most 5 million total random observations (n times B) per experiment."))
    results <- with_sample_seed(seed, {
      withProgress(message="Generating independent samples", value=0, {
        out <- matrix(NA_real_, nrow=B,ncol=4)
        raw_samples <- matrix(NA_real_, nrow=n, ncol=B)
        for (i in seq_len(B)) {
          x <- model$random(n)
          validate(need(length(x)==n && all(is.finite(x)),"Nonfinite simulated observations. Adjust model parameters."))
          raw_samples[,i] <- x
          out[i,] <- c(mean(x),var(x),sd(x),median(x))
          if (i %% max(1L, floor(B/50)) == 0L) setProgress(value=i/B)
        }
        list(statistics=out, raw_samples=raw_samples)
      })
    })
    validate(need(all(is.finite(results$statistics)),"Some sample statistics exceed numerical precision. Adjust parameters."))
    df <- as.data.frame(results$statistics); names(df) <- c("mean","variance","sd","median")
    df$replication <- seq_len(B)
    list(model=model, n=n,B=B,seed=seed,data=df,raw_samples=results$raw_samples,distribution=input$distribution,rng=RNGkind())
  }, ignoreNULL=TRUE)
  
  output$sampling_status <- renderText({
    if(input$run_sampling==0) return("Click Run Repeated Sampling. Computational limit: 5 million observations in total.")
    z <- repeated_result(); paste("Last experiment:",z$model$name,"|",z$model$parameters,"| n =",z$n,"| B =",z$B,"| Seed =",z$seed,"| Rerun to apply changed inputs.")
  })
  sampling_labels <- c(mean="Sample mean", variance="Sample variance",
                       sd="Sample standard deviation", median="Sample median")
  sampling_reference <- function(z, stat) {
    m <- z$model
    normal <- z$distribution %in% c("normal", "standard_normal")
    if (stat == "mean" && is.finite(m$mean) && is.finite(m$variance) && m$variance > 0) {
      se <- sqrt(m$variance/z$n)
      if (is.finite(se) && se > 0)
        return(list(density=function(x) dnorm(x,m$mean,se),
                    label=if(normal) "Exact Normal" else "CLT approximation",
                    center=m$mean, spread=se))
    }
    if (normal && is.finite(m$variance) && m$variance > 0) {
      df <- z$n-1
      scale <- m$variance/df
      if (stat == "variance" && is.finite(scale) && scale > 0)
        return(list(density=function(x) dchisq(x/scale,df)/scale,
                    label="Exact scaled chi-square", center=m$variance,
                    spread=m$variance*sqrt(2/df)))
      if (stat == "sd" && is.finite(scale) && scale > 0) {
        c4 <- sqrt(2/df)*exp(lgamma((df+1)/2)-lgamma(df/2))
        return(list(density=function(x) {
          y <- numeric(length(x)); ok <- x>0
          y[ok] <- exp(log(2)+log(x[ok])-log(scale)+dchisq(x[ok]^2/scale,df,log=TRUE))
          if(df==1) y[x==0] <- sqrt(2/pi)/sqrt(scale)
          y
        }, label="Exact scaled chi", center=sqrt(m$variance)*c4,
        spread=sqrt(m$variance*max(0,1-c4^2))))
      }
    }
    NULL
  }
  output$sampling_dashboard <- renderUI({
    z <- repeated_result()
    tagList(
      h3("Sampling distributions: all four statistics"),
      p("Every panel uses the same independent samples. Each horizontal axis is scaled to its own statistic."),
      fluidRow(column(6, plotOutput("sampling_mean_plot", height="330px")),
               column(6, plotOutput("sampling_variance_plot", height="330px"))),
      fluidRow(column(6, plotOutput("sampling_sd_plot", height="330px")),
               column(6, plotOutput("sampling_median_plot", height="330px"))),
      div(class="figure-note", "Blue bars: simulated density. Gold curve: theoretical reference where available. Dashed teal line: empirical mean. No reference curve is asserted for the median."),
      h4("Combined statistical comparison"),
      div(style="overflow-x:auto;", tableOutput("sampling_summary")),
      div(class="interpretation", h4("Statistical interpretation"), uiOutput("sampling_interpretation"))
    )
  })
  make_sampling_plot <- function(stat) {
    z <- repeated_result(); x <- z$data[[stat]]; ref <- sampling_reference(z,stat)
    lim <- range(x)
    if (!is.finite(diff(lim)) || diff(lim)<=0) {
      return(ggplot() + annotate("text",x=0,y=0,label="No representable variation") +
               labs(title=sampling_labels[[stat]]) + theme_void())
    }
    graph <- ggplot(data.frame(x=x),aes(x=x)) +
      geom_histogram(aes(y=after_stat(density)),bins=40,fill=BLUE,colour=WHITE,alpha=.8) +
      geom_vline(xintercept=mean(x),colour=TEAL,linetype="dashed")
    if (!is.null(ref)) {
      grid <- seq(lim[1],lim[2],length.out=1200)
      d <- data.frame(x=grid,y=ref$density(grid)); d <- d[is.finite(d$y),,drop=FALSE]
      if(nrow(d)>1) graph <- graph + geom_line(data=d,aes(x=x,y=y),inherit.aes=FALSE,colour=GOLD,size=1)
    }
    graph + labs(title=sampling_labels[[stat]],
                 subtitle=if(is.null(ref)) "Empirical sampling distribution" else ref$label,
                 x=sampling_labels[[stat]],y="Density") + academic_theme() +
      theme(plot.title=element_text(size=14),plot.subtitle=element_text(size=10),plot.margin=margin(8,8,8,8))
  }
  output$sampling_mean_plot <- renderPlot({make_sampling_plot("mean")})
  output$sampling_variance_plot <- renderPlot({make_sampling_plot("variance")})
  output$sampling_sd_plot <- renderPlot({make_sampling_plot("sd")})
  output$sampling_median_plot <- renderPlot({make_sampling_plot("median")})
  output$sampling_summary <- renderTable({
    z <- repeated_result(); m <- z$model
    rows <- lapply(names(sampling_labels),function(stat) {
      x <- z$data[[stat]]; ref <- sampling_reference(z,stat)
      center <- if(stat=="mean") m$mean else if(stat=="variance") {
        if(is.finite(m$variance)) m$variance else NA_real_
      } else if(!is.null(ref)) ref$center else NA_real_
      spread <- if(!is.null(ref)) ref$spread else NA_real_
      q <- quantile(x,c(.025,.5,.975),names=FALSE)
      data.frame(Statistic=sampling_labels[[stat]],
                 "Theoretical mean"=if(is.na(center)) "Not shown" else format_number(center),
                 "Empirical mean"=format_number(mean(x)),
                 "Theoretical SE"=if(is.na(spread)) "Not shown" else format_number(spread),
                 "Empirical SE"=format_number(sd(x)),
                 "2.5%"=format_number(q[1]),"50%"=format_number(q[2]),"97.5%"=format_number(q[3]),
                 check.names=FALSE)
    })
    do.call(rbind,rows)
  },striped=TRUE,rownames=FALSE,width="100%")
  output$sampling_interpretation <- renderUI({
    z <- repeated_result(); m <- z$model
    tagList(p(sprintf("The same %d independent samples of size %d produced all four statistics. No additional simulation is needed to compare them.",z$B,z$n)),
            if(is.finite(m$variance) && m$variance>0) p(paste("The theoretical standard error of the sample mean is",format_number(sqrt(m$variance/z$n)),". Increasing n reduces this standard error; increasing B improves Monte Carlo precision.")),
            if(z$distribution %in% c("normal","standard_normal")) p("For Normal populations, the sample mean is exactly Normal, the sample variance follows a scaled chi-square distribution, and the sample standard deviation follows a scaled chi distribution." ) else p("The Normal reference for the mean, when shown, is a CLT approximation and may be poor for small samples or highly skewed populations."),
            if(!is.finite(m$variance)) p("The classical finite-variance CLT does not apply. Empirical statistics need not converge to finite theoretical moments."),
            p("Empirical standard errors measure variation across replications. Percentile ranges describe the sampling distributions, not confidence intervals for unknown parameters."))
  })
  output$sampling_preview <- renderTable({head(repeated_result()$data[,c("replication","mean","variance","sd","median")],100)},digits=6,striped=TRUE,width="100%")
  output$sampling_csv <- downloadHandler(filename=function() "sampling_distribution_statistics.csv",content=function(file){z<-repeated_result(); df<-z$data; df$n<-z$n; df$B<-z$B; df$seed<-z$seed; df$distribution<-z$model$name; df$parameters<-z$model$parameters; write.csv(df,file,row.names=FALSE)})
  
  
  # Raw observations are retained from the same completed experiment.
  output$replication_controls <- renderUI({
    z <- repeated_result()
    fluidRow(
      column(6, numericInput("replication_id", "Replication number", value=1, min=1, max=z$B, step=1)),
      column(6, numericInput("replication_page", "Observation page (200 per page)", value=1, min=1, max=ceiling(z$n/200), step=1))
    )
  })
  selected_replication <- reactive({
    z <- repeated_result()
    req(input$replication_id)
    check_count(input$replication_id, 1, z$B, "Replication number")
  })
  selected_observation_rows <- reactive({
    z <- repeated_result()
    req(input$replication_page)
    page <- check_count(input$replication_page, 1, ceiling(z$n/200), "Observation page")
    seq.int((page-1L)*200L+1L, min(page*200L,z$n))
  })
  output$replication_status <- renderText({
    z <- repeated_result(); i <- selected_replication(); rows <- selected_observation_rows()
    sprintf("Replication %s of %s | Observations %s-%s of %s | Seed: %s | Total retained observations: %s",
            i,z$B,min(rows),max(rows),z$n,z$seed,format(as.double(z$n)*z$B,big.mark=",",scientific=FALSE))
  })
  output$replication_summary <- renderTable({
    z <- repeated_result(); i <- selected_replication()
    z$data[i,c("replication","mean","variance","sd","median"),drop=FALSE]
  }, digits=8, striped=TRUE, rownames=FALSE, width="100%")
  output$replication_values <- renderTable({
    z <- repeated_result(); i <- selected_replication(); rows <- selected_observation_rows()
    data.frame(Replication=i, Observation=rows,
               Value=format(z$raw_samples[rows,i],digits=17,trim=TRUE))
  }, striped=TRUE, rownames=FALSE, width="100%")
  output$replication_csv <- downloadHandler(
    filename=function() paste0("replication_",selected_replication(),"_sample.csv"),
    content=function(file) {
      z <- repeated_result(); i <- selected_replication()
      write.csv(data.frame(replication=i,observation=seq_len(z$n),value=z$raw_samples[,i]),file,row.names=FALSE)
    })
  output$all_replication_csv <- downloadHandler(
    filename=function() "all_repeated_sampling_observations.csv",
    content=function(file) {
      z <- repeated_result()
      # Write bounded chunks rather than allocating a second full dataset.
      con <- file(file,open="wt"); on.exit(close(con),add=TRUE)
      writeLines("replication,observation,value",con)
      chunk_size <- max(1L,floor(100000/z$n))
      for (start in seq.int(1L,z$B,by=chunk_size)) {
        ids <- seq.int(start,min(z$B,start+chunk_size-1L))
        block <- data.frame(replication=rep(ids,each=z$n),observation=rep(seq_len(z$n),times=length(ids)),value=as.vector(z$raw_samples[,ids,drop=FALSE]))
        write.table(block,con,sep=",",row.names=FALSE,col.names=FALSE,quote=FALSE)
      }
    })
  
  # Reproducible scripts: capture actual model closure parameters, not rounded labels.
  r_literal <- function(x) paste(capture.output(dput(x, control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17"))), collapse = "\n")
  r_definition <- function(name, fn) paste0(name, " <- ", paste(deparse(fn, width.cutoff = 80L), collapse = "\n"))
  model_script <- function(m) {
    if(isTRUE(m$discrete)) return(c("# Probability Distribution & Statistical Inference Laboratory | Ebuka Emmanuel Ajaegbu, CIA, ACS",r_definition("discrete_factory",discrete_factory),paste0("model <- discrete_factory(",r_literal(m$kind),", ",r_literal(m$pars),")")))
    funcs <- list(density = m$density, cdf = m$cdf, upper = m$upper,
                  quantile = m$quantile, random = m$random)
    params <- c("mu", "sigma", "nu", "d1", "d2", "a", "b", "c", "rate", "alpha", "beta", "k", "lambda", "location", "scale", "s", "xm")
    # Each closure is defined in the model's evaluation environment.
    env <- environment(m$random)
    used <- unique(unlist(lapply(funcs, function(f) setdiff(all.vars(body(f)), names(formals(f))))))
    keys <- intersect(params, used)
    keys <- keys[vapply(keys, exists, logical(1), envir = env, inherits = FALSE)]
    assignments <- vapply(keys, function(k) paste0(k, " <- ", r_literal(get(k, env, inherits = FALSE))), character(1))
    family <- switch(m$name, "Laplace Distribution" = "laplace", "Rayleigh Distribution" = "rayleigh", "Pareto Distribution" = "pareto", "Triangular Distribution" = "triangular", NULL)
    helpers <- if (is.null(family)) character(0) else vapply(paste0(c("d", "p", "q", "r"), family), function(k) r_definition(k, get(k, mode = "function")), character(1))
    # Wrap functions together in a local environment to prevent parameter collisions.
    definitions <- vapply(names(funcs), function(k) r_definition(paste0("model_", k), funcs[[k]]), character(1))
    c("# Probability Distribution & Statistical Inference Laboratory | Ebuka Emmanuel Ajaegbu, CIA, ACS",
      paste0("# Model: ", m$name), paste0("# Generated with ", R.version.string),
      "# Run in a fresh R session. No Shiny app or external script is needed.",
      "model <- local({", helpers, assignments, definitions,
      paste0("  list(density=model_density, cdf=model_cdf, upper=model_upper, quantile=model_quantile, random=model_random, mean=",r_literal(m$mean),", variance=",r_literal(m$variance),")"), "})", "")
  }
  seed_script <- function(z) c(paste0("do.call(RNGkind, as.list(",r_literal(z$rng),"))"), paste0("set.seed(",r_literal(z$seed),")"))
  event_script <- function(spec) c(paste0("spec <- ",r_literal(spec)), r_definition("calculate_probability",calculate_probability), r_definition("event_membership",event_membership))
  probability_script <- reactive({
    m <- distribution_model(); spec <- event_specification()
    paste(c(model_script(m), event_script(spec),
            "probability <- calculate_probability(model, spec)", "print(probability, digits=12)", "print(100 * probability, digits=12)",
            paste0("quantile_probability <- ",r_literal(input$quantile_p)), "print(model$quantile(quantile_probability))",
            paste0("limits <- ",r_literal(plot_window())), "x <- seq(limits[1], limits[2], length.out=1000)",
            if(isTRUE(m$discrete)) "x <- if(is.null(model$points)) seq(ceiling(limits[1]),floor(limits[2])) else model$points[model$points>=limits[1]&model$points<=limits[2]]; plot(x,model$density(x),type='h',xlab='Outcome',ylab='Probability mass',col='#286C91')" else "plot(x, model$density(x), type='l', col='#286C91', xlab='x', ylab='Density')",
            if(isTRUE(m$discrete)) "plot(x,model$cdf(x),type='s',xlab='Outcome',ylab='Cumulative probability')" else "plot(x, model$cdf(x), type='l', col='#087F75', xlab='x', ylab='Cumulative probability')"), collapse="\n")
  })
  sample_script <- reactive({
    z <- sample_result()
    paste(c(model_script(z$model), paste0("n <- ",r_literal(z$n)), seed_script(z),
            "x <- model$random(n)", "print(data.frame(observation=seq_along(x), value=x))",
            "print(c(mean=mean(x), variance=var(x), sd=sd(x), median=median(x), minimum=min(x), maximum=max(x), SE=sd(x)/sqrt(n)))",
            if(isTRUE(z$model$discrete)) "v <- sort(unique(x)); plot(v,tabulate(match(x,v),nbins=length(v))/length(x),type='h',xlab='Outcome',ylab='Empirical mass'); points(v,model$density(v),col='goldenrod')" else "hist(x, probability=TRUE, breaks=min(60,max(8,ceiling(sqrt(n)))), col='#C5D2DF', main='Sample distribution', xlab='x')",
            if(!isTRUE(z$model$discrete)) "curve(model$density(x), add=TRUE, col='#B58A45', lwd=2)",
            "plot(ecdf(x), main='Empirical CDF', xlab='x')", "curve(model$cdf(x), add=TRUE, col='#B58A45', lwd=2)",
            "# Optional export: write.csv(data.frame(value=x), 'sample.csv', row.names=FALSE)"), collapse="\n")
  })
  sampling_script <- reactive({
    z <- repeated_result()
    paste(c(model_script(z$model), paste0("n <- ",r_literal(z$n)),paste0("B <- ",r_literal(z$B)), seed_script(z),
            "# Preserve the same random draw order as the Shiny experiment.",
            "out <- matrix(NA_real_, nrow=B, ncol=4)", "raw_samples <- matrix(NA_real_, nrow=n, ncol=B)", "for (i in seq_len(B)) {", "  x <- model$random(n)", "  raw_samples[, i] <- x", "  out[i, ] <- c(mean(x), var(x), sd(x), median(x))", "}",
            "# Each column of raw_samples is one complete replication.", "replication_id <- 1L", "print(data.frame(observation=seq_len(n), value=raw_samples[,replication_id]))",
            "# Optional full raw-data export (may use substantial memory):", "# write.csv(data.frame(replication=rep(seq_len(B),each=n), observation=rep(seq_len(n),B), value=as.vector(raw_samples)), 'all_raw_samples.csv', row.names=FALSE)",
            "results <- as.data.frame(out)", "names(results) <- c('mean','variance','sd','median')", "results$replication <- seq_len(B)",
            "print(head(results,100))", "summary_table <- t(vapply(results[1:4], function(x) c(empirical_mean=mean(x), empirical_SE=sd(x), quantile(x,c(.025,.5,.975))), numeric(5)))", "print(summary_table)",
            "old_par <- par(mfrow=c(2,2))", "for (stat in names(results)[1:4]) {", "  hist(results[[stat]], probability=TRUE, breaks=40, col='#C5D2DF', main=paste('Sample', stat), xlab=stat)", "  abline(v=mean(results[[stat]]), col='#087F75', lty=2)", "}", "par(old_par)",
            "# Theoretical standard error of the sample mean (when finite)", "print(sqrt(model$variance/n))", "# Optional export: write.csv(results, 'sampling_statistics.csv', row.names=FALSE)"), collapse="\n")
  })
  montecarlo_script <- reactive({
    z <- simulation_results()
    paste(c(model_script(z$model),event_script(z$specification),paste0("B <- ",r_literal(z$B)),seed_script(z),
            "n <- 1L # observations per replication", "x <- model$random(n * B)", "empirical <- mean(event_membership(x, spec))", "theoretical <- calculate_probability(model, spec)", "mcse <- sqrt(empirical*(1-empirical)/B)",
            "print(c(theoretical=theoretical, empirical=empirical, error=empirical-theoretical, MCSE=mcse))", "print(c(mean=mean(x), variance=var(x), sd=sd(x), median=median(x)))",
            "indicator <- as.integer(event_membership(x,spec))", "K <- sum(indicator)", "print(c(successes=K,failures=B-K,theoretical_MCSE=sqrt(theoretical*(1-theoretical)/B)))", "print(binom.test(K,B)$conf.int)", "plot(seq_len(B), cumsum(indicator)/seq_len(B), type='l', log='x')", "abline(h=theoretical,col='goldenrod',lty=2)", "# Optional export: write.csv(data.frame(value=x,indicator=indicator), 'monte_carlo.csv', row.names=FALSE)"), collapse="\n")
  })
  # Monte Carlo educational diagnostics (additive extension)
  mc_ind <- reactive({
    z <- simulation_results()
    as.integer(event_membership(z$values, z$specification))
  })
  output$mc_design <- renderUI({
    z <- simulation_results()
    fluidRow(column(4,div(class="metric",div(class="metric-label","Sample size per replication (n)"),div(class="metric-value","1"))),
             column(4,div(class="metric",div(class="metric-label","Independent replications (B)"),div(class="metric-value",format(z$B,big.mark=",")))),
             column(4,div(class="metric",div(class="metric-label","Total observations (n x B)"),div(class="metric-value",format(z$B,big.mark=",")))))
  })
  output$mc_working <- renderUI({
    z <- simulation_results(); K <- sum(mc_ind()); B <- z$B
    ph <- K/B; se <- sqrt(ph*(1-ph)/B); p0 <- z$theoretical_probability
    theoretical_se <- sqrt(p0*(1-p0)/B)
    ci <- binom.test(K,B,conf.level=.95)$conf.int
    f <- function(x) sprintf("%.8g",x)
    count <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
    tile <- function(label,value,detail) div(class="mc-tile",div(class="mc-label",label),div(class="mc-value",value),div(class="mc-detail",detail))
    section <- function(number,title,...) div(class="mc-section",div(class="mc-step",number),div(class="mc-section-content",h4(title),...))
    withMathJax(div(class="mc-workbook",
                    div(class="mc-heading",div(class="section-label","Monte Carlo / Statistical working"),
                        h3(event_notation(z$specification)),p(paste(z$model$name,"|",z$model$parameters))),
                    div(class="mc-tiles",
                        tile("Event occurrences",count(K),"Indicator = 1"),
                        tile("Non-occurrences",count(B-K),"Indicator = 0"),
                        tile("Empirical probability",format_percentage(ph),"Monte Carlo estimate"),
                        tile("Theoretical probability",format_percentage(p0),"Population model")),
                    section("01","Bernoulli transformation and probability estimate",
                            p("Each independent observation is transformed into an indicator of the selected event A."),
                            equation("I_b=\\begin{cases}1,&X_b\\in A\\\\0,&X_b\\notin A\\end{cases}\\qquad I_b\\sim\\operatorname{Bernoulli}(p)"),
                            equation("K=\\sum_{b=1}^{B}I_b,\\qquad K\\sim\\operatorname{Binomial}(B,p)"),
                            equation(sprintf("\\hat p=\\frac{K}{B}=\\frac{%d}{%d}=%s",K,B,f(ph))),
                            p(class="mc-answer",paste("Estimated probability:",format_percentage(ph)))),
                    section("02","Monte Carlo standard error",
                            p("The standard error measures variability of the probability estimator across independent repetitions of the entire experiment."),
                            equation("\\operatorname{Var}(\\hat p)=\\frac{p(1-p)}{B}"),
                            equation(sprintf("\\widehat{\\operatorname{MCSE}}=\\sqrt{\\frac{\\hat p(1-\\hat p)}{B}}=\\sqrt{\\frac{%s\\times %s}{%d}}",f(ph),f(1-ph),B)),
                            div(class="mc-tiles",tile("Estimated MCSE",f(se),sprintf("%.4f percentage points",100*se)),
                                tile("Theoretical MCSE",f(theoretical_se),"Uses the known model probability")),
                            equation(sprintf("\\operatorname{MCSE}=\\sqrt{\\frac{%s(1-%s)}{%d}}=%s",f(p0),f(p0),B,f(theoretical_se))),
                            if(K==0 || K==B) p(class="figure-note","The plug-in MCSE is zero at the boundary; the exact interval still reflects uncertainty.")),
                    section("03","Realised simulation error",
                            equation(sprintf("e=\\hat p-p=%s-(%s)=%s",f(ph),f(p0),f(ph-p0))),
                            p(sprintf("The signed difference is %+.4f percentage points. A single realised error does not establish estimator bias.",100*(ph-p0)))),
                    section("04","95% Monte Carlo confidence interval",
                            p("Clopper-Pearson exact binomial interval. This method inverts binomial tail tests and remains applicable at zero or full event counts."),
                            equation(sprintf("[L,U]=[%s,\\;%s]",f(ci[1]),f(ci[2]))),
                            div(class="mc-ci",div(class="mc-label","95% confidence interval"),div(class="mc-value",sprintf("%s - %s",format_percentage(ci[1]),format_percentage(ci[2])))),
                            p(if (p0>=ci[1] && p0<=ci[2]) "The theoretical probability lies within this interval." else "The theoretical probability lies outside this interval."),
                            p(class="figure-note","This interval quantifies simulation uncertainty, not uncertainty in the specified population parameters."))
    ))
  })
  output$mc_indicators <- renderTable({
    z <- simulation_results(); ii <- mc_ind(); j <- seq_len(min(100,z$B))
    data.frame(Replication=j,Observation=z$values[j],Indicator=ii[j],Running_probability=cumsum(ii)[j]/j)
  },digits=7,striped=TRUE)
  output$mc_convergence <- renderPlot({
    z <- simulation_results(); j <- seq_len(z$B)
    df <- data.frame(B=j,estimate=cumsum(mc_ind())/j)
    ggplot(df,aes(B,estimate))+geom_line(colour=BLUE,size=.65)+
      geom_hline(yintercept=z$theoretical_probability,colour=GOLD,linetype="dashed",size=.9)+
      scale_x_log10()+scale_y_continuous(labels=percentage_axis)+
      labs(title="Running Monte Carlo probability",subtitle=event_notation(z$specification),
           x="Replications completed (log scale)",y="Estimated probability",caption="Gold dashed line: theoretical probability. Convergence need not be monotonic.")+academic_theme()
  })
  # Advanced repeated Monte Carlo inference (3.1)
  outer_intervals <- function(k,B,level,method) {
    h <- k/B; a <- (1-level)/2; q <- qnorm(1-a)
    if(method=="Wald") { w <- q*sqrt(h*(1-h)/B); lo <- pmax(0,h-w); hi <- pmin(1,h+w) }
    if(method=="Wilson") { d <- 1+q^2/B; mid <- (h+q^2/(2*B))/d; w <- q*sqrt(h*(1-h)/B+q^2/(4*B^2))/d; lo <- pmax(0,mid-w); hi <- pmin(1,mid+w); lo[k==0]<-0; hi[k==B]<-1 }
    if(method=="Clopper-Pearson") { lo <- numeric(length(k)); hi <- rep(1,length(k)); i <- k>0; lo[i] <- qbeta(a,k[i],B-k[i]+1); i <- k<B; hi[i] <- qbeta(1-a,k[i]+1,B-k[i]) }
    if(method=="Jeffreys") { lo <- qbeta(a,k+.5,B-k+.5); hi <- qbeta(1-a,k+.5,B-k+.5) }
    data.frame(Lower=lo,Upper=hi)
  }
  outer_metrics <- function(h,p0,B) {
    M <- length(h); e <- h-p0; v <- p0*(1-p0)/B; q <- quantile(h,c(.025,.5,.975),names=FALSE)
    data.frame(Statistic=c("Mean estimate","Bias","Relative bias (%)","Variance (sample denominator M-1)","MCSE of individual estimate","Mean absolute error","Mean squared error","Root mean squared error","SE of grand mean","Minimum","2.5% quantile","Median","97.5% quantile","Maximum"),
               Theoretical=c(p0,0,if(p0>0)0 else NA,v,sqrt(v),NA,v,sqrt(v),sqrt(v/M),NA,qbinom(.025,B,p0)/B,qbinom(.5,B,p0)/B,qbinom(.975,B,p0)/B,NA),
               Empirical=c(mean(h),mean(e),if(p0>0)100*mean(e)/p0 else NA,var(h),sd(h),mean(abs(e)),mean(e^2),sqrt(mean(e^2)),sd(h)/sqrt(M),min(h),q,max(h)))
  }
  mc_outer_result <- eventReactive(input$mc_repeat, {
    z <- simulation_results(); M <- check_count(input$mc_runs,2,floor(2e7/z$B),"Independent experiments"); seed <- check_count(input$mc_outer_seed,1,2147483647,"Experiment seed")
    old_kind <- RNGkind(); had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(had) old <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    on.exit({do.call(RNGkind,as.list(old_kind)); if(had) assign(".Random.seed",old,envir=.GlobalEnv) else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
    RNGkind("Mersenne-Twister","Inversion","Rejection"); rng <- RNGkind(); set.seed(seed)
    stride <- 20L; checkpoints <- vector("list",ceiling(M/stride)); counts <- integer(M)
    withProgress(message="Running independent Monte Carlo experiments",value=0,{
      for(i in seq_len(M)) {
        if((i-1L)%%stride==0L) checkpoints[[(i-1L)%/%stride+1L]] <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
        x <- z$model$random(z$B)
        validate(need(length(x)==z$B && all(is.finite(x)),"Nonfinite or incomplete simulation; change model parameters."))
        counts[i] <- sum(event_membership(x,z$specification))
        if(i%%max(1L,floor(M/20))==0L) setProgress(value=i/M)
      }
    })
    list(model=z$model,specification=z$specification,B=z$B,M=M,seed=seed,rng=rng,p=z$theoretical_probability,estimates=counts/z$B,counts=counts,checkpoints=checkpoints,stride=stride)
  },ignoreNULL=TRUE)
  outer_df <- reactive({
    z <- mc_outer_result(); h <- z$estimates; e <- h-z$p
    data.frame(Experiment=seq_len(z$M),B=z$B,Successes=z$counts,Failures=z$B-z$counts,Estimate=h,Theoretical=z$p,Error=e,Absolute_error=abs(e),Squared_error=e^2,Estimated_MCSE=sqrt(h*(1-h)/z$B),Running_mean=cumsum(h)/seq_len(z$M),Seed=z$seed)
  })
  outer_all_intervals <- reactive({
    z <- mc_outer_result(); req(input$outer_level); level <- as.numeric(input$outer_level)
    do.call(rbind,lapply(c("Wald","Wilson","Clopper-Pearson","Jeffreys"),function(method){
      # Evaluate each distinct observed count only once.
      k <- sort(unique(z$counts)); ci <- outer_intervals(k,z$B,level,method); ix <- match(z$counts,k); ci <- ci[ix,,drop=FALSE]
      data.frame(Experiment=seq_len(z$M),Method=method,Level=level,Estimate=z$estimates,Lower=ci$Lower,Upper=ci$Upper,Width=ci$Upper-ci$Lower,Covers=ci$Lower<=z$p & ci$Upper>=z$p)
    }))
  })
  output$mc_repeat_status <- renderText({
    if(input$mc_repeat==0) return("Complete a base Monte Carlo simulation, then run independent experiments.")
    z <- mc_outer_result(); paste("Completed:",z$model$name,"|",z$model$parameters,"|",event_notation(z$specification),"| seed =",z$seed,". All results refer to this completed run.")
  })
  output$outer_design <- renderUI({
    z <- mc_outer_result(); tile <- function(label,value,detail) div(class="mc-tile",div(class="mc-label",label),div(class="mc-value",value),div(class="mc-detail",detail))
    div(class="mc-tiles",tile("Sample size (n)",1,"One draw per replication"),tile("Replications (B)",format_number(z$B),"Draws per experiment"),tile("Experiments (M)",format_number(z$M),"Independent estimates"),tile("Total draws",format_number(as.double(z$B)*z$M),"n x B x M"),tile("True probability",format_percentage(z$p),"Analytical reference"),tile("Grand mean",format_percentage(mean(z$estimates)),"Average of M estimates"))
  })
  output$mc_repeat_summary <- renderTable({outer_metrics(mc_outer_result()$estimates,mc_outer_result()$p,mc_outer_result()$B)},digits=8,striped=TRUE,rownames=FALSE,width="100%",na="—")
  output$outer_interpretation <- renderUI({
    z <- mc_outer_result(); h <- z$estimates; se <- sqrt(z$p*(1-z$p)/z$B); bias <- mean(h)-z$p
    div(class="interpretation",h4("Interpretation"),p(sprintf("The average estimate is %.8f; the signed empirical bias is %+.8f (%.6f percentage points). A realised bias estimate is not evidence of systematic bias by itself.",mean(h),bias,100*bias)),p(sprintf("Individual estimates have theoretical MCSE %.8f and empirical SD %.8f. The theoretical SE of the grand mean is %.8f.",se,sd(h),se/sqrt(z$M))),p("Increasing B reduces individual estimator variability. Increasing M improves precision of the estimated performance measures and grand mean, but does not reduce individual MCSE."),if(z$p %in% c(0,1)) p("The theoretical estimator is degenerate; normal approximations and relative bias at p=0 are not informative.") else if(min(z$B*z$p,z$B*(1-z$p))<10) p("The expected event or non-event count is small. Prefer the exact binomial reference to a normal approximation."))
  })
  output$mc_repeat_plot <- renderPlot({
    z <- mc_outer_result(); h <- z$estimates; se <- sqrt(z$p*(1-z$p)/z$B)
    df <- data.frame(estimate=h); g <- ggplot(df,aes(estimate))+geom_histogram(aes(y=after_stat(density)),bins=35,fill=BLUE,colour=WHITE)+geom_vline(xintercept=z$p,colour=GOLD,linetype="dashed",size=1)
    if(se>0 && diff(range(h))>0 && min(z$B*z$p,z$B*(1-z$p))>=10) {x <- seq(min(h),max(h),length.out=400); g <- g+geom_line(data=data.frame(estimate=x,density=dnorm(x,z$p,se)),aes(estimate,density),inherit.aes=FALSE,colour=TEAL,size=1)}
    g+scale_x_continuous(labels=percentage_axis)+labs(title="Sampling distribution of the Monte Carlo estimator",subtitle=paste("M =",z$M,"| B =",z$B),x="Probability estimate",y="Density",caption="Gold: true probability. Teal curve: Normal approximation, when expected counts are sufficient.")+academic_theme()
  })
  output$outer_convergence <- renderPlot({z<-mc_outer_result(); df<-outer_df(); ggplot(df,aes(Experiment,Running_mean))+geom_line(colour=BLUE)+geom_hline(yintercept=z$p,colour=GOLD,linetype="dashed")+scale_x_log10()+scale_y_continuous(labels=percentage_axis)+labs(title="Convergence of the grand mean",x="Experiments completed (log scale)",y="Running average")+academic_theme()})
  output$outer_qq <- renderPlot({z<-mc_outer_result(); validate(need(sd(z$estimates)>0,"Q-Q plot is undefined for constant estimates.")); ggplot(data.frame(h=z$estimates),aes(sample=h))+stat_qq(colour=BLUE)+stat_qq_line(colour=GOLD)+labs(title="Normal Q-Q diagnostic",x="Theoretical Normal quantiles",y="Observed estimator quantiles")+academic_theme()})
  output$outer_error <- renderPlot({ggplot(outer_df(),aes(Error))+geom_histogram(bins=35,fill=BLUE,colour=WHITE)+geom_vline(xintercept=0,colour=GOLD,linetype="dashed")+labs(title="Signed estimation error",x="Estimate minus true probability",y="Experiments")+academic_theme()})
  output$outer_precision <- renderPlot({z<-mc_outer_result(); b<-sort(unique(c(round(exp(seq(log(10),log(max(100000,z$B)),length.out=200))),z$B))); ggplot(data.frame(B=b,SE=sqrt(z$p*(1-z$p)/b)),aes(B,SE))+geom_line(colour=TEAL,size=1)+geom_point(data=data.frame(B=z$B,SE=sqrt(z$p*(1-z$p)/z$B)),colour=GOLD,size=3)+scale_x_log10()+labs(title="Theoretical precision versus B",x="Replications per experiment (log scale)",y="Theoretical MCSE",caption="Analytical curve, not additional simulations. Gold: current B.")+academic_theme()})
  output$outer_inspector_controls <- renderUI({z<-mc_outer_result();fluidRow(column(6,numericInput("outer_inspect_id","Experiment number",1,min=1,max=z$M,step=1)),column(6,numericInput("outer_raw_page","Observation page (100 rows)",1,min=1,max=ceiling(z$B/100),step=1)))})
  outer_selected <- reactive({z<-mc_outer_result();req(input$outer_inspect_id);check_count(input$outer_inspect_id,1,z$M,"Experiment number")})
  outer_raw <- reactive({
    z<-mc_outer_result(); i<-outer_selected(); block<-(i-1L)%/%z$stride+1L; first<-(block-1L)*z$stride+1L
    old_kind<-RNGkind(); had<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE); if(had) old<-get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    on.exit({do.call(RNGkind,as.list(old_kind));if(had) assign(".Random.seed",old,envir=.GlobalEnv) else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
    do.call(RNGkind,as.list(z$rng));assign(".Random.seed",z$checkpoints[[block]],envir=.GlobalEnv)
    for(j in seq.int(first,i)) x<-z$model$random(z$B)
    indicator<-as.integer(event_membership(x,z$specification));validate(need(sum(indicator)==z$counts[i],"Reproduction check failed."))
    data.frame(Experiment=i,Replication=seq_len(z$B),Observation=x,Indicator=indicator,Running_probability=cumsum(indicator)/seq_len(z$B))
  })
  output$outer_inspector_summary <- renderUI({z<-mc_outer_result(); d<-outer_raw(); k<-sum(d$Indicator);div(class="interpretation",h4(paste("Experiment",outer_selected())),p(sprintf("%d successes + %d failures = %d observations",k,z$B-k,z$B)),p(sprintf("Estimated probability = %d / %d = %.8f; signed error = %+.8f",k,z$B,k/z$B,k/z$B-z$p)),p("The observation and indicator rows below reproduce the completed experiment exactly under its saved RNG configuration."))})
  output$outer_raw_preview <- renderTable({d<-outer_raw();req(input$outer_raw_page);page<-check_count(input$outer_raw_page,1,ceiling(nrow(d)/100),"Page");d[seq.int((page-1)*100+1,min(page*100,nrow(d))),,drop=FALSE]},digits=8,striped=TRUE,width="100%")
  output$outer_raw_csv <- downloadHandler(filename=function()paste0("monte_carlo_experiment_",outer_selected(),".csv"),content=function(file)write.csv(outer_raw(),file,row.names=FALSE))
  output$outer_inner_convergence <- renderPlot({z<-mc_outer_result();ggplot(outer_raw(),aes(Replication,Running_probability))+geom_line(colour=BLUE)+geom_hline(yintercept=z$p,colour=GOLD,linetype="dashed")+scale_x_log10()+labs(title="Convergence within the selected experiment",x="Replications (log scale)",y="Running probability")+academic_theme()})
  output$outer_coverage_table <- renderTable({
    d<-outer_all_intervals(); do.call(rbind,lapply(split(d,d$Method),function(x){c0<-mean(x$Covers);data.frame(Method=x$Method[1],Nominal=x$Level[1],Coverage=c0,Coverage_MCSE=sqrt(c0*(1-c0)/nrow(x)),Average_width=mean(x$Width),Misses=sum(!x$Covers))}))
  },digits=6,striped=TRUE,width="100%")
  output$outer_coverage_plot <- renderPlot({z<-mc_outer_result();req(input$outer_method);d<-head(outer_all_intervals()[outer_all_intervals()$Method==input$outer_method,],50);ggplot(d,aes(x=Experiment,y=Estimate,colour=Covers))+geom_errorbar(aes(ymin=Lower,ymax=Upper),width=.2)+geom_point(size=1)+geom_hline(yintercept=z$p,colour=GOLD,linetype="dashed")+scale_colour_manual(values=c("TRUE"=TEAL,"FALSE"="#C34F4F"))+coord_flip()+labs(title=paste(input$outer_method,"intervals: first 50 experiments"),x="Experiment",y="Probability",caption="Gold line: true probability. Red intervals miss the true probability.")+academic_theme()})
  output$outer_intervals_csv <- downloadHandler(filename=function()"Monte_Carlo_Interval_Comparison.csv",content=function(file)write.csv(outer_all_intervals(),file,row.names=FALSE))
  output$outer_data_controls <- renderUI({z<-mc_outer_result();fluidRow(column(6,numericInput("outer_data_page","Experiment page (100 rows)",1,min=1,max=ceiling(z$M/100),step=1)),column(6,selectInput("outer_data_method","Interval method for table",choices=c("Wald","Wilson","Clopper-Pearson","Jeffreys"),selected="Wilson")))})
  output$outer_data_table <- renderTable({d<-outer_df();req(input$outer_data_page,input$outer_data_method);page<-check_count(input$outer_data_page,1,ceiling(nrow(d)/100),"Page");j<-seq.int((page-1)*100+1,min(page*100,nrow(d)));ci<-outer_all_intervals();ci<-ci[ci$Method==input$outer_data_method,];cbind(d[j,,drop=FALSE],ci[j,c("Level","Lower","Upper","Covers")])},digits=8,striped=TRUE,width="100%")
  output$mc_repeat_csv <- downloadHandler(filename=function()"Repeated_Monte_Carlo_Estimates.csv",content=function(file)write.csv(outer_df(),file,row.names=FALSE))
  output$outer_workings <- renderUI({
    z<-mc_outer_result();h<-z$estimates;v<-z$p*(1-z$p)/z$B;bias<-mean(h)-z$p;f<-function(x)format(x,digits=10,trim=TRUE); ve<-mean((h-mean(h))^2)
    withMathJax(div(class="mc-workbook",h3("From independent observations to estimator performance"),p(z$model$name,z$model$parameters,event_notation(z$specification)),
                    h4("1. Indicator and exact estimator distribution"),equation("I_{mb}=\\mathbf{1}(X_{mb}\\in A),\\quad K_m=\\sum_{b=1}^{B} I_{mb}\\sim\\operatorname{Binomial}(B,p),\\quad \\hat p_m=K_m/B"),p(sprintf("First experiment: %d / %d = %s. True p = %s.",z$counts[1],z$B,f(h[1]),f(z$p))),
                    h4("2. Expectation, variance and MCSE"),equation("E[\\hat p]=p,\\quad Var(\\hat p)=p(1-p)/B,\\quad MCSE=\\sqrt{Var(\\hat p)}"),p(paste("Variance =",f(z$p),"x (1 -",f(z$p),") /",z$B,"=",f(v),"; MCSE =",f(sqrt(v)))),
                    h4("3. Grand mean and bias"),equation("\\bar p=\\frac{1}{M}\\sum_{m=1}^M\\hat p_m,\\quad \\widehat{Bias}=\\bar p-p"),p(paste("Grand mean =",f(sum(h)),"/",z$M,"=",f(mean(h)),"; bias =",f(bias))),
                    h4("4. Empirical variance and precision"),equation("s^2=\\frac{\\sum_m(\\hat p_m-\\bar p)^2}{M-1},\\quad SE(\\bar p)=s/\\sqrt M"),p(paste("Sample variance =",f(var(h)),"; empirical MCSE =",f(sd(h)),"; empirical SE of grand mean =",f(sd(h)/sqrt(z$M)))),
                    h4("5. MAE, MSE and RMSE"),equation("MAE=\\frac{1}{M}\\sum_m|\\hat p_m-p|,\\quad MSE=\\frac{1}{M}\\sum_m(\\hat p_m-p)^2,\\quad RMSE=\\sqrt{MSE}"),p(paste("MAE =",f(mean(abs(h-z$p))),"; MSE =",f(mean((h-z$p)^2)),"; RMSE =",f(sqrt(mean((h-z$p)^2))))),equation("MSE=\\frac{M-1}{M}s^2+\\widehat{Bias}^{\\,2}"),p(paste("Empirical variance with denominator M =",f(ve),"; squared bias =",f(bias^2),"; sum =",f(ve+bias^2))),
                    h4("6. Interval estimation"),equation("\\text{Coverage}=\\frac{1}{M}\\sum_m\\mathbf{1}(L_m\\le p\\le U_m)"),p("Wald uses the plug-in standard error and clips endpoints to [0,1]. Wilson inverts the score test. Clopper-Pearson inverts exact binomial tests. Jeffreys uses equal-tailed quantiles of Beta(K+1/2,B-K+1/2), without boundary modifications."),p("The exact Jeffreys equal-tailed credible interval excludes p=0 and p=1; coverage at these endpoints is therefore zero. Frequentist coverage and Bayesian posterior credibility are different concepts."),p("The theoretical quantiles in the performance table use the exact Binomial distribution divided by B. Empirical quantiles use R's default type 7 interpolation.")))
  })
  mc_outer_script <- reactive({
    z<-mc_outer_result();req(input$outer_level); level<-as.numeric(input$outer_level)
    paste(c(model_script(z$model),event_script(z$specification),paste0("B <- ",r_literal(z$B)),paste0("M <- ",r_literal(z$M)),seed_script(z),r_definition("outer_metrics",outer_metrics),r_definition("outer_intervals",outer_intervals),
            "counts <- vapply(seq_len(M), function(i) as.integer(sum(event_membership(model$random(B), spec))), integer(1))", "estimates <- counts/B", "p <- calculate_probability(model,spec)","print(outer_metrics(estimates,p,B))",paste0("level <- ",r_literal(level)),"for(method in c('Wald','Wilson','Clopper-Pearson','Jeffreys')) { ci <- outer_intervals(counts,B,level,method); print(data.frame(method=method,coverage=mean(ci$Lower<=p & ci$Upper>=p),width=mean(ci$Upper-ci$Lower))) }", "write.csv(data.frame(Experiment=seq_len(M),B=B,Successes=counts,Failures=B-counts,Estimate=estimates,Error=estimates-p), 'experiment_estimates.csv',row.names=FALSE)","hist(estimates,breaks=35); abline(v=p,col='goldenrod',lwd=2)","# Recreate the observations of a selected experiment:","selected <- 1L", "stopifnot(selected>=1L,selected<=M)",seed_script(z),"for(i in seq_len(selected)) x <- model$random(B)","indicator <- as.integer(event_membership(x,spec))", "stopifnot(sum(indicator)==counts[selected])", "print(head(data.frame(Observation=x,Indicator=indicator,Running_probability=cumsum(indicator)/seq_len(B))))"),collapse="\n")
  })
  # Bind each display and download to the same reactive script.
  register_reproduction <- function(id, script) {
    output[[paste0(id,"_code")]] <- renderText({
      if (id == "sample" && input$generate_sample == 0) return("# Generate a sample in Sample Analysis first.")
      if (id == "sampling" && input$run_sampling == 0) return("# Run Repeated Sampling in Sampling Distributions first.")
      if (id == "mc_outer" && input$mc_repeat == 0) return("# Run independent experiments first.")
      if (id == "montecarlo" && input$runSimulation == 0) return("# Run Simulation in Monte Carlo Simulation first.")
      script()
    })
    output[[paste0(id,"_script")]] <- downloadHandler(
      filename=function() paste0(id,"_reproduction.R"),
      content=function(file) writeLines(script(), file, useBytes=TRUE))
  }
  register_reproduction("probability", probability_script)
  register_reproduction("sample", sample_script)
  register_reproduction("sampling", sampling_script)
  register_reproduction("montecarlo", montecarlo_script)
  register_reproduction("mc_outer", mc_outer_script)
  
}


# ============================================================
# 31. LAUNCH APPLICATION
# ============================================================

shinyApp(
  
  ui = ui,
  
  server = server
  
)
