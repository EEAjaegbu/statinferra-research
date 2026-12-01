# Paper 01 | Probability Distribution & Statistical Inference Laboratory
# Source-level validation harness for the supplied v3.1 app.R.
# Run in RStudio: source(file.choose()) then select this script and app.R.
# Or: Rscript Paper_01_Validate_v31.R path/to/app.R
# Base R only. Does not launch Shiny or test the browser UI.

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  app <- if (length(args)) args[1L] else file.choose()
  app <- normalizePath(app, mustWork = TRUE)
  outdir <- file.path(path.expand('~'), 'paper01-validation')
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(outdir))
  expr <- as.list(parse(file = app, encoding = 'UTF-8'))
  assignment <- function(x, name) is.call(x) && length(x) == 3L &&
    identical(x[[1L]], as.name('<-')) && identical(x[[2L]], as.name(name))
  locate <- function(xs, name) {
    hit <- which(vapply(xs, assignment, logical(1), name = name))
    if (length(hit) != 1L) stop('Expected exactly one assignment: ', name)
    xs[[hit]]
  }
  e <- new.env(parent = globalenv())
  # Lightweight equivalents of validation guards, for computational tests only.
  e$req <- function(x) { if (is.null(x) || !length(x) || anyNA(x)) stop('Missing input'); invisible(x) }
  e$need <- function(test, message) if (isTRUE(test)) NULL else message
  e$validate <- function(...) { z <- Filter(Negate(is.null), list(...)); if (length(z)) stop(paste(z, collapse = '; ')); invisible(NULL) }
  helpers <- c('format_number','positive_number','finite_number','make_model','discrete_factory',
               unlist(lapply(c('laplace','rayleigh','pareto','triangular'), function(x) paste0(c('d','p','q','r'),x))))
  for (nm in helpers) eval(locate(expr,nm), e)
  server <- locate(expr,'server')[[3L]]
  body_expr <- as.list(server[[3L]])[-1L]
  for (nm in c('event_membership','calculate_probability','outer_intervals','outer_metrics','sampling_reference'))
    eval(locate(body_expr,nm),e)
  model_body <- locate(body_expr,'distribution_model')[[3L]][[2L]]
  # Evaluate the exact reactive expression as an ordinary function with inputs.
  e$build_model <- eval(as.call(list(as.name('function'), as.pairlist(alist(input=)), model_body)),e)
  cases <- list(
    bernoulli=list(d_bernoulli_p=.12),binomial=list(d_binomial_n=20,d_binomial_p=.12),
    poisson=list(d_poisson_lambda=4),geometric=list(d_geometric_p=.3),
    negative_binomial=list(d_negative_binomial_r=5,d_negative_binomial_p=.3),
    hypergeometric=list(d_hypergeometric_N=100,d_hypergeometric_K=20,d_hypergeometric_n=10),
    discrete_uniform=list(d_discrete_uniform_a=1,d_discrete_uniform_b=6),
    beta_binomial=list(d_beta_binomial_n=20,d_beta_binomial_alpha=2,d_beta_binomial_beta=5),
    logarithmic=list(d_logarithmic_p=.6),custom=list(d_values='-1,0.5,2,3',d_weights='0.1,0.2,0.3,0.4'),
    normal=list(normal_mu=500,normal_sd=20),standard_normal=list(),student_t=list(t_df=5),
    chisquare=list(chi_df=5),f_distribution=list(f_df1=5,f_df2=10),uniform=list(uniform_a=0,uniform_b=10),
    exponential=list(exponential_rate=.2),gamma=list(gamma_shape=3,gamma_rate=1),beta=list(beta_alpha=2,beta_beta=5),
    weibull=list(weibull_shape=2,weibull_scale=3),lognormal=list(lognormal_mu=0,lognormal_sd=.5),
    cauchy=list(cauchy_location=0,cauchy_scale=1),logistic=list(logistic_location=0,logistic_scale=1),
    laplace=list(laplace_location=0,laplace_scale=1),rayleigh=list(rayleigh_sigma=2),
    pareto=list(pareto_xm=1,pareto_alpha=3),triangular=list(triangular_a=0,triangular_b=10,triangular_c=5))
  rows <- list()
  record <- function(model, test, code) {
    result <- tryCatch({ force(code); c('PASS','') }, error=function(err)c('FAIL',conditionMessage(err)))
    rows[[length(rows)+1L]] <<- data.frame(Model=model,Test=test,Status=result[1L],Detail=result[2L])
    invisible(result[1L]=='PASS')
  }
  close <- function(x,y,tol=1e-8) stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),all(abs(x-y)<=tol*pmax(1,abs(y))))
  set_seed <- function() { RNGkind('Mersenne-Twister','Inversion','Rejection'); set.seed(123) }
  for (kind in names(cases)) {
    model <- NULL
    ok <- record(kind,'Construct model', { model <- e$build_model(c(list(distribution=kind),cases[[kind]])); stopifnot(is.list(model)) })
    if (!ok) next
    m <- model
    probs <- c(.01,.1,.25,.5,.75,.9,.99)
    record(kind,'Quantile and CDF consistency', {
      x <- m$quantile(probs); stopifnot(all(is.finite(x)),all(diff(x)>=0))
      f <- m$cdf(x); stopifnot(all(diff(f)>=-1e-8),all(f>=-1e-8),all(f<=1+1e-8))
      if (isTRUE(m$discrete)) { stopifnot(all(f>=probs-1e-8),all(f-m$density(x)<=probs+1e-8)) }
      else close(f,probs,1e-7)
      close(f+m$upper(x),rep(1,length(x)),1e-8)
    })
    record(kind,'Independent mass sum or density integration', {
      lim <- m$quantile(c(.01,.99)); a <- lim[1L]; b <- lim[2L]
      spec <- list(a=a,b=b,event='between')
      exact <- e$calculate_probability(m,spec)
      if (isTRUE(m$discrete)) {
        x <- if (!is.null(m$points)) m$points else seq(ceiling(a),floor(b))
        x <- x[x>=a & x<=b]; close(sum(m$density(x)),exact,1e-7)
      } else close(integrate(m$density,a,b,subdivisions=2000L,rel.tol=1e-8)$value,exact,1e-6)
    })
    record(kind,'Complement and exact-point identities', {
      a <- m$quantile(.25); b <- m$quantile(.75)
      query <- function(event) e$calculate_probability(m,list(a=a,b=b,event=event))
      close(query('between')+query('outside'),1)
      close(query('lower')+query('upper'),1)
      close(query('exact'),if (isTRUE(m$discrete)) m$density(a) else 0)
    })
    record(kind,'Fixed-seed random generation and indicator validity', {
      set_seed(); x <- m$random(1000L); set_seed(); y <- m$random(1000L)
      stopifnot(length(x)==1000L,all(is.finite(x)),identical(x,y))
      a <- m$quantile(.25); b <- m$quantile(.75); i <- e$event_membership(x,list(a=a,b=b,event='between'))
      stopifnot(identical(i,x>=a & x<=b),!anyNA(i),mean(i)>=0,mean(i)<=1)
    })
  }
  # Independent closed-form reference values for selected special cases.
  ref <- function(kind, test, code) record(kind,test,code)
  ref('binomial','Audit-event reference (0 to 4)',{
    m <- e$build_model(c(list(distribution='binomial'),cases$binomial));
    close(e$calculate_probability(m,list(a=0,b=4,event='between')),sum(choose(20,0:4)*.12^(0:4)*.88^(20-(0:4))))
    close(m$mean,2.4); close(m$variance,2.112)
  })
  ref('custom','Noninteger outcomes and inclusive bounds',{
    m <- e$build_model(c(list(distribution='custom'),cases$custom))
    close(e$calculate_probability(m,list(a=.5,b=2,event='between')),.5)
    close(m$mean,sum(c(-1,.5,2,3)*c(.1,.2,.3,.4)))
  })
  ref('laplace','Closed-form central probability',{m<-e$build_model(c(list(distribution='laplace'),cases$laplace));close(e$calculate_probability(m,list(a=-1,b=1,event='between')),1-exp(-1))})
  ref('rayleigh','CDF at one scale',{m<-e$build_model(c(list(distribution='rayleigh'),cases$rayleigh));close(m$cdf(2),1-exp(-.5))})
  ref('pareto','Survival and finite moments',{m<-e$build_model(c(list(distribution='pareto'),cases$pareto));close(m$upper(2),1/8);close(m$mean,1.5);close(m$variance,.75)})
  ref('triangular','Endpoint-mode CDF and density area',{for (mode in c(0,5,10)) {m<-e$build_model(list(distribution='triangular',triangular_a=0,triangular_b=10,triangular_c=mode));close(integrate(m$density,0,10)$value,1,1e-6);close(m$cdf(10),1)}})
  ref('beta_binomial','Independent beta-mixture mass',{m<-e$build_model(c(list(distribution='beta_binomial'),cases$beta_binomial));close(m$density(3),integrate(function(p) dbinom(3,20,p)*dbeta(p,2,5),0,1)$value,1e-7)})
  ref('logarithmic','Independent series normalization',{m<-e$build_model(c(list(distribution='logarithmic'),cases$logarithmic));close(sum(m$density(1:200)),1);close(m$cdf(3),sum(.6^(1:3)/(1:3))/(-log(.4)))})
  ref('normal','Reported analytical probabilities',{m<-e$build_model(c(list(distribution='normal'),cases$normal));close(e$calculate_probability(m,list(a=450,b=550,event='between')),2*pnorm(2.5)-1);close(m$cdf(520),pnorm(1))})
  ref('cauchy','Undefined population moments',{m<-e$build_model(c(list(distribution='cauchy'),cases$cauchy));stopifnot(is.na(m$mean),is.na(m$variance))})
  ref('student_t','Infinite variance branch',{m<-e$build_model(list(distribution='student_t',t_df=1.5));close(m$mean,0);stopifnot(is.infinite(m$variance))})
  ref('normal','Invalid scale rejected',{stopifnot(inherits(try(e$build_model(list(distribution='normal',normal_mu=0,normal_sd=0)),silent=TRUE),'try-error'))})
  ref('binomial','Degenerate distributions',{for (p in c(0,1)){m<-e$build_model(list(distribution='binomial',d_binomial_n=20,d_binomial_p=p));close(m$density(20*p),1);close(m$variance,0)}})
  for (method in c('Wald','Wilson','Clopper-Pearson','Jeffreys')) {
    record('intervals',paste(method,'range and ordering'),{ci<-e$outer_intervals(0:100,100,.95,method);stopifnot(all(is.finite(as.matrix(ci))),all(ci$Lower>=0),all(ci$Upper<=1),all(ci$Lower<=ci$Upper))})
  }
  record('intervals','Clopper-Pearson vs binom.test at edges and interior',{
    for(k in c(0L,1L,10L,50L,99L,100L)){ci<-e$outer_intervals(k,100,.95,'Clopper-Pearson');close(as.numeric(unlist(ci[1,],use.names=FALSE)),as.numeric(binom.test(k,100)$conf.int))}
  })
  record('repeated MC','Estimator metrics on fixed input',{
    h<-c(.2,.3,.4,.5); p0<-.3; z<-e$outer_metrics(h,p0,100); v<-setNames(z$Empirical,z$Statistic)
    close(v[['Bias']],mean(h)-p0); close(v[['Mean squared error']],mean((h-p0)^2)); close(v[['SE of grand mean']],sd(h)/sqrt(length(h)))
  })
  checks <- do.call(rbind,rows)
  write.csv(checks,file.path(outdir,'source_validation_checks.csv'),row.names=FALSE)
  writeLines(c(paste('Source:',app),paste('MD5:',tools::md5sum(app)),capture.output(sessionInfo())),file.path(outdir,'session_info.txt'))
  print(table(checks$Status)); print(subset(checks,Status=='FAIL')); cat('\nResults:',outdir,'\n')
  invisible(checks)
}
main()
