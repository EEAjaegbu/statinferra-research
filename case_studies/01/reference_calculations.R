# Reconstructed portable version of the author-executed Case Study 01 reference script.
m <- 20; p <- 0.12; x <- 0:m
pmf <- dbinom(x,m,p); cdf <- pbinom(x,m,p)
mu <- m*p; variance <- m*p*(1-p)
print(data.frame(Outcome=x,PMF=pmf,CDF=cdf),digits=12)
print(c(Mean=mu,Variance=variance,SD=sqrt(variance),Mode=x[which.max(pmf)],Mass=sum(pmf),Mean_from_PMF=sum(x*pmf),Variance_from_PMF=sum((x-sum(x*pmf))^2*pmf)),digits=12)
print(c(Between_0_4=sum(dbinom(0:4,m,p)),Between_1_4=sum(dbinom(1:4,m,p)),At_least_5=pbinom(4,m,p,lower.tail=FALSE),Exactly_2=dbinom(2,m,p),Greater_5=pbinom(5,m,p,lower.tail=FALSE)),digits=12)
