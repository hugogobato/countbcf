# Stable NB2 likelihood profiling. The Poisson limit is an explicit candidate.
# Model covariates/offsets are unchanged. Coefficient covariance uses unit
# dispersion, as in MASS::glm.nb; the NB shape is estimated by profiling.
fit_nb_profile <- function(formula,data,log_theta_bounds=log(c(.01,1e7))) {
 ctrl<-glm.control(maxit=100,epsilon=1e-10)
 pois<-glm(formula,poisson('log'),data=data,control=ctrl)
 stopifnot(pois$converged)
 y<-model.response(model.frame(pois)); pp<-pois$rank
 start<-coef(pois);start[is.na(start)]<-0
 cache<-new.env(parent=emptyenv())
 evaluate<-function(lt) {
  key<-sprintf('%.12f',lt)
  if(exists(key,cache,inherits=FALSE)) return(get(key,cache))
  th<-exp(lt)
  fit<-glm(formula,MASS::negative.binomial(theta=th,link='log'),data=data,
    start=start,control=ctrl)
  if(!isTRUE(fit$converged)||any(!is.finite(fitted(fit)))) stop('Fixed-shape NB GLM did not converge')
  ll<-sum(dnbinom(y,size=th,mu=fitted(fit),log=TRUE))
  out<-list(log_theta=lt,theta=th,loglik=ll,fit=fit)
  assign(key,out,cache);out
 }
 grid<-seq(log_theta_bounds[1],log_theta_bounds[2],length.out=13)
 values<-vapply(grid,function(x)evaluate(x)$loglik,numeric(1))
 best<-which.max(values)
 # Bound local scalar optimization by the adjacent grid points. Check the
 # entire coarse profile plus both boundaries to avoid an assumed local mode.
 ix<-c(max(1,best-1),min(length(grid),best+1))
 op<-optimize(function(x)-evaluate(x)$loglik,interval=grid[ix],tol=1e-7)
 candidate<-evaluate(op$minimum)
 pll<-sum(dpois(y,lambda=fitted(pois),log=TRUE))
 # Numerical indistinguishability from the limit is defined on log likelihood,
 # before examining any reported treatment effect or uncertainty interval.
 boundary<-(candidate$theta>1e6 && candidate$loglik-pll<1e-5) || pll>=candidate$loglik-1e-8
 if(boundary) {
  fit<-pois;theta<-Inf;ll<-pll
 } else {
  fit<-candidate$fit;theta<-candidate$theta;ll<-candidate$loglik
 }
 fit$theta<-theta;fit$SE.theta<-NA_real_;fit$twologlik<-2*ll
 fit$aic<- -2*ll+2*(pp+1L)
 fit$profile_boundary<-boundary
 fit$profile_checks<-data.frame(theta=c(exp(grid),Inf),loglik=c(values,pll))
 fit$profile_loglik<-ll
 # MASS methods use unit dispersion and report the stored stable likelihood.
 class(fit)<-unique(c('negbin',class(fit)))
 fit
}
