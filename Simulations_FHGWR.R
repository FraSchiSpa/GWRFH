rm(list = ls())

# INSTALL/LOAD PACKAGES---------
packages <- c(
  "MASS", "nlme", "spgwr", "sae", "NSAE",
  "emdi", "doParallel", "SemiPar")
load_or_install <- function(pkgs) {
  installed <- rownames(installed.packages())
  to_install <- setdiff(pkgs, installed)
  
  if (length(to_install) > 0) {
    install.packages(to_install, dependencies = TRUE)
  }
  
  invisible(lapply(pkgs, library, character.only = TRUE))
}

load_or_install(packages)


# LOAD FUNCTIONS FOR ESTIMATE THE MODEL----
source("FH_GWR_AllBand.R")  

# ============================================================
# GWR bandwidth specifications
# ============================================================
GWR_SPECS <- list(
  gwrfh_gauss        = list(band_method = "cv_gwrfh",        kernel = "gauss"),
  gwrfh_gauss_adapt  = list(band_method = "cv_gwrfh_adapt",  kernel = "gauss"))

# SET SIMULATIONS DESIGN----

set.seed (100)
m=100
sigma2.u.sim=sqrt(1)
vardir=matrix(0,m,1)

m1 = 20; m2 = 40; m3 = 60; m4 = 80

pat1=7; pat2=6; pat3=5; pat4=4; pat5=3

vardir[1:m1,1]=pat1
vardir[(m1+1):m2,1]=pat2
vardir[(m2+1):m3,1]=pat3
vardir[(m3+1):m4,1]=pat4
vardir[(m4+1):m,1]=pat5


sim.linear.gwr_s <- function(x, lon, lat, knots = 10, ell = 0.5, scale = 4, seed = 1) {
  set.seed(seed)
  kx <- runif(knots, min(lon), max(lon))
  ky <- runif(knots, min(lat), max(lat))
  w  <- rnorm(knots)
  Dx2 <- outer(lon, kx, function(a, b) (a - b)^2)
  Dy2 <- outer(lat, ky, function(a, b) (a - b)^2)
  K   <- exp(-(Dx2 + Dy2) / (2 * ell^2))
  b <- as.vector(K %*% w)
  b <- scale * (b - mean(b)) / sd(b)
  a <- 10 + (2 * lon + 0.5 * lat)
  a + b * x
}

x.1 <- x.2 <- seq(-1, 1, len=round(sqrt(m)))
lon <- rep(x.1,round(sqrt(m)))
lat <- x.1%x%rep(1,round(sqrt(m)))

out.area<-sort(sample(1:m,round(m*0.2,0)))
m.sample<-round(m*0.8,0)
r.sample<-m-m.sample

area.s <- (1:m)[-out.area]
area.r <- out.area

sim<-function(h)
{
  library('MASS'); library('nlme'); library('spgwr')
  library('sae');  library('NSAE'); library('emdi'); library('SemiPar')

  # FH / SFH / NP / NSFH
  EBLUP.Mean<-rep(0,m); EBLUP.MSE<-rep(0,m)
  SFH.EBLUP.Mean <- rep(0,m); SFH.EBLUP.MSE <- rep(0,m)
  NP.EBLUP.Mean<-rep(0,m)
  NSFH.EBLUP.Mean<- rep(0,m); NSFH.EBLUP.MSE<- rep(0,m)

  Xpop=matrix(1,m,2)
  x.n<-matrix(runif(m,0,1),m,1)
  Xpop[,2]=x.n
  Xpop.s<-Xpop[-out.area,]
  Xpop.r<-Xpop[out.area, , drop = FALSE]

  Xbeta<-sim.linear.gwr_s(x.n,c(lon),c(lat))
  Xbeta.s<-Xbeta[-out.area]
  Xbeta.r<-Xbeta[out.area]
  lon.s<-lon[-out.area]; lat.s<-lat[-out.area]
  lon.r<-lon[out.area];  lat.r<-lat[out.area]

  u=rnorm(m,0,sqrt(sigma2.u.sim))
  u.s<-u[-out.area]; u.r<-u[out.area]
  theta.s<-Xbeta.s+u.s
  theta.r<-Xbeta.r+u.r
  vardir.s<-matrix(vardir[-out.area,1], m.sample,1)
  theta=c(theta.s,theta.r)
  e=rnorm(m.sample,0,sqrt(vardir.s[,1]))
  direct=matrix(c(theta.s+e),m.sample,1)
  I=diag(1,m.sample)
  m.true<-theta
  p<-dim(Xpop)[2]

  # ---------- GWR ----------
  gwr_out <- lapply(GWR_SPECS, function(sp) {
    fit <- eblup_fh_gwr(
      y = c(direct), X = Xpop.s, vardir = c(vardir.s),
      lon = lon.s, lat = lat.s, m = m.sample, area = area.s,
      X.out = Xpop.r, lon.out = lon.r, lat.out = lat.r,
      m.out = r.sample, area.out = area.r,
      band_method = sp$band_method, kernel = sp$kernel, band_verbose = FALSE
    )
    list(eblup = fit$Est$EBLUP.GWR,
         mse   = fit$Est$RMSE.GWR^2,
         bandwidth = ifelse(is.null(fit$bandwidth), NA_real_, fit$bandwidth),
         quant     = ifelse(is.null(fit$quant),     NA_real_, fit$quant),
         sigma2_u  = fit$sigma2_u)
  })

  # ---------- NPFH ----------
  my.default.knots.2D<-function (x1, x2, num.knots) {
    require("cluster")
    if (missing(num.knots)) num.knots <- max(10, min(50, round(length(x1)/4)))
    X <- cbind(x1, x2)
    dup.inds <- (1:nrow(X))[dup.matrix(X) == T]
    if (length(dup.inds) > 0) X <- X[-dup.inds, ]
    knots <- clara(X, num.knots)$medoids
    return(knots)
  }
  Z.matrix<-function(lon,lat,knots){
    K<-nrow(knots)
    dist.knot<-matrix(0,K,K)
    dist.knot[lower.tri(dist.knot)]<-dist(knots)
    dist.knot<-dist.knot+t(dist.knot)
    Omega<-tps.cov(dist.knot)
    dist.lon<-outer(lon,knots[,1],"-")
    dist.lat<-outer(lat,knots[,2],"-")
    dist.x<-sqrt(dist.lon^2+dist.lat^2)
    svd.Omega<-svd(Omega)
    sqrt.Omega<-t(svd.Omega$v %*% (t(svd.Omega$u) * sqrt(svd.Omega$d)))
    Z<- t(solve(sqrt.Omega,t(tps.cov(dist.x))))
    return(Z)
  }
  logl=function(delta){
    area=m.sample; psi=matrix(c(vardir.s),area,1); Y=matrix(c(direct.s),area,1)
    X=Xpop.s; Z.spline=Z; Z.area=diag(1,area)
    sigma.g<-delta[1]; sigma.u<-delta[2]; I<-diag(1,area)
    V<-sigma.g*Z.spline%*%t(Z.spline)+sigma.u*Z.area%*%t(Z.area)+I*psi[,1]
    Vi<-solve(V); Xt=t(X); XVi<-Xt%*%Vi; Q<-solve(XVi%*%X)
    P<-Vi-(Vi%*%X%*%Q%*%XVi); b.s<-Q%*%XVi%*%Y; ee=eigen(V)
    -(area/2)*log(2*pi)-0.5*sum(log(ee$value))-(0.5)*log(det(t(X)%*%Vi%*%X))-(0.5)*t(Y)%*%P%*%Y
  }
  grr=function(delta){
    sigma.g<-delta[1]; sigma.u<-delta[2]; area=m.sample
    psi=matrix(vardir.s,area,1); Y=matrix(c(direct),area,1)
    X=Xpop.s; Z.spline=Z; Z.area=diag(1,area); I<-diag(1,area)
    V<-sigma.g*Z.spline%*%t(Z.spline)+sigma.u*Z.area%*%t(Z.area)+I*psi[,1]
    Vi<-solve(V); Xt=t(X); XVi<-Xt%*%Vi; Q<-solve(XVi%*%X)
    P<-Vi-(Vi%*%X%*%Q%*%XVi)
    derSigmag<-Z.spline%*%t(Z.spline); derSigmau<-Z.area%*%t(Z.area); s<-matrix(0,2,1)
    PG<-P%*%derSigmag; PU<-P%*%derSigmau; Pdir<-P%*%Y
    s[1,1]<-((-0.5)*sum(diag(PG)))+((0.5)*(t(Y)%*%PG%*%Pdir))
    s[2,1]<-((-0.5)*sum(diag(PU)))+((0.5)*(t(Y)%*%PU%*%Pdir))
    c(s[1,1],s[2,1])
  }
  lon_s=lon.s; lat_s=lat.s
  knots<-my.default.knots.2D(lon_s,lat_s,50)
  Z<-Z.matrix(lon_s,lat_s,knots)
  Z.r<-Z.matrix(lon.r,lat.r,knots)
  vardir_s<-matrix((c(vardir.s)),m.sample,1)
  direct_s=matrix((c(direct)),m.sample,1)
  direct.s<-direct
  Xpopt_s<-t(Xpop.s); I=diag(1,m.sample); p=c(dim(Xpop.s))[2]
  ottimo=constrOptim(c(1,2),logl,grr, method="Nelder-Mead",
                     ui=rbind(c(1,0),c(0,1)),ci=c(0,0), control=list(fnscale=-1))
  estsigma2g=ottimo$par[1]; estsigma2u=ottimo$par[2]
  D=diag(1,m.sample)
  V<-estsigma2g*Z%*%t(Z)+estsigma2u*D%*%t(D)+I*c(vardir.s)
  Vi<-solve(V); Q<-solve(Xpopt_s%*%Vi%*%Xpop.s); Beta.hat<-Q%*%Xpopt_s%*%Vi%*%direct_s
  P<-Vi-Vi%*%Xpop.s%*%solve(t(Xpop.s)%*%Vi%*%Xpop.s)%*%t(Xpop.s)%*%Vi
  K<-nrow(knots); res<-direct-c(Xpop.s%*%Beta.hat)
  Sigma.g=estsigma2g*diag(1,K); Sigma.u=estsigma2u*I
  g.hat=Sigma.g%*%t(Z)%*%Vi%*%res; u.hat=Sigma.u%*%t(D)%*%Vi%*%res
  NP.EBLUP.Mean[1:m.sample]<-Xpop.s%*%Beta.hat+Z%*%g.hat+D%*%u.hat
  NP.EBLUP.Mean[(m.sample+1):m]<-Xpop.r%*%Beta.hat+Z.r%*%g.hat

  # ---------- NSFH ----------
  tmp.dta<-data.frame(y=c(direct, rep(0,r.sample)),
                      var=c(vardir.s, rep(0,r.sample)),
                      x1=c(Xpop.s[,2],Xpop.r[,2]),
                      longitude=as.vector(c(lon.s, lon.r)),
                      latitude=as.vector(c(lat.s, lat.r)),
                      indicator=c(rep(1,m.sample), rep(0,r.sample)))
  stimeNSFH_2 <- eblupNSFH2(y ~ x1, var, latitude, longitude, indicator,
                            "REML", 100, 1e-04, tmp.dta)
  NSFH.EBLUP.Mean <- c(stimeNSFH_2$eblup, stimeNSFH_2$eblup.out)
  NSFH.EBLUP.MSE <-c(stimeNSFH_2$mse, stimeNSFH_2$mse.out)

  # ---------- FH and SFH ----------
  dist_matrix <- as.matrix(dist(cbind(lon.s, lat.s), method = "euclidean"))
  proximity_matrix <- 1 / (1 + dist_matrix)
  tmp.dta$domain<-seq(1,m)
  tmp.dta$y<-c(direct, rep(NA,r.sample))
  tmp.dta$var<-c(vardir.s, rep(NA,r.sample))
  fh<-fh(fixed = y ~ x1, vardir = "var", combined_data = tmp.dta,
         domains = "domain",MSE = TRUE, mse_type = "analytical")
  EBLUP.Mean<-fh$ind$FH; EBLUP.MSE<- fh$MSE$FH
  fh_spatial <- fh(fixed = y ~ x1, vardir = "var", combined_data = tmp.dta,
                   domains = "domain", correlation = "spatial",
                   corMatrix = proximity_matrix, MSE = TRUE, mse_type = "analytical")
  SFH.EBLUP.Mean <- fh_spatial$ind$FH; SFH.EBLUP.MSE <-fh_spatial$MSE$FH

  list(Y.TRUE=m.true,
       EBLUP.Mean=EBLUP.Mean, EBLUP.MSE=EBLUP.MSE,
       SFH.EBLUP.Mean=SFH.EBLUP.Mean, SFH.EBLUP.MSE=SFH.EBLUP.MSE,
       NP.EBLUP.Mean=NP.EBLUP.Mean,
       NSFH.EBLUP.Mean=NSFH.EBLUP.Mean, NSFH.EBLUP.MSE=NSFH.EBLUP.MSE,
       gwr = gwr_out)
}

# RUN SIMULATIONS (PARALLEL)----
NoSim=500
start_time <- Sys.time()
numCores<-18
cl1 <- makeCluster(numCores)
registerDoParallel(cl1)

results <- foreach(
  h = 1:NoSim,
  .packages = c("MASS", "nlme", "pps", "lme4", "sae"),
  .errorhandling = "remove"
) %dopar% {
  set.seed(h)
  sim(h)
}

out<-results
stopCluster(cl1)
end_time <- Sys.time()
TIME=end_time - start_time
NoSim=length(out)

# SHOW RESULTS----
spec_names <- names(GWR_SPECS)

Y.TRUE<-matrix(0,NoSim,m)
EBLUP.Mean<-matrix(0,NoSim,m); EBLUP.MSE<-matrix(0,NoSim,m)
SFH.EBLUP.Mean <-matrix(0,NoSim,m); SFH.EBLUP.MSE <-matrix(0,NoSim,m)
NSFH.EBLUP.Mean<-matrix(0,NoSim,m); NSFH.EBLUP.MSE<-matrix(0,NoSim,m)
NP.EBLUP.Mean <-matrix(0,NoSim,m)
GWR.Mean <- setNames(lapply(spec_names, function(s) matrix(0,NoSim,m)), spec_names)
GWR.MSE  <- setNames(lapply(spec_names, function(s) matrix(0,NoSim,m)), spec_names)
BAND <- setNames(lapply(spec_names, function(s) rep(NA_real_,NoSim)), spec_names)
QUANT<- setNames(lapply(spec_names, function(s) rep(NA_real_,NoSim)), spec_names)

for (jj in 1:NoSim) {
  Y.TRUE[jj,]<-out[[jj]]$Y.TRUE
  EBLUP.Mean[jj,]<-out[[jj]]$EBLUP.Mean;  EBLUP.MSE[jj,]<-out[[jj]]$EBLUP.MSE
  SFH.EBLUP.Mean[jj,]<-out[[jj]]$SFH.EBLUP.Mean; SFH.EBLUP.MSE[jj,]<-out[[jj]]$SFH.EBLUP.MSE
  NSFH.EBLUP.Mean[jj,]<-out[[jj]]$NSFH.EBLUP.Mean; NSFH.EBLUP.MSE[jj,]<-out[[jj]]$NSFH.EBLUP.MSE
  NP.EBLUP.Mean[jj,]<-out[[jj]]$NP.EBLUP.Mean
  for (s in spec_names) {
    GWR.Mean[[s]][jj,] <- out[[jj]]$gwr[[s]]$eblup
    GWR.MSE[[s]][jj,]  <- out[[jj]]$gwr[[s]]$mse
    BAND[[s]][jj]  <- out[[jj]]$gwr[[s]]$bandwidth
    QUANT[[s]][jj] <- out[[jj]]$gwr[[s]]$quant
  }
}

# ============================================================
# Misure di performance (RB%, RRMSE%) per tutti i metodi
# ============================================================
perf <- function(Est, True) {
  RB    <- ((colMeans(Est) - colMeans(True)) / abs(colMeans(True))) * 100
  RRMSE <- (sqrt(colMeans((Est - True)^2)) / abs(colMeans(True))) * 100
  list(RB = RB, RRMSE = RRMSE)
}

methods_mean <- c(
  list(FH = EBLUP.Mean, SFH = SFH.EBLUP.Mean, NP = NP.EBLUP.Mean, NSFH = NSFH.EBLUP.Mean),
  setNames(lapply(spec_names, function(s) GWR.Mean[[s]]), paste0("GWR_", spec_names))
)

RB.tab    <- sapply(methods_mean, function(E) perf(E, Y.TRUE)$RB)      
RRMSE.tab <- sapply(methods_mean, function(E) perf(E, Y.TRUE)$RRMSE)

summ <- function(idx) rbind(
  RB    = round(colMeans((RB.tab[idx, , drop = FALSE])), 3),
  RRMSE = round(colMeans(RRMSE.tab[idx, , drop = FALSE]), 3)
)
cat("\n===== All areas =====\n");      print(summ(1:m))
cat("\n===== In-sample Areas =====\n");     print(summ(1:m.sample))
cat("\n===== Out-of-sample areas =====\n"); print(summ((m.sample+1):m))


