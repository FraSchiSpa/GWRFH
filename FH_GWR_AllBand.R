# ============================================================
# FH-GWR 
# ============================================================

adaptive_bandwidth_vec <- function(D, quant) {
  stopifnot(quant > 0, quant <= 1)
  n1 <- nrow(D)
  n.ideal  <- n1 * quant
  n.lower  <- max(1, floor(n.ideal))
  n.higher <- min(n1, n.lower + 1)
  apply(D, 2, function(col) {
    s <- sort(col)
    if (n.lower == n.higher) return(s[n.lower])
    (n.ideal - n.lower) * s[n.higher] + (n.higher - n.ideal) * s[n.lower]
  })
}

resolve_gweight <- function(kernel = c("gauss", "bisquare")) {
  kernel <- match.arg(kernel)
  switch(kernel, gauss = gwr.Gauss, bisquare = gwr.bisquare)
}

fit_gwrfh_core <- function(y, X, vardir, lon, lat, m,
                            bw_type = c("fixed", "adaptive"),
                            band = NULL, quant = NULL,
                            kernel = c("gauss", "bisquare"),
                            start = 0.01, max_iter = 50, tol = 1e-5) {
  bw_type <- match.arg(bw_type)
  kernel  <- match.arg(kernel)
  gweight <- resolve_gweight(kernel)
  if (bw_type == "fixed" && is.null(band))
    stop("fit_gwrfh_core: serve 'band' (km) con bw_type = 'fixed'")
  if (bw_type == "adaptive" && is.null(quant))
    stop("fit_gwrfh_core: serve 'quant' (proporzione in (0,1]) con bw_type = 'adaptive'")

  p <- ncol(X)
  beta.gwr <- matrix(1, m, p)
  distance <- as.matrix(dist(cbind(lon, lat)))
  I <- diag(1, m)

  if (bw_type == "fixed") {
    W <- gweight(distance^2, band)
    band_vec <- rep(band, m)
  } else {
    band_vec <- adaptive_bandwidth_vec(distance, quant)
    W <- sapply(seq_len(m), function(jj) gweight(distance[, jj]^2, band_vec[jj]))
  }

  diff <- 1; tt <- 0; estsigma2u <- start
  logl.gwr <- function(est) {
    sigma.u <- est[1]
    dV <- sigma.u + c(vardir)
    resid <- y - rowSums(X * beta.gwr)
    -(m / 2) * log(2 * pi) - 0.5 * sum(log(dV)) - 0.5 * sum(resid^2 / dV)
  }
  upper_sigma2 <- max(1, 10 * var(y, na.rm = TRUE))

  while (diff > tol) {
    tt <- tt + 1
    for (jj in 1:m) {
      w_jj <- pmax(W[, jj], 1e-10)
      w.i.inv <- diag(1 / w_jj, m)
      V.Inv.GWR.j <- solve((estsigma2u[tt] * I) + (w.i.inv %*% diag(c(vardir), m)))
      beta.gwr[jj, ] <- solve(t(X) %*% V.Inv.GWR.j %*% X) %*% t(X) %*% V.Inv.GWR.j %*% y
    }
    ottimo <- optimize(logl.gwr, interval = c(1e-6, upper_sigma2), maximum = TRUE)
    estsigma2u <- c(estsigma2u, ottimo$maximum)
    diff <- abs(estsigma2u[tt + 1] - estsigma2u[tt])
    if (tt >= max_iter) { warning("fit_gwrfh_core: non convergenza entro max_iter"); break }
  }

  converged <- (diff <= tol)
  sigma2_u <- estsigma2u[tt + 1]
  for (jj in 1:m) {
    w_jj <- pmax(W[, jj], 1e-10)
    w.i.inv <- diag(1 / w_jj, m)
    V.Inv.GWR.j <- solve((sigma2_u * I) + (w.i.inv %*% diag(c(vardir), m)))
    beta.gwr[jj, ] <- solve(t(X) %*% V.Inv.GWR.j %*% X) %*% t(X) %*% V.Inv.GWR.j %*% y
  }

  list(beta.gwr = beta.gwr, sigma2_u = sigma2_u, W = W, converged = converged,
       bw_type = bw_type, band = band, quant = quant, band_vec = band_vec, kernel = kernel)
}

predict_gwrfh_out <- function(X, y, vardir, lon, lat, m, sigma2_u,
                               bw_type = c("fixed", "adaptive"),
                               band = NULL, quant = NULL,
                               kernel = c("gauss", "bisquare"),
                               X.out, lon.out, lat.out) {
  bw_type <- match.arg(bw_type)
  kernel  <- match.arg(kernel)
  gweight <- resolve_gweight(kernel)
  m.out <- if (is.matrix(X.out)) nrow(X.out) else 1
  I <- diag(1, m)
  pred <- numeric(m.out)
  for (oo in seq_len(m.out)) {
    dist.r <- as.matrix(dist(rbind(cbind(lon.out[oo], lat.out[oo]), cbind(lon, lat))))[-1, 1]
    h_oo <- if (bw_type == "fixed") band else adaptive_bandwidth_vec(matrix(dist.r, ncol = 1), quant)
    w.new <- pmax(gweight((dist.r)^2, h_oo), 1e-10)
    w.i.inv <- diag(1 / w.new, m)
    Vinv.GWR <- solve((sigma2_u * I) + (w.i.inv %*% diag(c(vardir), m)))
    beta.out <- solve(t(X) %*% Vinv.GWR %*% X) %*% t(X) %*% Vinv.GWR %*% y
    pred[oo] <- X.out[oo, ] %*% beta.out
  }
  pred
}

gwrfh_cv_score <- function(h, y, X, vardir, lon, lat,
                            bw_type = c("fixed", "adaptive"),
                            kernel = c("gauss", "bisquare"),
                            fix_sigma2 = TRUE, sigma2_u_fixed = NULL,
                            start = 0.01, max_iter = 50, tol = 1e-5) {
  bw_type <- match.arg(bw_type)
  kernel  <- match.arg(kernel)
  gweight <- resolve_gweight(kernel)
  m <- length(y)
  pred <- numeric(m)
  band_arg  <- if (bw_type == "fixed") h else NULL
  quant_arg <- if (bw_type == "adaptive") h else NULL

  if (fix_sigma2 && is.null(sigma2_u_fixed)) {
    fit_full <- fit_gwrfh_core(y, X, vardir, lon, lat, m, bw_type = bw_type,
                                band = band_arg, quant = quant_arg, kernel = kernel,
                                start = start, max_iter = max_iter, tol = tol)
    sigma2_u_fixed <- fit_full$sigma2_u
  }

  for (d in seq_len(m)) {
    Xd <- X[-d, , drop = FALSE]; yd <- y[-d]; vd <- vardir[-d]
    lond <- lon[-d]; latd <- lat[-d]; mm <- m - 1
    if (fix_sigma2) {
      dist.r <- as.matrix(dist(rbind(cbind(lon[d], lat[d]), cbind(lond, latd))))[-1, 1]
      h_d <- if (bw_type == "fixed") h else adaptive_bandwidth_vec(matrix(dist.r, ncol = 1), h)
      w.new <- pmax(gweight(dist.r^2, h_d), 1e-10)
      w.i.inv <- diag(1 / w.new, mm)
      Vinv <- solve((sigma2_u_fixed * diag(1, mm)) + (w.i.inv %*% diag(c(vd), mm)))
      beta.out <- solve(t(Xd) %*% Vinv %*% Xd) %*% t(Xd) %*% Vinv %*% yd
      pred[d] <- X[d, , drop = FALSE] %*% beta.out
    } else {
      fit_d <- fit_gwrfh_core(yd, Xd, vd, lond, latd, m = mm, bw_type = bw_type,
                               band = band_arg, quant = quant_arg, kernel = kernel,
                               start = start, max_iter = max_iter, tol = tol)
      pred[d] <- predict_gwrfh_out(
        X = Xd, y = yd, vardir = vd, lon = lond, lat = latd, m = mm,
        sigma2_u = fit_d$sigma2_u, bw_type = bw_type, band = band_arg, quant = quant_arg,
        kernel = kernel, X.out = X[d, , drop = FALSE], lon.out = lon[d], lat.out = lat[d]
      )
    }
  }
  sum((y - pred)^2 / vardir)
}

select_band <- function(method = c("cv_linear", "cv_gwrfh", "cv_linear_adapt", "cv_gwrfh_adapt"),
                         y, X, vardir, lon, lat,
                         kernel = c("gauss", "bisquare"),
                         h_interval = NULL, quant_interval = c(0.05, 1),
                         verbose = TRUE, ...) {
  method  <- match.arg(method)
  kernel  <- match.arg(kernel)
  gweight <- resolve_gweight(kernel)
  bw_type <- if (grepl("_adapt$", method)) "adaptive" else "fixed"

  if (method == "cv_linear") {
    band <- gwr.sel(y ~ 1 + X[, -1], coords = cbind(lon, lat), adapt = FALSE,
                     gweight = gweight, verbose = verbose)
    return(list(band = band, quant = NULL, bw_type = bw_type, kernel = kernel, method = method))
  }
  if (method == "cv_linear_adapt") {
    q <- gwr.sel(y ~ 1 + X[, -1], coords = cbind(lon, lat), adapt = TRUE,
                 gweight = gweight, verbose = verbose)
    return(list(band = NULL, quant = q, bw_type = bw_type, kernel = kernel, method = method))
  }
  if (method == "cv_gwrfh") {
    if (is.null(h_interval)) {
      diag_bbox <- sqrt(diff(range(lon))^2 + diff(range(lat))^2)
      h_interval <- c(diag_bbox / 1000, diag_bbox)
    }
    obj <- function(h) gwrfh_cv_score(h, y = y, X = X, vardir = vardir, lon = lon, lat = lat,
                                       bw_type = "fixed", kernel = kernel, ...)
    opt <- optimize(obj, interval = h_interval)
    if (verbose)
      message(sprintf("cv_gwrfh (%s): h = %.4f, CV = %.6f", kernel, opt$minimum, opt$objective))
    return(list(band = opt$minimum, quant = NULL, bw_type = bw_type, kernel = kernel, method = method, cv_score = opt$objective))
  }
  # cv_gwrfh_adapt
  obj <- function(q) gwrfh_cv_score(q, y = y, X = X, vardir = vardir, lon = lon, lat = lat,
                                     bw_type = "adaptive", kernel = kernel, ...)
  opt <- optimize(obj, interval = quant_interval)
  if (verbose)
    message(sprintf("cv_gwrfh_adapt (%s): quant = %.4f, CV = %.6f", kernel, opt$minimum, opt$objective))
  list(band = NULL, quant = opt$minimum, bw_type = bw_type, kernel = kernel, method = method, cv_score = opt$objective)
}

eblup_fh_gwr <- function(y, X, vardir, lon, lat, m, area,
                          X.out = NULL, lon.out = NULL, lat.out = NULL,
                          m.out = NULL, area.out = NULL,
                          band = NULL, quant = NULL,
                          band_method = c("cv_linear", "cv_gwrfh", "cv_linear_adapt", "cv_gwrfh_adapt"),
                          kernel = c("gauss", "bisquare"),
                          band_verbose = TRUE,
                          start = 0.01, max_iter = 50, tol = 1e-5) {

  band_method <- match.arg(band_method)
  kernel      <- match.arg(kernel)
  if (!is.null(band) && !is.null(quant))
    stop("eblup_fh_gwr: specifica al massimo uno tra 'band' e 'quant'")
  selection_needed <- is.null(band) && is.null(quant)
  p <- ncol(X)

  if (selection_needed) {
    sel <- select_band(method = band_method, y = y, X = X, vardir = vardir,
                        lon = lon, lat = lat, kernel = kernel, verbose = band_verbose,
                        start = start, max_iter = max_iter, tol = tol)
    band    <- sel$band
    quant   <- sel$quant
    bw_type <- sel$bw_type
  } else {
    bw_type <- if (!is.null(quant)) "adaptive" else "fixed"
  }

  fit <- fit_gwrfh_core(y, X, vardir, lon, lat, m, bw_type = bw_type, band = band, quant = quant,
                         kernel = kernel, start = start, max_iter = max_iter, tol = tol)
  beta.gwr <- fit$beta.gwr; sigma2_u <- fit$sigma2_u; W <- fit$W; converged <- fit$converged

  I <- diag(1, m)
  GWR.EBLUP.Mean <- numeric(m); GWR.EBLUP.MSE.PR <- numeric(m)
  for (i in 1:m) {
    w_i <- pmax(W[, i], 1e-10)
    w.i.inv <- diag(1 / w_i, m)
    V.GWR <- (sigma2_u * I) + (w.i.inv %*% diag(c(vardir), m))
    Vinv.GWR <- solve(V.GWR)
    Is <- rep(0, m); Is[i] <- 1
    hat.u <- Is %*% (sigma2_u * Vinv.GWR %*% (y - (X %*% beta.gwr[i, ])))
    GWR.EBLUP.Mean[i] <- sum(X[i, ] * beta.gwr[i, ]) + hat.u
    M1i <- t(Is) %*% (sigma2_u - sigma2_u * Vinv.GWR * sigma2_u) %*% Is
    Gb <- sigma2_u * Vinv.GWR %*% X
    Xpopa <- matrix(0, 1, p); Xpopa[1, ] <- X[i, ] - Gb[i, ]
    Q <- solve(t(X) %*% Vinv.GWR %*% X)
    M2i <- Xpopa %*% Q %*% t(Xpopa)
    Vinv <- solve((sigma2_u * I) + diag(c(vardir), m))
    II <- ((1 / 2) * sum(diag(Vinv %*% Vinv)))^(-1)
    Delta.ci <- (matrix(Is, 1, m)) %*% Vinv.GWR - sigma2_u * (matrix(Is, 1, m)) %*% Vinv.GWR %*% Vinv.GWR
    M3i <- sum(diag(Delta.ci %*% V.GWR %*% t(Delta.ci) * II))
    GWR.EBLUP.MSE.PR[i] <- M1i + M2i + 2 * M3i
  }

  if (!is.null(m.out)) {
    GWR.EBLUP.Mean.out <- predict_gwrfh_out(
      X = X, y = y, vardir = vardir, lon = lon, lat = lat, m = m,
      sigma2_u = sigma2_u, bw_type = bw_type, band = band, quant = quant, kernel = kernel,
      X.out = X.out, lon.out = lon.out, lat.out = lat.out)
    GWR.EBLUP.MSE.PR.out <- numeric(m.out)
    gweight <- resolve_gweight(kernel)
    for (oo in seq_len(m.out)) {
      dist.r <- as.matrix(dist(rbind(cbind(lon.out[oo], lat.out[oo]), cbind(lon, lat))))[-1, 1]
      h_oo <- if (bw_type == "fixed") band else adaptive_bandwidth_vec(matrix(dist.r, ncol = 1), quant)
      w.new <- pmax(gweight((dist.r)^2, h_oo), 1e-10)
      w.i.inv <- diag(1 / w.new, m)
      Vinv.GWR <- solve((sigma2_u * I) + (w.i.inv %*% diag(c(vardir), m)))
      GWR.EBLUP.MSE.PR.out[oo] <- X.out[oo, ] %*% solve(t(X) %*% Vinv.GWR %*% X) %*% X.out[oo, ] + sigma2_u
    }
    results <- data.frame(Domain = c(area, area.out),
                           EBLUP.GWR = c(GWR.EBLUP.Mean, GWR.EBLUP.Mean.out),
                           RMSE.GWR = c(sqrt(GWR.EBLUP.MSE.PR), sqrt(GWR.EBLUP.MSE.PR.out)))
  } else {
    results <- data.frame(Domain = area, EBLUP.GWR = GWR.EBLUP.Mean, RMSE.GWR = sqrt(GWR.EBLUP.MSE.PR))
  }

  list(Est = results, sigma2_u = sigma2_u, converged = converged,
       bw_type = bw_type, kernel = kernel,
       bandwidth = band, quant = quant,
       band_method = if (selection_needed) band_method else "fixed_input")
}
