# =====================================================================
# app.R : Aceh climate, interactive maximum likelihood dashboard
# STS3409 Group Assignment 1.  Folder needs: app.R + the raw CSV below.
# =====================================================================
options(shiny.useragg = FALSE)
library(shiny); library(ggplot2); library(numDeriv)

# Interactive (plotly) charts when plotly works; plain ggplot otherwise
USE_PLOTLY <- tryCatch({
  requireNamespace("plotly", quietly = TRUE) && { invisible(plotly::plotlyOutput("probe")); TRUE }
}, error = function(e) FALSE)

# =============================== 1. DATA ===============================
load_daily <- function(path = "Aceh_Climate_data_daily_timeseries.csv", model = "ACCESS-CM2") {
  lines <- readLines(path, warn = FALSE)
  h <- grep("^date,", lines)[1]
  raw <- read.csv(text = lines[h:length(lines)], check.names = FALSE, stringsAsFactors = FALSE)
  pick <- function(v) {
    hit <- grep(paste0("^", model, "_", v, "\\["), names(raw), value = TRUE)
    stopifnot(length(hit) == 1); hit
  }
  d <- data.frame(date = as.Date(raw$date), tas = raw[[pick("tas")]],
                  pr = raw[[pick("pr")]], wind = raw[[pick("sfcWind")]])
  d$year  <- as.integer(format(d$date, "%Y"))
  d$month <- as.integer(format(d$date, "%m"))
  stopifnot(!anyNA(d[, c("tas", "pr", "wind")]), all(diff(d$date) == 1),
            length(unique(d$year)) >= 25)
  mv <- function(key, default) {
    v <- grep(paste0("^", key, ":"), lines, value = TRUE)[1]
    r <- suppressWarnings(as.numeric(sub(paste0("^", key, ": *"), "", v)))
    if (is.na(r)) default else r
  }
  attr(d, "lat") <- mv("Latitude", 5.46); attr(d, "lon") <- mv("Longitude", 95.33)
  d
}
daily <- load_daily()
YEARS <- range(daily$year)

top_months <- function(d, var, high = TRUE, k = 3) {      # k consecutive months (circular)
  m <- tapply(d[[var]], d$month, mean)
  sc <- sapply(1:12, function(s) mean(m[((s - 1 + 0:(k - 1)) %% 12) + 1]))
  s <- if (high) which.max(sc) else which.min(sc)
  ((s - 1 + 0:(k - 1)) %% 12) + 1
}

# ============================ 2. MLE ENGINE ============================
# J = observed information = Hessian of the negative log-likelihood; Cov = J^-1
dgev_log <- function(x, mu, sigma, xi) {
  if (sigma <= 0) return(rep(-Inf, length(x)))
  z <- (x - mu) / sigma
  if (abs(xi) < 1e-7) return(-log(sigma) - z - exp(-z))
  t <- 1 + xi * z; out <- rep(-Inf, length(x)); ok <- t > 0
  out[ok] <- -log(sigma) - (1 + 1/xi) * log(t[ok]) - t[ok]^(-1/xi)
  out
}
pgev <- function(q, mu, sigma, xi) {
  z <- (q - mu) / sigma
  if (abs(xi) < 1e-7) return(exp(-exp(-z)))
  exp(-pmax(1 + xi * z, 0)^(-1/xi))
}
qgev <- function(p, mu, sigma, xi) {
  if (abs(xi) < 1e-7) return(mu - sigma * log(-log(p)))
  mu + sigma * ((-log(p))^(-xi) - 1) / xi
}

dist_registry <- list(
  normal = list(label = "Normal", par = c("mu", "sigma"),
                ld = function(x, th) if (th[2] <= 0) rep(-Inf, length(x)) else dnorm(x, th[1], th[2], log = TRUE),
                p = function(q, th) pnorm(q, th[1], th[2]), q = function(p, th) qnorm(p, th[1], th[2]),
                start = function(x) c(mean(x), sd(x))),
  gamma = list(label = "Gamma", par = c("shape", "rate"),
               ld = function(x, th) if (any(th <= 0) || any(x <= 0)) rep(-Inf, length(x)) else dgamma(x, shape = th[1], rate = th[2], log = TRUE),
               p = function(q, th) pgamma(q, shape = th[1], rate = th[2]),
               q = function(p, th) qgamma(p, shape = th[1], rate = th[2]),
               start = function(x) { m <- mean(x); v <- var(x); c(m^2 / v, m / v) }),
  weibull = list(label = "Weibull", par = c("shape", "scale"),
                 ld = function(x, th) if (any(th <= 0) || any(x <= 0)) rep(-Inf, length(x)) else dweibull(x, shape = th[1], scale = th[2], log = TRUE),
                 p = function(q, th) pweibull(q, shape = th[1], scale = th[2]),
                 q = function(p, th) qweibull(p, shape = th[1], scale = th[2]),
                 start = function(x) { k <- (sd(x) / mean(x))^(-1.086); c(k, mean(x) / gamma(1 + 1/k)) }),
  gev = list(label = "GEV", par = c("mu", "sigma", "xi"),
             ld = function(x, th) dgev_log(x, th[1], th[2], th[3]),
             p = function(q, th) pgev(q, th[1], th[2], th[3]),
             q = function(p, th) qgev(p, th[1], th[2], th[3]),
             start = function(x) { s <- sd(x) * sqrt(6) / pi; c(mean(x) - 0.5772157 * s, s, 0.1) })
)

# Gamma left-truncated at the wet-day threshold c0:  f(x) / (1 - F(c0)),  x >= c0
make_gamma_trunc <- function(c0) list(
  label = "Truncated Gamma", par = c("shape", "rate"),
  ld = function(x, th) {
    if (any(th <= 0) || any(x < c0 - 1e-9)) return(rep(-Inf, length(x)))
    dgamma(x, shape = th[1], rate = th[2], log = TRUE) -
      pgamma(c0, shape = th[1], rate = th[2], lower.tail = FALSE, log.p = TRUE)
  },
  p = function(q, th) { F0 <- pgamma(c0, th[1], th[2]); pmin(pmax((pgamma(q, th[1], th[2]) - F0) / (1 - F0), 0), 1) },
  q = function(p, th) { F0 <- pgamma(c0, th[1], th[2]); qgamma(F0 + p * (1 - F0), th[1], th[2]) },
  start = function(x) { m <- mean(x); v <- var(x); c(m^2 / v, m / v) })

# GEV parameterised by the T-year return level (for profile CIs of return levels)
make_gev_rl <- function(T) {
  y <- -log(1 - 1/T)
  to_mu <- function(zT, s, xi) if (abs(xi) < 1e-7) zT + s * log(y) else zT - (s / xi) * (y^(-xi) - 1)
  list(label = paste0(T, "-year return level"), par = c("zT", "sigma", "xi"),
       ld = function(x, th) dgev_log(x, to_mu(th[1], th[2], th[3]), th[2], th[3]),
       start = function(x) { s <- dist_registry$gev$start(x)
       c(qgev(1 - 1/T, s[1], s[2], s[3]), s[2], s[3]) })
}

nll <- function(th, x, dist) {
  v <- dist$ld(x, th)
  if (anyNA(v) || any(!is.finite(v))) Inf else -sum(v)
}
# Hessian that survives parameters sitting near the edge of the support
hess_safe <- function(f, theta) {
  H <- tryCatch(numDeriv::hessian(f, theta), error = function(e) NULL)
  if (is.null(H) || !all(is.finite(H)))
    H <- numDeriv::hessian(f, theta, method.args = list(d = 1e-4, eps = 1e-6, r = 6))
  H
}
fit_mle <- function(x, dist) {
  if (is.character(dist)) dist <- dist_registry[[dist]]
  x <- x[is.finite(x)]
  if (length(x) < 10) stop("Need at least 10 observations.")
  f <- function(th) nll(th, x, dist)
  s0 <- dist$start(x)
  if (!is.finite(f(s0))) stop("Invalid starting values for this data/distribution.")
  o <- optim(s0, f, method = "Nelder-Mead", control = list(reltol = 1e-13, maxit = 5000))
  o <- optim(o$par, f, method = "Nelder-Mead", control = list(reltol = 1e-13, maxit = 5000))
  theta <- setNames(o$par, dist$par)
  J <- hess_safe(f, theta)
  cov <- tryCatch(solve(J), error = function(e) matrix(NA_real_, length(theta), length(theta)))
  dimnames(J) <- dimnames(cov) <- list(dist$par, dist$par)
  ll <- -o$value
  list(x = x, n = length(x), dist = dist, theta = theta, loglik = ll,
       info = J, cov = cov, se = setNames(sqrt(diag(cov)), dist$par),
       score = setNames(numDeriv::grad(function(th) -f(th), theta), dist$par),
       aic = -2 * ll + 2 * length(theta), bic = -2 * ll + log(length(x)) * length(theta),
       converged = o$convergence == 0)
}

# Newton-Raphson on the score equation S(theta) = 0
newton_score <- function(x, dist, start = NULL, maxit = 100, tol = 1e-9) {
  if (is.character(dist)) dist <- dist_registry[[dist]]
  x <- x[is.finite(x)]
  ll <- function(th) -nll(th, x, dist)
  th <- if (is.null(start)) dist$start(x) else start
  trace <- list()
  for (i in seq_len(maxit)) {
    g <- numDeriv::grad(ll, th); H <- hess_safe(ll, th)
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step)) break
    a <- 1; new <- th - step
    while ((!is.finite(ll(new)) || ll(new) < ll(th) - 1e-10) && a > 1e-6) { a <- a / 2; new <- th - a * step }
    trace[[i]] <- c(iter = i, setNames(th, dist$par), loglik = ll(th), score_norm = sqrt(sum(g^2)))
    if (max(abs(a * step) / (abs(th) + 1e-8)) < tol) { th <- new; break }
    th <- new
  }
  tr <- as.data.frame(do.call(rbind, trace)); tr$iter <- as.integer(tr$iter)
  list(root = setNames(th, dist$par), trace = tr)
}

# Profile likelihood of parameter k (warm-started outward from the MLE)
profile_ll <- function(fit, k, n_grid = 60, span = 5, grid = NULL) {
  x <- fit$x; dist <- fit$dist; th_hat <- fit$theta
  se_k <- fit$se[k]
  if (!is.finite(se_k) || se_k <= 0) se_k <- 0.1 * abs(th_hat[k]) + 1e-3
  if (is.null(grid)) grid <- seq(th_hat[k] - span * se_k, th_hat[k] + span * se_k, length.out = n_grid)
  grid <- sort(unique(c(grid, th_hat[k])))
  prof <- rep(NA_real_, length(grid))
  i0 <- which(grid == th_hat[k])
  sweep <- function(idx) {
    nu0 <- th_hat[-k]
    for (i in idx) {
      f <- function(nu) { th <- th_hat; th[k] <- grid[i]; th[-k] <- nu; nll(th, x, dist) }
      if (!is.finite(f(nu0))) nu0 <- th_hat[-k]
      if (!is.finite(f(nu0))) next
      o <- suppressWarnings(optim(nu0, f, method = "Nelder-Mead",
                                  control = list(reltol = 1e-12, maxit = 2000)))
      prof[i] <<- -o$value
      nu0 <- o$par
    }
  }
  sweep(i0:length(grid)); sweep(i0:1)
  out <- data.frame(theta = grid, ll = prof)
  out[is.finite(out$ll), ]
}

profile_ci <- function(prof, level = 0.95) {
  cut <- max(prof$ll) - qchisq(level, 1) / 2
  th_hat <- prof$theta[which.max(prof$ll)]
  cross <- function(df) {
    below <- which(df$ll < cut)
    if (!length(below) || below[1] == 1) return(NA_real_)
    j <- below[1]
    approx(df$ll[c(j - 1, j)], df$theta[c(j - 1, j)], xout = cut)$y
  }
  up <- prof[prof$theta >= th_hat, ]; up <- up[order(up$theta), ]
  lo <- prof[prof$theta <= th_hat, ]; lo <- lo[order(-lo$theta), ]
  c(lower = cross(lo), upper = cross(up), cutoff = cut)
}

wald_ci <- function(fit, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  cbind(estimate = fit$theta, se = fit$se, lower = fit$theta - z * fit$se, upper = fit$theta + z * fit$se)
}

wald_return_level <- function(fit, T, level = 0.95) {
  f <- function(p) qgev(1 - 1/T, p[1], p[2], p[3])
  est <- unname(f(fit$theta)); g <- numDeriv::grad(f, fit$theta)
  se <- sqrt(drop(t(g) %*% fit$cov %*% g)); z <- qnorm(1 - (1 - level) / 2)
  c(estimate = est, se = se, lower = est - z * se, upper = est + z * se)
}
profile_return_level <- function(x, T, level = 0.95, n_grid = 100, span = 8) {
  fit_rl <- fit_mle(x, make_gev_rl(T))
  prof <- profile_ll(fit_rl, k = 1, n_grid = n_grid, span = span)
  list(fit = fit_rl, profile = prof, ci = profile_ci(prof, level))
}

loglik_surface <- function(fit, i = 1, j = 2, n = 50, span = 4) {
  th <- fit$theta; se <- fit$se
  bad <- !is.finite(se) | se <= 0; se[bad] <- 0.1 * abs(th[bad]) + 1e-3
  gi <- seq(th[i] - span * se[i], th[i] + span * se[i], length.out = n)
  gj <- seq(th[j] - span * se[j], th[j] + span * se[j], length.out = n)
  z <- outer(gi, gj, Vectorize(function(a, b) { t <- th; t[i] <- a; t[j] <- b; -nll(t, fit$x, fit$dist) }))
  z[!is.finite(z)] <- NA
  list(x = gi, y = gj, z = z, xlab = fit$dist$par[i], ylab = fit$dist$par[j])
}

diagnostics_data <- function(fit) {
  x <- sort(fit$x); n <- length(x); pp <- (seq_len(n) - 0.5) / n
  list(qq   = data.frame(theoretical = fit$dist$q(pp, fit$theta), empirical = x),
       pp   = data.frame(theoretical = fit$dist$p(x, fit$theta), empirical = pp),
       ecdf = data.frame(x = x, empirical = pp, fitted = fit$dist$p(x, fit$theta)))
}

gof_ks <- function(fit) {
  k <- suppressWarnings(ks.test(fit$x, function(q) fit$dist$p(q, fit$theta)))
  c(D = unname(k$statistic), p_value = k$p.value)
}

eff_sample_size <- function(x) {
  r1 <- acf(x, lag.max = 1, plot = FALSE)$acf[2]; n <- length(x)
  c(n = n, rho1 = r1, n_eff = n * (1 - r1) / (1 + r1))
}

get_series <- function(daily, variable, months = 1:12, wet_threshold = NULL,
                       block = c("daily", "annual_max", "annual_min")) {
  block <- match.arg(block)
  d <- daily[daily$month %in% months, ]
  if (block == "daily") {
    x <- d[[variable]]
    if (!is.null(wet_threshold)) x <- x[x >= wet_threshold]
    return(x[is.finite(x)])
  }
  fun <- if (block == "annual_max") max else min
  as.numeric(tapply(d[[variable]], d$year, fun, na.rm = TRUE))
}

# Left-truncate any family at c0 (conditional density given x >= c0)
make_trunc <- function(dist, c0) list(
  label = paste("Truncated", dist$label), par = dist$par,
  ld = function(x, th) {
    s <- 1 - dist$p(c0, th)
    if (any(x < c0 - 1e-9) || !is.finite(s) || s <= 0) return(rep(-Inf, length(x)))
    dist$ld(x, th) - log(s)
  },
  p = function(q, th) { F0 <- dist$p(c0, th); pmin(pmax((dist$p(q, th) - F0) / (1 - F0), 0), 1) },
  q = function(p, th) { F0 <- dist$p(c0, th); dist$q(F0 + p * (1 - F0), th) },
  start = dist$start)

# Rank candidate distributions for the same sample by AIC (all truncated when a wet-day threshold is used)
compare_fits <- function(x, wet = NULL) {
  one <- function(f) data.frame(Distribution = f$dist$label, Parameters = length(f$theta),
                                LogLik = f$loglik, AIC = f$aic, BIC = f$bic, stringsAsFactors = FALSE)
  trunc <- !is.null(wet) && isTRUE(wet > 0)
  keys <- if (trunc) c("normal", "gamma", "weibull") else c("normal", "gamma", "weibull", "gev")
  out <- list()
  for (k in keys) {
    if (k %in% c("gamma", "weibull") && any(x <= 0)) next
    dd <- if (trunc) make_trunc(dist_registry[[k]], wet) else dist_registry[[k]]
    f <- tryCatch(fit_mle(x, dd), error = function(e) NULL)
    if (!is.null(f)) out[[length(out) + 1]] <- one(f)
  }
  if (!length(out)) return(NULL)
  tab <- do.call(rbind, out); tab$dAIC <- tab$AIC - min(tab$AIC)
  tab[order(tab$AIC), ]
}


# ============================ 3. LOOK AND FEEL ==========================
PAL   <- c(tas = "#E4572E", pr = "#1F7AE0", wind = "#12A37F")
RAMPS <- list(tas  = c("#FFF3E0", "#F9A66C", "#E4572E", "#7A1F0B"),
              pr   = c("#EAF3FE", "#7DB3F2", "#1F7AE0", "#0B3A78"),
              wind = c("#E6F7F1", "#7FD3B8", "#12A37F", "#07574A"))
UNITS <- c(tas = "\u00b0C", pr = "mm/day", wind = "m/s")
NAVY <- "#0F2D4A"; FIT <- "#D6336C"

theme_dash <- function() {
  theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", colour = NAVY),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "#E3EAF0"),
          axis.title = element_text(colour = "#4A5B6C"),
          plot.background = element_rect(fill = "white", colour = NA))
}

VAR_CHOICES   <- c("Temperature (\u00b0C)" = "tas", "Precipitation (mm/day)" = "pr", "Wind speed (m/s)" = "wind")
VAR_LABELS    <- setNames(names(VAR_CHOICES), VAR_CHOICES)
DIST_CHOICES  <- c("Normal" = "normal", "Gamma" = "gamma", "Gamma truncated at the wet-day threshold" = "gamma_trunc",
                   "Weibull" = "weibull", "Weibull truncated at the wet-day threshold" = "weibull_trunc",
                   "GEV (block extremes)" = "gev")
BLOCK_CHOICES <- c("Daily values" = "daily", "Annual maxima" = "annual_max", "Annual minima" = "annual_min")

CSS <- r"---(
:root{--navy:#0F2D4A;--ink:#1B2A3A;--muted:#5B6B7B;--line:#DCE5EE;--bg:#F1F5F9;--accent:#1F7AE0;}
body{background:var(--bg);color:var(--ink);font-family:'Plus Jakarta Sans',system-ui,-apple-system,'Segoe UI',sans-serif;}
.hero{background:var(--navy);color:#fff;padding:22px 28px 16px;margin:0 -15px 0 -15px;}
.hero h1{font-family:'Fraunces',Georgia,serif;font-weight:700;font-size:30px;margin:0 0 6px;}
.hero p{margin:0;color:#B9CCE0;font-size:14px;}
.stripe{height:6px;margin:0 -15px 18px -15px;background:linear-gradient(90deg,#E4572E 0 33.3%,#1F7AE0 33.3% 66.6%,#12A37F 66.6% 100%);}
.well{background:#fff;border:1px solid var(--line);border-radius:12px;box-shadow:none;}
.well label{font-weight:600;color:var(--navy);}
.nav-tabs{border-bottom:1px solid var(--line);}
.nav-tabs>li>a{color:var(--muted);font-weight:600;border:none;border-bottom:3px solid transparent;border-radius:0;margin-right:4px;}
.nav-tabs>li>a:hover{background:transparent;border:none;border-bottom:3px solid var(--line);color:var(--navy);}
.nav-tabs>li.active>a,.nav-tabs>li.active>a:hover,.nav-tabs>li.active>a:focus{color:var(--navy);background:transparent;border:none;border-bottom:3px solid var(--accent);}
.kpi-row{display:flex;gap:12px;flex-wrap:wrap;margin:14px 0;}
.kpi{flex:1 1 140px;background:#fff;border:1px solid var(--line);border-left:5px solid var(--accent);border-radius:10px;padding:10px 14px;}
.kpi-val{font-size:24px;font-weight:700;color:var(--navy);line-height:1.2;}
.kpi-lab{font-size:12.5px;color:var(--muted);}
.card{background:#fff;border:1px solid var(--line);border-radius:12px;padding:14px 18px;margin-bottom:16px;}
.card h4{margin-top:0;color:var(--navy);font-weight:700;font-size:16px;}
.note{background:#FFF8E6;border-left:5px solid #F5B83D;border-radius:8px;padding:10px 14px;margin:12px 0;font-size:14px;}
.note p{margin:0 0 6px;}
.btn-accent{background:var(--accent);color:#fff;border:none;font-weight:600;}
.btn-accent:hover,.btn-accent:focus{background:var(--navy);color:#fff;}
.table{font-size:13.5px;} .table>thead>tr>th{color:var(--navy);}
pre{background:#F7FAFC;border:1px solid var(--line);}
.btn-preset{margin:0 4px 6px 0;}
)---"

kpi <- function(label, value) div(class = "kpi", div(class = "kpi-val", value), div(class = "kpi-lab", label))

# plotly when available, else plain ggplot
plot_out <- function(id, height = "340px") {
  if (USE_PLOTLY) plotly::plotlyOutput(id, height = height) else plotOutput(id, height = height)
}
gg_render <- function(expr) {
  expr <- substitute(expr); env <- parent.frame()
  fn <- function() eval(expr, new.env(parent = env))
  if (USE_PLOTLY) plotly::renderPlotly({ plotly::ggplotly(fn()) }) else renderPlot({ fn() })
}

FORMULAS <- list(
  normal = paste0(
    "$$\\ell(\\mu,\\sigma)=-\\tfrac n2\\log(2\\pi\\sigma^2)-\\tfrac{1}{2\\sigma^2}\\sum_i (x_i-\\mu)^2$$",
    "$$\\frac{\\partial\\ell}{\\partial\\mu}=\\frac{\\sum_i(x_i-\\mu)}{\\sigma^2}=0\\;\\Rightarrow\\;\\hat\\mu=\\bar x$$",
    "$$\\frac{\\partial\\ell}{\\partial\\sigma}=-\\frac n\\sigma+\\frac{\\sum_i(x_i-\\mu)^2}{\\sigma^3}=0\\;\\Rightarrow\\;\\hat\\sigma^2=\\frac1n\\sum_i(x_i-\\bar x)^2$$"),
  gamma = paste0(
    "$$\\ell(\\alpha,\\beta)=n\\alpha\\log\\beta-n\\log\\Gamma(\\alpha)+(\\alpha-1)\\sum_i\\log x_i-\\beta\\sum_i x_i$$",
    "$$\\frac{\\partial\\ell}{\\partial\\beta}=\\frac{n\\alpha}{\\beta}-\\sum_i x_i=0\\;\\Rightarrow\\;\\hat\\beta=\\hat\\alpha/\\bar x$$",
    "$$\\frac{\\partial\\ell}{\\partial\\alpha}=n\\log\\beta-n\\psi(\\alpha)+\\sum_i\\log x_i=0\\;\\Rightarrow\\;\\log\\hat\\alpha-\\psi(\\hat\\alpha)=\\log\\bar x-\\overline{\\log x}\\ \\text{(no closed form)}$$"),
  gamma_trunc = paste0(
    "$$\\ell(\\alpha,\\beta)=\\sum_i\\log f(x_i;\\alpha,\\beta)-n\\log\\{1-F(c;\\alpha,\\beta)\\},\\quad x_i\\ge c$$",
    "<p>Here \\(c\\) is the wet-day threshold and \\(F\\) the Gamma CDF. The extra term corrects for the observations below \\(c\\) that were discarded. The score equations have no closed form and are solved numerically.</p>"),
  weibull_trunc = paste0(
    "$$\\ell(k,\\lambda)=\\sum_i\\log f(x_i;k,\\lambda)-n\\log\\{1-F(c;k,\\lambda)\\},\\quad x_i\\ge c$$",
    "<p>The Weibull density \\(f\\) is conditioned on exceeding the wet-day threshold \\(c\\). Since \\(1-F(c)=e^{-(c/\\lambda)^k}\\), the extra term is \\(+n(c/\\lambda)^k\\). The score equations are solved numerically.</p>"),
  weibull = paste0(
    "$$\\ell(k,\\lambda)=n\\log k-nk\\log\\lambda+(k-1)\\sum_i\\log x_i-\\sum_i (x_i/\\lambda)^k$$",
    "$$\\frac{\\partial\\ell}{\\partial\\lambda}=0\\;\\Rightarrow\\;\\hat\\lambda=\\Big(\\tfrac1n\\sum_i x_i^{k}\\Big)^{1/k}$$",
    "$$\\frac{\\partial\\ell}{\\partial k}=\\frac nk-n\\log\\lambda+\\sum_i\\log x_i-\\sum_i (x_i/\\lambda)^k\\log(x_i/\\lambda)=0\\ \\text{(solved numerically)}$$"),
  gev = paste0(
    "$$\\ell(\\mu,\\sigma,\\xi)=-n\\log\\sigma-(1+1/\\xi)\\sum_i\\log(1+\\xi z_i)-\\sum_i(1+\\xi z_i)^{-1/\\xi},\\quad z_i=\\tfrac{x_i-\\mu}{\\sigma},\\ 1+\\xi z_i>0$$",
    "<p>The score equations have no closed form; they are solved numerically (Nelder-Mead and Newton-Raphson).</p>")
)

justify_ui <- function(var, dist, block) {
  v <- switch(var,
              tas  = "Daily mean temperature near the equator stays in a narrow band around a stable seasonal level. It is the sum of many small influences (cloud, radiation, humidity), so it is roughly symmetric around the seasonal mean (Wilks, 2011).",
              pr   = "Daily rainfall is zero on many days and strongly right-skewed on wet days. It is treated as a dry-day probability plus a positive, skewed wet-day amount (Wilks, 2011), so only wet-day amounts are fitted here.",
              wind = "Near-surface wind speed is strictly positive and moderately right-skewed, with a lower bound at calm conditions (Justus et al., 1978).")
  d <- switch(dist,
              normal = "The Normal is the natural model for symmetric, light-tailed data such as temperature within a season. It is the only family here with closed-form MLEs, which makes it a good check on the numerical engine.",
              gamma = "The Gamma is the traditional model for wet-day rainfall amounts (Thom, 1958). The shape parameter controls skewness and the mean is shape divided by rate.",
              gamma_trunc = "Wet days are defined by a threshold, so values below it are not observed. The truncated Gamma conditions on being above the threshold, which removes the bias caused by the cutoff. If the estimates still drift as the threshold changes, the Gamma shape is not a perfect fit across light and heavy rain.",
              weibull = "The Weibull is the standard model in wind-resource assessment (Justus et al., 1978). A shape of 2 gives the Rayleigh special case.",
              weibull_trunc = "The Weibull conditioned on exceeding the wet-day threshold. For wet-day rainfall in this dataset it fits better than the Gamma by AIC, although neither fits perfectly.",
              gev = "By the Fisher-Tippett-Gnedenko theorem, suitably normalised block maxima converge to the GEV family (Coles, 2001). A positive shape means a heavy upper tail, zero is the Gumbel case, and a negative shape means a bounded tail.")
  warn <- NULL
  if (dist %in% c("gamma", "weibull") && var == "tas")
    warn <- "Gamma and Weibull are not conventional for temperature. Use them here as a comparison only."
  if (dist == "normal" && var == "pr" && block == "daily")
    warn <- "Rainfall is bounded at zero and skewed, so the Normal is a poor model here. Compare the AIC values below."
  if (dist == "gev" && block == "daily")
    warn <- "The GEV describes block extremes. Switch the sample to annual maxima or minima."
  if (block != "daily")
    v <- paste(v, "Annual extremes are one value per year, which removes most of the day-to-day autocorrelation.")
  div(class = "note", p(strong("Why this variable and model?")), p(v), p(d),
      if (!is.null(warn)) p(strong("Check: "), warn))
}

contour_base <- function(s, f, idx, level) {
  zmax <- max(s$z, na.rm = TRUE); cut <- zmax - qchisq(level, 2) / 2
  image(s$x, s$y, pmax(s$z, zmax - 15), col = hcl.colors(60, "viridis"),
        xlab = s$xlab, ylab = s$ylab, main = "Log-likelihood contours")
  contour(s$x, s$y, s$z, levels = sort(zmax - c(0.5, 2, 4, 8, 12)), add = TRUE, col = "white")
  contour(s$x, s$y, s$z, levels = cut, add = TRUE, col = "red", lwd = 3, drawlabels = FALSE)
  points(f$theta[idx[1]], f$theta[idx[2]], pch = 4, col = "red", lwd = 3, cex = 2)
}
surface_base <- function(s) {
  zmax <- max(s$z, na.rm = TRUE); zc <- pmax(s$z, zmax - 15); zc[is.na(zc)] <- zmax - 15
  persp(s$x, s$y, zc, theta = 35, phi = 25, expand = 0.6, col = "lightblue", border = NA,
        shade = 0.5, ticktype = "detailed", xlab = s$xlab, ylab = s$ylab, zlab = "log-lik",
        main = "Log-likelihood surface")
}
contour_widget <- function(s, f, idx, level) {
  zmax <- max(s$z, na.rm = TRUE); cut <- zmax - qchisq(level, 2) / 2
  zc <- pmax(s$z, zmax - 15)
  plotly::plot_ly(x = s$x, y = s$y, z = t(zc), type = "contour", colorscale = "Viridis",
                  contours = list(start = zmax - 15, end = zmax, size = 1.5), showscale = FALSE) |>
    plotly::add_trace(x = s$x, y = s$y, z = t(s$z), type = "contour", showscale = FALSE, inherit = FALSE,
                      contours = list(start = cut, end = cut, size = 1, coloring = "lines"),
                      line = list(color = "#FF2D55", width = 3),
                      colorscale = list(c(0, 1), c("#FF2D55", "#FF2D55"))) |>
    plotly::add_trace(x = unname(f$theta[idx[1]]), y = unname(f$theta[idx[2]]), type = "scatter",
                      mode = "markers", inherit = FALSE,
                      marker = list(color = "#FF2D55", size = 12, symbol = "x")) |>
    plotly::layout(xaxis = list(title = s$xlab), yaxis = list(title = s$ylab), showlegend = FALSE)
}
surface_widget <- function(s, f, idx) {
  zmax <- max(s$z, na.rm = TRUE); zc <- pmax(s$z, zmax - 15)
  plotly::plot_ly(x = s$x, y = s$y, z = t(zc), type = "surface", colorscale = "Viridis", showscale = FALSE) |>
    plotly::add_trace(x = unname(f$theta[idx[1]]), y = unname(f$theta[idx[2]]), z = f$loglik,
                      type = "scatter3d", mode = "markers", inherit = FALSE,
                      marker = list(color = "#FF2D55", size = 6)) |>
    plotly::layout(scene = list(xaxis = list(title = s$xlab), yaxis = list(title = s$ylab),
                                zaxis = list(title = "log-likelihood")), showlegend = FALSE)
}

# ================================== 4. UI ================================
ui <- fluidPage(
  tags$head(
    tags$link(rel = "stylesheet", href = "https://fonts.googleapis.com/css2?family=Fraunces:wght@600;700&family=Plus+Jakarta+Sans:wght@400;500;600;700&display=swap"),
    tags$style(HTML(CSS))),
  withMathJax(),
  uiOutput("accent_css"),
  div(class = "hero",
      h1("How does Aceh's climate behave? A maximum likelihood explorer"),
      p(HTML(sprintf("Aceh, Indonesia (%.2f&deg;N, %.2f&deg;E). NASA NEX-GDDP-CMIP6, model ACCESS-CM2, historical run %d-%d, %s daily values per variable.",
                     attr(daily, "lat"), attr(daily, "lon"), YEARS[1], YEARS[2], format(nrow(daily), big.mark = ","))))),
  div(class = "stripe"),
  sidebarLayout(
    sidebarPanel(width = 3,
                 selectInput("var", "Climate variable", VAR_CHOICES, selected = "pr"),
                 radioButtons("block", "Sample to fit", BLOCK_CHOICES),
                 checkboxGroupInput("months", "Months included", choices = setNames(1:12, month.abb),
                                    selected = 1:12, inline = TRUE),
                 div(actionButton("m_all", "All year", class = "btn-sm btn-preset"),
                     actionButton("m_peak", "Peak 3 months", class = "btn-sm btn-preset"),
                     actionButton("m_low", "Lowest 3 months", class = "btn-sm btn-preset")),
                 helpText("Peak and lowest months are found from the monthly mean of the chosen variable (for rainfall: the wettest and driest season)."),
                 conditionalPanel("input.var == 'pr' && input.block == 'daily'",
                                  numericInput("wet", "Wet-day threshold (mm/day)", value = 1, min = 0, step = 0.1)),
                 selectInput("dist", "Distribution", DIST_CHOICES, selected = "weibull_trunc"),
                 sliderInput("level", "Confidence level", min = 0.80, max = 0.99, value = 0.95, step = 0.01),
                 hr(),
                 helpText("Daily values are autocorrelated. A single season, or annual extremes, gets closer to the independence assumption behind standard MLE.")
    ),
    mainPanel(width = 9,
              tabsetPanel(id = "tabs",
                          
                          tabPanel("1. Explore data", br(),
                                   uiOutput("kpis"),
                                   div(class = "card", h4("Daily series with annual means"), plot_out("ts", "300px")),
                                   fluidRow(
                                     column(6, div(class = "card", h4("Trend of the annual mean"), plot_out("annual", "300px"))),
                                     column(6, div(class = "card", h4("Seasonal cycle by month"), plot_out("season", "300px")))),
                                   fluidRow(
                                     column(6, div(class = "card", h4("Monthly means across years"), plot_out("heat", "320px"))),
                                     column(6, div(class = "card", h4("Distribution of the selected sample"), plot_out("hist", "320px")))),
                                   fluidRow(
                                     column(6, div(class = "card", h4("Autocorrelation of the daily series"), plot_out("acfplot", "260px"))),
                                     column(6, div(class = "card", h4("Summary of the selected sample"), tableOutput("desc"))))
                          ),
                          
                          tabPanel("2. MLE engine", br(),
                                   uiOutput("fit_kpis"), uiOutput("justify"),
                                   fluidRow(
                                     column(6, div(class = "card", h4("Maximum likelihood estimates"), tableOutput("est"),
                                                   downloadButton("dl_est", "Download estimates", class = "btn-accent btn-sm"))),
                                     column(6, div(class = "card", h4("Newton-Raphson on the score equation"), tableOutput("newton"),
                                                   helpText("The score norm shrinks to zero at the root of S(theta) = 0, which is the MLE.")))),
                                   div(class = "card", h4("Log-likelihood and score equations"), uiOutput("formula"), uiOutput("gev_warn")),
                                   conditionalPanel("input.var == 'pr' && input.block == 'daily'",
                                                    div(class = "card", h4("Does the fitted shape depend on the threshold?"), tableOutput("sens"),
                                                        helpText("If the Gamma were exactly right, the shape would stay the same whatever the threshold. A steady drift means one Gamma shape does not describe both light and heavy rain."))),
                                   div(class = "card", h4("Which distribution fits this sample best?"), tableOutput("compare"),
                                       helpText("Lower AIC is better, and dAIC is the gap to the best model. For rainfall with a wet-day threshold, every family is fitted left-truncated at the threshold, so the values are comparable. A truncated Normal with a negative fitted mean behaves like a half-normal curve and has no physical meaning for rainfall, so do not choose it on AIC alone."))
                          ),
                          
                          tabPanel("3. Likelihood surface", br(),
                                   conditionalPanel("input.dist == 'gev'",
                                                    radioButtons("pair", "Parameters shown (the third is held at its MLE)",
                                                                 c("mu vs sigma" = "1,2", "mu vs xi" = "1,3", "sigma vs xi" = "2,3"), inline = TRUE)),
                                   div(class = "card", h4("Log-likelihood contours"), plot_out("contour", "460px"),
                                       helpText("Cross = MLE. Red contour = approximate joint confidence region (chi-square, 2 df). A tilted ellipse means the two estimates are correlated.")),
                                   div(class = "card", h4("Log-likelihood surface"), plot_out("surface3d", "460px"))
                          ),
                          
                          tabPanel("4. Inference", br(),
                                   fluidRow(
                                     column(4, div(class = "card", h4("Observed Fisher information"), tableOutput("info"))),
                                     column(4, div(class = "card", h4("Covariance (inverse information)"), tableOutput("cov"))),
                                     column(4, div(class = "card", h4("Parameter correlation"), tableOutput("corr")))),
                                   div(class = "card", h4("Wald vs profile-likelihood confidence intervals"), tableOutput("ci"),
                                       helpText("Asymmetry = (upper - MLE) / (MLE - lower) for the profile interval. A Wald interval is always symmetric, so it is exactly 1.")),
                                   div(class = "card", h4("Serial dependence check"), verbatimTextOutput("ess")),
                                   div(class = "card", h4("Profile log-likelihood"), uiOutput("param_ui"), plot_out("profplot", "360px"),
                                       helpText("Solid = profile log-likelihood. Dashed = Wald (quadratic) approximation. Dotted red = cutoff. Vertical lines = interval limits.")),
                                   conditionalPanel("input.dist == 'gev'",
                                                    div(class = "card", h4("Return levels (GEV)"),
                                                        fluidRow(column(4, numericInput("rp", "Return period (years)", value = 50, min = 2, step = 1)),
                                                                 column(4, br(), actionButton("rl_go", "Compute return-level intervals", class = "btn-accent"))),
                                                        tableOutput("rl_table"), plot_out("rl_plot", "340px")))
                          ),
                          
                          tabPanel("5. Diagnostics", br(),
                                   div(class = "card", h4("Goodness of fit"), verbatimTextOutput("gof"),
                                       fluidRow(column(4, numericInput("nboot", "Bootstrap simulations", value = 100, min = 20, max = 500, step = 20)),
                                                column(4, br(), actionButton("boot_go", "Run bootstrap p-value", class = "btn-accent"))),
                                       helpText("The bootstrap re-fits the model to data simulated from the fitted model, which corrects the KS p-value for estimated parameters. It still assumes independent observations.")),
                                   fluidRow(
                                     column(6, div(class = "card", h4("Fitted density on the histogram"), plot_out("dens", "320px"))),
                                     column(6, div(class = "card", h4("Empirical vs fitted CDF"), plot_out("ecdf", "320px")))),
                                   fluidRow(
                                     column(6, div(class = "card", h4("Q-Q plot"), plot_out("qq", "320px"))),
                                     column(6, div(class = "card", h4("P-P plot"), plot_out("pp", "320px")))),
                                   fluidRow(
                                     column(4, div(class = "card", h4("Residuals in order"), plot_out("res_idx", "280px"))),
                                     column(4, div(class = "card", h4("Residual Q-Q (Normal)"), plot_out("res_qq", "280px"))),
                                     column(4, div(class = "card", h4("Residual autocorrelation"), plot_out("res_acf", "280px")))),
                                   helpText("Quantile residuals are Normal(0,1) noise when the model fits. Remaining autocorrelation means the model ignores day-to-day persistence.")
                          ),
                          
                          tabPanel("About and methods", br(),
                                   div(class = "card", h4("Data"),
                                       p("NASA Global Daily Downscaled Projections (NEX-GDDP-CMIP6), historical simulation of the ACCESS-CM2 climate model, downloaded through ClimateDataDownload.com for a grid cell near Banda Aceh, Sumatra, Indonesia. Variables: near-surface air temperature (tas), precipitation (pr) and near-surface wind speed (sfcWind). Daily values for 1985-2014."),
                                       p("These are model simulations of the historical climate, not station observations, so individual days do not correspond to real weather. Their statistical distribution is what is analysed.")),
                                   div(class = "card", h4("Method"),
                                       tags$ul(
                                         tags$li("Maximum likelihood by Nelder-Mead optimisation with a restart, checked by Newton-Raphson on the score equation."),
                                         tags$li("Observed Fisher information from the numerical Hessian at the MLE. Standard errors are the square roots of the diagonal of its inverse."),
                                         tags$li("Profile-likelihood intervals from the cutoff l_max minus half the chi-square quantile with 1 df, compared with Wald intervals."),
                                         tags$li("GEV return levels with Wald (delta method) and profile-likelihood intervals, using a return-level reparameterisation."),
                                         tags$li("Diagnostics: Q-Q, P-P, empirical vs fitted CDF, quantile residuals, KS statistic with a parametric bootstrap p-value."),
                                         tags$li("Temporal dependence is handled with season filters, annual block extremes, and an effective-sample-size warning."))),
                                   div(class = "card", h4("Limitations"),
                                       tags$ul(
                                         tags$li("One climate model and one grid cell."),
                                         tags$li("Daily values are strongly autocorrelated, so daily-sample standard errors are too small."),
                                         tags$li("Annual extremes give only 30 values, so extreme-value intervals are wide."),
                                         tags$li("The bootstrap p-value assumes independent observations."))),
                                   div(class = "card", h4("References"),
                                       p("Thrasher, B. et al. (2022). NASA Global Daily Downscaled Projections, CMIP6. Scientific Data 9, 262."),
                                       p("Coles, S. (2001). An Introduction to Statistical Modeling of Extreme Values. Springer."),
                                       p("Wilks, D. S. (2011). Statistical Methods in the Atmospheric Sciences, 3rd ed. Academic Press."),
                                       p("Thom, H. C. S. (1958). A note on the gamma distribution. Monthly Weather Review 86(4), 117-122."),
                                       p("Justus, C. G. et al. (1978). Methods for estimating wind speed frequency distributions. Journal of Applied Meteorology 17(3), 350-353."),
                                       p("Venzon, D. J. and Moolgavkar, S. H. (1988). A method for computing profile-likelihood-based confidence intervals. Applied Statistics 37(1), 87-94."),
                                       p("Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals. Journal of Computational and Graphical Statistics 5(3), 236-244.")),
                                   div(class = "card", h4("Team"), p("STS3409 Computational Statistics, Group Assignment 1. MUHAMMAD IKHWAN BIN JALALUDDIN 2. MUHAMMAD ZHARIF BIN NUZUL AZAM 3.KRISHEN A/L SURESH."))
                          )
              )
    )
  )
)

# ============================== 5. SERVER ================================
server <- function(input, output, session) {
  
  acc <- reactive(unname(PAL[input$var]))
  output$accent_css <- renderUI(tags$style(HTML(sprintf(":root{--accent:%s;}", acc()))))
  
  observeEvent(input$m_all,  updateCheckboxGroupInput(session, "months", selected = 1:12))
  observeEvent(input$m_peak, updateCheckboxGroupInput(session, "months", selected = top_months(daily, input$var, TRUE)))
  observeEvent(input$m_low,  updateCheckboxGroupInput(session, "months", selected = top_months(daily, input$var, FALSE)))
  
  months_sel <- reactive({ req(input$months); as.integer(input$months) })
  wet_val <- reactive(if (input$var == "pr" && input$block == "daily") input$wet else NULL)
  
  x <- reactive(get_series(daily, input$var, months_sel(), wet_val(), input$block))
  
  dist_obj <- reactive({
    if (input$dist %in% c("gamma_trunc", "weibull_trunc")) {
      validate(need(input$var == "pr" && input$block == "daily", "Truncated models apply to daily precipitation only."))
      validate(need(isTRUE(input$wet > 0), "Set a wet-day threshold above 0."))
      if (input$dist == "gamma_trunc") make_gamma_trunc(input$wet) else make_trunc(dist_registry$weibull, input$wet)
    } else dist_registry[[input$dist]]
  })
  
  fit <- reactive({
    xx <- x(); d <- dist_obj()
    validate(need(length(xx) >= 10, "Fewer than 10 observations: widen the season or change the sample type."))
    if (input$dist %in% c("gamma", "gamma_trunc", "weibull", "weibull_trunc"))
      validate(need(all(xx > 0), "Gamma and Weibull need strictly positive data. For rainfall, set a wet-day threshold above 0."))
    tryCatch(fit_mle(xx, d),
             error = function(e) validate(need(FALSE, paste("Fit failed:", conditionMessage(e)))))
  })
  
  thin <- function(d, m = 2000) if (nrow(d) > m) d[unique(round(seq(1, nrow(d), length.out = m))), ] else d
  nbins <- function(n) if (n < 100) 10 else 40
  
  # ---------- 1. Explore data ----------
  output$kpis <- renderUI({
    v <- daily[[input$var]]; u <- UNITS[[input$var]]
    r1 <- acf(v, lag.max = 1, plot = FALSE)$acf[2]
    div(class = "kpi-row",
        kpi("daily values", format(length(v), big.mark = ",")),
        kpi("years", length(unique(daily$year))),
        kpi(paste("mean,", u), sprintf("%.2f", mean(v))),
        kpi(paste("std. deviation,", u), sprintf("%.2f", sd(v))),
        kpi(paste("maximum,", u), sprintf("%.2f", max(v))),
        kpi("lag-1 autocorrelation", sprintf("%.2f", r1)))
  })
  output$ts <- gg_render({
    d <- daily; d$v <- d[[input$var]]
    a <- aggregate(v ~ year, d, mean); a$date <- as.Date(paste0(a$year, "-07-01"))
    ggplot(d, aes(date, v)) + geom_line(colour = acc(), alpha = 0.35, linewidth = 0.25) +
      geom_line(data = a, aes(date, v), colour = NAVY, linewidth = 0.9) +
      labs(x = NULL, y = VAR_LABELS[[input$var]]) + theme_dash()
  })
  output$annual <- gg_render({
    d <- daily; d$v <- d[[input$var]]
    a <- aggregate(v ~ year, d, mean); b <- coef(lm(v ~ year, a))[["year"]]
    ggplot(a, aes(year, v)) + geom_point(colour = acc(), size = 2) +
      geom_smooth(method = "lm", formula = y ~ x, colour = NAVY, fill = acc(), alpha = 0.15) +
      labs(x = NULL, y = VAR_LABELS[[input$var]], title = sprintf("Linear trend: %+.4f %s per year", b, UNITS[[input$var]])) +
      theme_dash()
  })
  output$season <- gg_render({
    d <- daily; d$v <- d[[input$var]]; d$m <- factor(d$month, levels = 1:12, labels = month.abb)
    ggplot(d, aes(m, v)) + geom_boxplot(outlier.size = 0.3, fill = acc(), alpha = 0.45, colour = NAVY) +
      labs(x = NULL, y = VAR_LABELS[[input$var]]) + theme_dash()
  })
  output$heat <- gg_render({
    d <- daily; d$v <- d[[input$var]]
    a <- aggregate(v ~ year + month, d, mean); a$m <- factor(a$month, levels = 1:12, labels = month.abb)
    ggplot(a, aes(m, year, fill = v)) + geom_tile(colour = "white", linewidth = 0.3) +
      scale_fill_gradientn(colours = RAMPS[[input$var]], name = UNITS[[input$var]]) +
      labs(x = NULL, y = NULL) + theme_dash()
  })
  output$hist <- gg_render({
    ggplot(data.frame(v = x()), aes(v)) +
      geom_histogram(bins = nbins(length(x())), fill = acc(), colour = "white", alpha = 0.85) +
      labs(x = VAR_LABELS[[input$var]], y = "Count") + theme_dash()
  })
  output$acfplot <- gg_render({
    v <- daily[[input$var]]; a <- acf(v, lag.max = 60, plot = FALSE)
    d <- data.frame(lag = as.numeric(a$lag)[-1], acf = as.numeric(a$acf)[-1]); ci <- 1.96 / sqrt(length(v))
    ggplot(d, aes(lag, acf)) + geom_col(fill = acc(), width = 0.6) +
      geom_hline(yintercept = c(-ci, ci), colour = FIT, linetype = "dashed") +
      labs(x = "Lag (days)", y = "Autocorrelation") + theme_dash()
  })
  output$desc <- renderTable({
    xx <- x()
    data.frame(Statistic = c("n", "Mean", "SD", "Min", "Median", "Max"),
               Value = signif(c(length(xx), mean(xx), sd(xx), min(xx), median(xx), max(xx)), 5))
  })
  
  # ---------- 2. MLE engine ----------
  output$fit_kpis <- renderUI({
    f <- fit()
    div(class = "kpi-row",
        kpi("observations", format(f$n, big.mark = ",")),
        kpi("log-likelihood", sprintf("%.2f", f$loglik)),
        kpi("AIC", sprintf("%.1f", f$aic)),
        kpi("BIC", sprintf("%.1f", f$bic)),
        kpi("optimiser converged", if (f$converged) "yes" else "no"))
  })
  output$justify <- renderUI(justify_ui(input$var, input$dist, input$block))
  est_tab <- reactive({
    f <- fit()
    data.frame(Parameter = names(f$theta), MLE = unname(f$theta), SE = unname(f$se), Score = unname(f$score))
  })
  output$est <- renderTable(est_tab(), digits = 5)
  output$dl_est <- downloadHandler(
    filename = function() paste0("mle_", input$var, "_", input$dist, ".csv"),
    content = function(file) write.csv(est_tab(), file, row.names = FALSE))
  output$newton <- renderTable({
    tryCatch(newton_score(x(), dist_obj())$trace, error = function(e) NULL)
  }, digits = 6)
  output$formula <- renderUI(withMathJax(HTML(FORMULAS[[input$dist]])))
  output$gev_warn <- renderUI({
    if (input$dist == "gev" && input$block == "daily")
      div(style = "color:#b30000;", strong("Note:"),
          "the GEV is the limit law for block maxima. Switch the sample to annual maxima or minima.")
  })
  output$sens <- renderTable({
    validate(need(input$var == "pr" && input$block == "daily", "Daily precipitation only."))
    do.call(rbind, lapply(c(0.5, 1, 1.5, 2, 3, 5), function(c0) {
      xx <- get_series(daily, "pr", months_sel(), c0, "daily")
      f <- tryCatch(fit_mle(xx, make_gamma_trunc(c0)), error = function(e) NULL)
      if (is.null(f)) return(NULL)
      data.frame(Threshold = c0, n = f$n, Shape = unname(f$theta[1]), Rate = unname(f$theta[2]),
                 Mean = unname(f$theta[1] / f$theta[2]))
    }))
  }, digits = 3)
  output$compare <- renderTable({
    xx <- x(); validate(need(length(xx) >= 10, "Not enough observations."))
    wet <- wet_val()
    withProgress(message = "Comparing distributions...", value = 0.5, compare_fits(xx, wet))
  }, digits = 2)
  
  # ---------- 3. Likelihood surface ----------
  pair_idx <- reactive({
    if (input$dist == "gev") as.integer(strsplit(input$pair, ",")[[1]]) else c(1L, 2L)
  })
  surf <- reactive({ idx <- pair_idx(); loglik_surface(fit(), idx[1], idx[2], n = 50) })
  
  output$contour <- if (USE_PLOTLY) {
    plotly::renderPlotly(contour_widget(surf(), fit(), pair_idx(), input$level))
  } else renderPlot(contour_base(surf(), fit(), pair_idx(), input$level))
  output$surface3d <- if (USE_PLOTLY) {
    plotly::renderPlotly(surface_widget(surf(), fit(), pair_idx()))
  } else renderPlot(surface_base(surf()))
  
  # ---------- 4. Inference ----------
  output$info <- renderTable(signif(fit()$info, 5), rownames = TRUE, digits = 5)
  output$cov  <- renderTable(signif(fit()$cov, 5),  rownames = TRUE, digits = 5)
  output$corr <- renderTable(round(cov2cor(fit()$cov), 3), rownames = TRUE, digits = 3)
  
  profs <- reactive({
    f <- fit(); np <- length(f$theta)
    withProgress(message = "Computing profile likelihoods...", {
      lapply(seq_len(np), function(k) {
        incProgress(1 / np)
        tryCatch(profile_ll(f, k, n_grid = 50, span = 5), error = function(e) NULL)
      })
    })
  })
  
  output$ci <- renderTable({
    f <- fit(); w <- wald_ci(f, input$level); P <- profs()
    pc <- t(sapply(seq_along(P), function(k)
      if (is.null(P[[k]])) c(NA_real_, NA_real_) else unname(profile_ci(P[[k]], input$level)[1:2])))
    data.frame(Parameter = names(f$theta), MLE = unname(f$theta), SE = unname(f$se),
               Wald_lower = unname(w[, 3]), Wald_upper = unname(w[, 4]),
               Profile_lower = pc[, 1], Profile_upper = pc[, 2],
               Asymmetry = (pc[, 2] - f$theta) / (f$theta - pc[, 1]))
  }, digits = 4)
  
  output$ess <- renderText({
    f <- fit()
    if (input$block == "daily") {
      r1 <- unname(eff_sample_size(daily[[input$var]])["rho1"])
      neff <- f$n * (1 - r1) / (1 + r1)
      sprintf(paste0("Lag-1 autocorrelation of the full daily series: %.3f\n",
                     "Nominal n = %d; effective n (AR(1) approximation) = %.0f\n",
                     "Standard errors assume independence, so they are too small by roughly a factor of %.1f."),
              r1, f$n, neff, sqrt(f$n / neff))
    } else {
      e <- eff_sample_size(f$x)
      sprintf("Annual block values: n = %d, lag-1 autocorrelation = %.3f (close to 0 supports independence).",
              f$n, unname(e["rho1"]))
    }
  })
  
  output$param_ui <- renderUI(selectInput("pk", "Parameter to profile", names(fit()$theta)))
  output$profplot <- gg_render({
    f <- fit(); k <- match(input$pk, names(f$theta)); req(!is.na(k))
    P <- profs()[[k]]; req(P)
    ci <- profile_ci(P, input$level); w <- unname(wald_ci(f, input$level)[k, 3:4])
    P$wald <- f$loglik - 0.5 * ((P$theta - f$theta[[k]]) / f$se[[k]])^2
    vl <- na.omit(c(unname(ci["lower"]), unname(ci["upper"])))
    ggplot(P, aes(theta, ll)) +
      geom_line(colour = acc(), linewidth = 1.1) +
      geom_line(aes(y = wald), linetype = "dashed", colour = "grey40") +
      geom_hline(yintercept = unname(ci["cutoff"]), colour = FIT, linetype = "dotted") +
      geom_vline(xintercept = vl, colour = acc(), linetype = "dotted") +
      geom_vline(xintercept = w, colour = "grey40", linetype = "dotted") +
      coord_cartesian(ylim = c(f$loglik - 8, f$loglik + 0.5)) +
      labs(x = input$pk, y = "Profile log-likelihood") + theme_dash()
  })
  
  rl <- eventReactive(input$rl_go, {
    validate(need(input$dist == "gev", "Select the GEV distribution."))
    f <- fit()
    withProgress(message = "Profiling the return level...", {
      list(wald = wald_return_level(f, input$rp, input$level),
           prof = profile_return_level(f$x, input$rp, input$level))
    })
  })
  output$rl_table <- renderTable({
    r <- rl(); p <- r$prof; est <- unname(p$fit$theta[1])
    lo <- unname(p$ci["lower"]); up <- unname(p$ci["upper"])
    data.frame(Method = c("Wald (delta method)", "Profile likelihood"),
               Estimate = c(unname(r$wald["estimate"]), est),
               Lower = c(unname(r$wald["lower"]), lo),
               Upper = c(unname(r$wald["upper"]), up),
               Asymmetry = c(1, (up - est) / (est - lo)))
  }, digits = 3)
  output$rl_plot <- gg_render({
    r <- rl(); P <- r$prof$profile; ci <- r$prof$ci
    P$wald <- max(P$ll) - 0.5 * ((P$theta - unname(r$wald["estimate"])) / unname(r$wald["se"]))^2
    ggplot(P, aes(theta, ll)) +
      geom_line(colour = acc(), linewidth = 1.1) +
      geom_line(aes(y = wald), linetype = "dashed", colour = "grey40") +
      geom_hline(yintercept = unname(ci["cutoff"]), colour = FIT, linetype = "dotted") +
      coord_cartesian(ylim = c(max(P$ll) - 8, max(P$ll) + 0.5)) +
      labs(x = paste0(input$rp, "-year return level (", UNITS[[input$var]], ")"), y = "Profile log-likelihood") +
      theme_dash()
  })
  
  # ---------- 5. Diagnostics ----------
  dg <- reactive(diagnostics_data(fit()))
  
  boot_gof <- eventReactive(input$boot_go, {
    f <- fit(); B <- input$nboot; D0 <- unname(gof_ks(f)["D"]); Db <- rep(NA_real_, B)
    withProgress(message = "Parametric bootstrap...", value = 0, {
      for (b in seq_len(B)) {
        xs <- f$dist$q(runif(f$n), f$theta)
        f2 <- tryCatch(fit_mle(xs, f$dist), error = function(e) NULL)
        if (!is.null(f2)) Db[b] <- unname(gof_ks(f2)["D"])
        if (b %% 5 == 0) incProgress(5 / B)
      }
    })
    list(D0 = D0, p = mean(Db >= D0, na.rm = TRUE), B = sum(!is.na(Db)))
  })
  output$gof <- renderText({
    k <- gof_ks(fit()); b <- tryCatch(boot_gof(), error = function(e) NULL)
    s <- sprintf("Kolmogorov-Smirnov: D = %.4f, naive p = %.4f (optimistic, parameters were estimated from the same data)", k["D"], k["p_value"])
    if (!is.null(b)) s <- paste0(s, sprintf("\nParametric bootstrap p-value = %.3f (%d simulations)", b$p, b$B))
    s
  })
  output$dens <- gg_render({
    f <- fit()
    dens <- function(z) vapply(z, function(zz) exp(f$dist$ld(zz, f$theta)), numeric(1))
    ggplot(data.frame(v = f$x), aes(v)) +
      geom_histogram(aes(y = after_stat(density)), bins = nbins(f$n), fill = acc(), alpha = 0.35, colour = "white") +
      stat_function(fun = dens, n = 300, colour = FIT, linewidth = 1.1) +
      labs(x = VAR_LABELS[[input$var]], y = "Density") + theme_dash()
  })
  output$ecdf <- gg_render({
    d <- thin(dg()$ecdf)
    ggplot(d, aes(x)) + geom_step(aes(y = empirical), colour = NAVY) +
      geom_line(aes(y = fitted), colour = FIT, linewidth = 1) +
      labs(x = VAR_LABELS[[input$var]], y = "CDF") + theme_dash()
  })
  output$qq <- gg_render({
    ggplot(thin(dg()$qq), aes(theoretical, empirical)) + geom_point(colour = acc(), alpha = 0.55, size = 1.2) +
      geom_abline(slope = 1, intercept = 0, colour = FIT) +
      labs(x = "Theoretical quantiles", y = "Empirical quantiles") + theme_dash()
  })
  output$pp <- gg_render({
    ggplot(thin(dg()$pp), aes(theoretical, empirical)) + geom_point(colour = acc(), alpha = 0.55, size = 1.2) +
      geom_abline(slope = 1, intercept = 0, colour = FIT) +
      labs(x = "Fitted CDF", y = "Empirical CDF") + theme_dash()
  })
  qres <- reactive({
    f <- fit(); u <- f$dist$p(f$x, f$theta)
    qnorm(pmin(pmax(u, 1e-10), 1 - 1e-10))
  })
  output$res_idx <- gg_render({
    r <- qres(); d <- thin(data.frame(i = seq_along(r), r = r))
    ggplot(d, aes(i, r)) + geom_point(colour = acc(), alpha = 0.45, size = 0.9) +
      geom_hline(yintercept = 0, colour = FIT) + labs(x = "Observation order", y = "Quantile residual") + theme_dash()
  })
  output$res_qq <- gg_render({
    r <- sort(qres()); d <- thin(data.frame(t = qnorm((seq_along(r) - 0.5) / length(r)), r = r))
    ggplot(d, aes(t, r)) + geom_point(colour = acc(), alpha = 0.55, size = 1.2) +
      geom_abline(slope = 1, intercept = 0, colour = FIT) +
      labs(x = "N(0,1) quantiles", y = "Residual quantiles") + theme_dash()
  })
  output$res_acf <- gg_render({
    r <- qres(); a <- acf(r, lag.max = min(30, floor(length(r) / 3)), plot = FALSE)
    d <- data.frame(lag = as.numeric(a$lag)[-1], acf = as.numeric(a$acf)[-1]); ci <- 1.96 / sqrt(length(r))
    ggplot(d, aes(lag, acf)) + geom_col(fill = acc(), width = 0.6) +
      geom_hline(yintercept = c(-ci, ci), colour = FIT, linetype = "dashed") +
      labs(x = "Lag", y = "Autocorrelation") + theme_dash()
  })
}

shinyApp(ui, server)

