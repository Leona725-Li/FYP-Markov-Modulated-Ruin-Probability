###############################################################################
# FYP: Numerical Analysis of Ultimate Ruin Probability
# Markov-Modulated Jump-Diffusion Risk Model
#
# Three-regime literature baseline + three-component hyperexponential extension.
# The baseline reproduces Bu, Cao, Sun & Jiang (2026), Table 5.1.
# The extension preserves the baseline mean claim size and premium inputs.
# Base R only (no external packages required).
#
# Main outputs on the actual Windows Desktop:
#   FYP_Ruin_Analysis/
#     01_CSV_Results/
#     02_Figures/                 (six publication-style PNG figures)
#     03_Stability_Analysis/
#     04_Monte_Carlo/
#     05_Baseline_Reproduction/   (created if a baseline is supplied)
#     README_results.txt
#     R_session_info.txt
#     analysis_results.rds
#   FYP_Ruin_Analysis.zip
#
# IMPORTANT:
# 1. Baseline inputs are taken from Bu, Cao, Sun & Jiang (2026), Table 5.1.
# 2. The three-component extension is a mean-preserving construction, not a
#    parameter table reported in the reference paper.
# 3. Finite-horizon Monte Carlo estimates are not ultimate ruin probabilities;
#    they are finite-horizon benchmarks with 95% confidence intervals.
###############################################################################

# =============================================================================
# 0. Palette, paths, and general utilities
# =============================================================================

# Explicit Desktop location supplied by the user. Forward slashes are valid
# in Windows R paths and avoid backslash-escaping problems.
FYP_DESKTOP_DIR <- "E:/360MoveData/Users/Lenovo/Desktop"

palette_fyp <- list(
  purple         = "#655675",
  lavender       = "#9382A3",
  pale_lavender  = "#C0B3CD",
  light_lavender = "#E4DCEB",
  rose           = "#A96F80",
  dusty_rose     = "#CF9CAA",
  blush          = "#E8C9CE",
  sage           = "#A7B6A1",
  grid           = "#E9E6EC",
  text           = "#4A4453",
  white          = "#FFFFFF"
)

state_palette <- c(
  palette_fyp$purple, palette_fyp$rose, palette_fyp$sage,
  palette_fyp$lavender, palette_fyp$dusty_rose, palette_fyp$pale_lavender
)

soft_palette <- c(
  palette_fyp$lavender, palette_fyp$dusty_rose, palette_fyp$sage,
  palette_fyp$pale_lavender, palette_fyp$blush, palette_fyp$light_lavender
)

get_state_colors <- function(m) {
  if (m <= length(state_palette)) state_palette[seq_len(m)] else {
    grDevices::colorRampPalette(state_palette)(m)
  }
}

get_soft_state_colors <- function(m) {
  if (m <= length(soft_palette)) soft_palette[seq_len(m)] else {
    grDevices::colorRampPalette(soft_palette)(m)
  }
}

make_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(path)) {
    stop("Could not create directory: ", path)
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

clear_generated_dir <- function(path) {
  # Clears only the contents of a dedicated output subfolder created by this script.
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(path, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  if (length(entries)) unlink(entries, recursive = TRUE, force = TRUE)
  invisible(path)
}

get_desktop <- function() {
  # Use the exact Desktop path supplied by the user first.
  if (dir.exists(FYP_DESKTOP_DIR)) {
    return(normalizePath(FYP_DESKTOP_DIR, winslash = "/", mustWork = TRUE))
  }

  # Fall back to Windows' registered Desktop only if the supplied path is absent.
  if (.Platform$OS.type == "windows") {
    ps <- Sys.which("powershell.exe")
    if (nzchar(ps)) {
      cmd <- "[Environment]::GetFolderPath('Desktop')"
      ans <- tryCatch(
        system2(ps, c("-NoProfile", "-Command", shQuote(cmd)),
                stdout = TRUE, stderr = FALSE),
        error = function(e) character(0)
      )
      ans <- trimws(paste(ans, collapse = ""))
      if (nzchar(ans) && dir.exists(ans)) {
        return(normalizePath(ans, winslash = "/", mustWork = TRUE))
      }
    }
  }

  home <- path.expand("~")
  candidates <- unique(c(
    file.path(Sys.getenv("USERPROFILE"), "Desktop"),
    file.path(Sys.getenv("OneDrive"), "Desktop"),
    file.path(Sys.getenv("OneDriveCommercial"), "Desktop"),
    file.path(Sys.getenv("OneDriveConsumer"), "Desktop"),
    file.path(home, "Desktop")
  ))
  candidates <- candidates[nzchar(candidates)]
  existing <- candidates[dir.exists(candidates)]
  if (length(existing)) {
    return(normalizePath(existing[1], winslash = "/", mustWork = TRUE))
  }

  stop(
    "The Desktop folder could not be located automatically. ",
    "Run get_desktop() to diagnose, or pass desktop_dir='C:/.../Desktop' ",
    "to run_complete_analysis()."
  )
}

trap_weights <- function(x) {
  n <- length(x)
  if (n < 2L) stop("The numerical grid must contain at least two points.")
  dx <- diff(x)
  if (any(!is.finite(dx)) || any(dx <= 0)) {
    stop("The numerical grid must be strictly increasing.")
  }
  w <- numeric(n)
  w[1] <- dx[1] / 2
  w[n] <- dx[n - 1] / 2
  if (n > 2L) {
    for (k in 2:(n - 1L)) {
      w[k] <- (dx[k - 1L] + dx[k]) / 2
    }
  }
  w
}

weighted_norm <- function(F, grid, weights, eta) {
  if (is.vector(F)) F <- matrix(F, ncol = 1)
  weighted_abs <- sweep(
    abs(F), 1, exp(eta * grid) * weights, "*"
  )
  max(colSums(weighted_abs))
}

wilson_ci <- function(k, n, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  phat <- k / n
  den <- 1 + z^2 / n
  ctr <- (phat + z^2 / (2 * n)) / den
  half <- z * sqrt(
    phat * (1 - phat) / n + z^2 / (4 * n^2)
  ) / den
  c(lower = max(0, ctr - half), upper = min(1, ctr + half))
}

clamp_probability <- function(x, label, tolerance = 1e-7) {
  if (any(!is.finite(x))) {
    stop(label, " contains non-finite values.")
  }
  if (min(x) < -tolerance || max(x) > 1 + tolerance) {
    stop(
      label, " has values outside [0,1] beyond numerical tolerance. ",
      "Inspect the grid, roots, and quadrature accuracy; values were not ",
      "silently truncated."
    )
  }
  x[x < 0] <- 0
  x[x > 1] <- 1
  x
}

png_open <- function(path, width = 2600, height = 1800, res = 260) {
  bitmap_type <- if (capabilities("cairo")) "cairo" else getOption("bitmapType")
  grDevices::png(
    filename = path, width = width, height = height,
    res = res, bg = palette_fyp$white, type = bitmap_type
  )
}

close_plot_device <- function() {
  if (grDevices::dev.cur() > 1L) grDevices::dev.off()
}

# =============================================================================
# 1. Model input and validation
# =============================================================================

make_model <- function(Q, mu, sigma, lambda, p, theta,
                       state_labels = paste("State", seq_along(mu))) {
  model <- list(
    Q = as.matrix(Q),
    mu = as.numeric(mu),
    sigma = as.numeric(sigma),
    lambda = as.numeric(lambda),
    p = p,
    theta = theta,
    state_labels = as.character(state_labels)
  )
  model$m <- length(model$mu)

  # Sort rates in descending order and keep their mixture weights paired.
  for (i in seq_len(model$m)) {
    ord <- order(model$theta[[i]], decreasing = TRUE)
    model$theta[[i]] <- as.numeric(model$theta[[i]][ord])
    model$p[[i]] <- as.numeric(model$p[[i]][ord])
  }

  validate_model(model)
  class(model) <- "ruin_model"
  model
}

validate_model <- function(model, require_positive_net_profit = TRUE) {
  Q <- model$Q
  m <- length(model$mu)

  if (!is.matrix(Q) || nrow(Q) != m || ncol(Q) != m) {
    stop("Q must be an m by m generator matrix.")
  }
  if (m < 2L) stop("At least two economic states are required.")
  if (length(model$sigma) != m || length(model$lambda) != m ||
      length(model$p) != m || length(model$theta) != m) {
    stop("The lengths of mu, sigma, lambda, p and theta must agree.")
  }
  if (length(model$state_labels) != m) {
    stop("state_labels must have one label for each economic state.")
  }
  if (any(!is.finite(Q)) || any(!is.finite(model$mu)) ||
      any(!is.finite(model$sigma)) || any(!is.finite(model$lambda))) {
    stop("All model parameters must be finite.")
  }
  if (any(model$sigma <= 0)) {
    stop("This implementation assumes sigma_i > 0 in every state.")
  }
  if (any(model$lambda < 0)) {
    stop("Claim-arrival intensities lambda_i must be non-negative.")
  }
  if (any(Q[row(Q) != col(Q)] < 0)) {
    stop("Off-diagonal transition rates q_ij must be non-negative.")
  }
  if (any(diag(Q) >= 0)) {
    stop("Diagonal elements of Q must be negative for every state.")
  }
  if (max(abs(rowSums(Q))) > 1e-9) {
    stop("Rows of the generator matrix Q must sum to zero.")
  }

  for (i in seq_len(m)) {
    if (length(model$p[[i]]) < 2L ||
        length(model$p[[i]]) != length(model$theta[[i]])) {
      stop("Each state needs matching p and theta vectors with at least two components.")
    }
    if (any(!is.finite(model$p[[i]])) ||
        any(model$p[[i]] <= 0) ||
        abs(sum(model$p[[i]]) - 1) > 1e-9) {
      stop("Each mixture-weight vector must be positive and sum to one.")
    }
    if (any(!is.finite(model$theta[[i]])) ||
        any(model$theta[[i]] <= 0) ||
        any(diff(model$theta[[i]]) >= 0)) {
      stop("Each theta vector must be positive and strictly decreasing.")
    }
  }

  q_leave <- -diag(Q)
  if (any(q_leave <= 0)) {
    stop("Each state must have a positive regime-leaving rate q_i.")
  }

  net_profit <- vapply(seq_len(m), function(i) {
    model$mu[i] - model$lambda[i] *
      sum(model$p[[i]] / model$theta[[i]])
  }, numeric(1))

  if (require_positive_net_profit && any(net_profit <= 0)) {
    bad <- which(net_profit <= 0)
    stop(
      "The statewise net profit condition fails in state(s): ",
      paste(bad, collapse = ", "),
      ". Require mu_i - lambda_i E[J_i] > 0."
    )
  }

  invisible(TRUE)
}

state_parameters <- function(model, i) {
  list(
    mu = model$mu[i],
    sigma = model$sigma[i],
    lambda = model$lambda[i],
    p = model$p[[i]],
    theta = model$theta[[i]],
    q = -model$Q[i, i]
  )
}

q_state <- function(model, i) -model$Q[i, i]

laplace_exponent <- function(alpha, par) {
  jump_transform <- sum(par$p * par$theta / (alpha + par$theta))
  (par$sigma^2 / 2) * alpha^2 +
    par$mu * alpha +
    par$lambda * (jump_transform - 1)
}

# =============================================================================
# 2. Characteristic polynomial and characteristic roots
# =============================================================================

poly_multiply <- function(a, b) {
  out <- numeric(length(a) + length(b) - 1L)
  for (i in seq_along(a)) {
    for (j in seq_along(b)) {
      out[i + j - 1L] <- out[i + j - 1L] + a[i] * b[j]
    }
  }
  out
}

poly_add <- function(a, b) {
  n <- max(length(a), length(b))
  out <- numeric(n)
  out[seq_along(a)] <- out[seq_along(a)] + a
  out[seq_along(b)] <- out[seq_along(b)] + b
  out
}

poly_evaluate <- function(x, coefficients) {
  # Horner evaluation; coefficients are stored in ascending powers.
  ans <- 0
  for (a in rev(coefficients)) ans <- ans * x + a
  ans
}

characteristic_polynomial <- function(par, q) {
  if (q < 0) stop("q must be non-negative.")

  theta <- par$theta
  p <- par$p
  lambda <- par$lambda
  mu <- par$mu
  sigma <- par$sigma
  ncomp <- length(theta)

  # D(alpha) = product_r (alpha + theta_r).
  D <- 1
  for (r in seq_len(ncomp)) {
    D <- poly_multiply(D, c(theta[r], 1))
  }

  # [(sigma^2/2) alpha^2 + mu alpha - (lambda + q)] D(alpha).
  A <- c(-(lambda + q), mu, sigma^2 / 2)
  g <- poly_multiply(A, D)

  # Add lambda * sum_r p_r theta_r product_{s != r}(alpha+theta_s).
  for (r in seq_len(ncomp)) {
    D_without_r <- 1
    other <- setdiff(seq_len(ncomp), r)
    for (s in other) {
      D_without_r <- poly_multiply(D_without_r, c(theta[s], 1))
    }
    g <- poly_add(g, lambda * p[r] * theta[r] * D_without_r)
  }
  g
}

find_characteristic_roots <- function(par, q, tol = 1e-11) {
  if (q < 0) stop("q must be non-negative.")

  theta <- par$theta
  ncomp <- length(theta)
  poles <- -theta
  coef <- characteristic_polynomial(par, q)
  f <- function(z) poly_evaluate(z, coef)

  # Leftmost root: expand the left endpoint until a sign change is found.
  hi <- poles[1]
  step <- max(1, abs(hi), max(theta), abs(par$mu))
  lo <- hi - step
  found <- FALSE
  for (k in seq_len(100L)) {
    flo <- f(lo)
    fhi <- f(hi)
    if (is.finite(flo) && is.finite(fhi) && flo * fhi <= 0) {
      found <- TRUE
      break
    }
    step <- 2 * step
    lo <- hi - step
  }
  if (!found) stop("Could not bracket the leftmost characteristic root.")

  roots <- numeric(ncomp + 2L)
  roots[1] <- uniroot(f, interval = c(lo, hi), tol = tol)$root

  # One root lies between every pair of consecutive poles.
  if (ncomp > 1L) {
    for (r in seq_len(ncomp - 1L)) {
      roots[r + 1L] <- uniroot(
        f, interval = c(poles[r], poles[r + 1L]), tol = tol
      )$root
    }
  }

  # The final negative root is in (-theta_m, 0) when q > 0.
  if (q > 0) {
    roots[ncomp + 1L] <- uniroot(
      f, interval = c(poles[ncomp], 0), tol = tol
    )$root

    # The unique positive root: expand the right endpoint as needed.
    lo_pos <- 0
    hi_pos <- max(1, max(theta), abs(par$mu), q)
    found <- FALSE
    for (k in seq_len(100L)) {
      flo <- f(lo_pos)
      fhi <- f(hi_pos)
      if (is.finite(flo) && is.finite(fhi) && flo * fhi <= 0) {
        found <- TRUE
        break
      }
      hi_pos <- 2 * hi_pos
    }
    if (!found) stop("Could not bracket the positive characteristic root.")
    roots[ncomp + 2L] <- uniroot(
      f, interval = c(lo_pos, hi_pos), tol = tol
    )$root
  } else {
    # At q=0, alpha=0 is the final root. Locate the last negative root
    # strictly below zero to avoid returning the zero root twice.
    hi_neg <- -abs(poles[ncomp]) * 1e-4
    found <- FALSE
    for (k in seq_len(100L)) {
      flo <- f(poles[ncomp])
      fhi <- f(hi_neg)
      if (is.finite(flo) && is.finite(fhi) && flo * fhi <= 0) {
        found <- TRUE
        break
      }
      hi_neg <- hi_neg / 10
    }
    if (!found) stop("Could not bracket the final negative root for q=0.")
    roots[ncomp + 1L] <- uniroot(
      f, interval = c(poles[ncomp], hi_neg), tol = tol
    )$root
    roots[ncomp + 2L] <- 0
  }

  if (any(!is.finite(roots)) || any(diff(roots) <= 0)) {
    stop("Computed characteristic roots are not finite and strictly increasing.")
  }

  for (r in seq_len(ncomp)) {
    if (!(roots[r] < poles[r] && poles[r] < roots[r + 1L])) {
      stop("The computed roots do not satisfy the theoretical interlacing order.")
    }
  }

  if (q > 0) {
    if (!(roots[ncomp + 1L] < 0 && roots[ncomp + 2L] > 0)) {
      stop("The negative/positive characteristic-root structure is not satisfied.")
    }
  } else if (abs(roots[ncomp + 2L]) > 1e-8) {
    stop("For q=0, the final characteristic root should be zero.")
  }

  degree <- length(coef) - 1L
  residuals <- vapply(roots, function(z) {
    numerator <- abs(f(z))
    denominator <- sum(abs(coef) * abs(z)^(0:degree))
    numerator / max(1, denominator)
  }, numeric(1))

  if (max(residuals) > 1e-7) {
    stop("At least one characteristic-root residual is too large.")
  }

  list(
    roots = roots,
    coefficients_ascending = coef,
    residuals = residuals,
    q = q
  )
}

# =============================================================================
# 3. Partial fractions, q-scale function, and h_i(x)
# =============================================================================

partial_fraction_coefficients <- function(roots, theta) {
  nroot <- length(roots)
  b <- numeric(nroot)

  if (any(diff(roots) <= 1e-10)) {
    stop("Characteristic roots are too close for stable partial fractions.")
  }

  for (k in seq_len(nroot)) {
    numerator <- prod(roots[k] + theta)
    denominator <- prod(roots[k] - roots[-k])
    b[k] <- numerator / denominator
  }

  if (any(!is.finite(b))) {
    stop("Non-finite partial-fraction coefficient detected.")
  }
  b
}

scale_function <- function(x, roots, b, sigma) {
  x <- as.numeric(x)
  E <- exp(outer(x, roots, "*"))
  ans <- as.vector((2 / sigma^2) * (E %*% b))
  if (any(!is.finite(ans))) {
    stop("q-scale function overflowed; inspect the reserve domain and roots.")
  }
  ans
}

h_function <- function(x, par, roots, b, q) {
  if (q <= 0) stop("h_function requires q_i > 0.")
  negative_roots <- seq_len(length(roots) - 1L)
  phi <- roots[length(roots)]

  E <- exp(outer(as.numeric(x), roots[negative_roots], "*"))
  coeff <- b[negative_roots] *
    (1 / roots[negative_roots] - 1 / phi)

  ans <- as.vector((2 * q / par$sigma^2) * (E %*% coeff))
  clamp_probability(ans, "h_i(x)")
}

single_regime_ruin <- function(x, par, root_tol = 1e-11) {
  net_profit <- par$mu - par$lambda * sum(par$p / par$theta)
  if (net_profit <= 0) {
    stop("The no-switching net profit condition is not positive.")
  }

  root_obj <- find_characteristic_roots(par, q = 0, tol = root_tol)
  roots <- root_obj$roots
  b <- partial_fraction_coefficients(roots, par$theta)
  W0 <- scale_function(x, roots, b, par$sigma)
  psi0 <- 1 - net_profit * W0
  clamp_probability(psi0, "No-switch initial iterate")
}

# =============================================================================
# 4. Resolvent density and numerical integration
# =============================================================================

resolvent_matrix <- function(x_grid, y_grid, roots, b, sigma) {
  # Stable evaluation of:
  # r_i^(q_i)(x,y) = exp(-Phi_i(q_i)y) W_i^(q_i)(x)
  #                 - 1_{y<=x} W_i^(q_i)(x-y).
  #
  # The positive-root terms cancel analytically for y <= x. This avoids
  # subtracting two large exponentials and is more stable than direct use
  # of the scale-function formula.

  x_grid <- as.numeric(x_grid)
  y_grid <- as.numeric(y_grid)
  n_roots <- length(roots)
  phi <- roots[n_roots]
  negative_index <- seq_len(n_roots - 1L)

  indicator_le <- outer(
    x_grid, y_grid, function(x, y) as.numeric(y <= x)
  )
  indicator_gt <- 1 - indicator_le
  R <- matrix(0, nrow = length(x_grid), ncol = length(y_grid))

  difference_xy <- outer(x_grid, y_grid, "-")

  for (k in negative_index) {
    # Both exponentials are evaluated in non-positive ranges. In particular,
    # exp(alpha_k * (x-y)) is used only for y <= x; this avoids overflow from
    # separately evaluating exp(-alpha_k*y) when alpha_k is a large negative root.
    first_term <- outer(
      exp(roots[k] * x_grid),
      exp(-phi * y_grid)
    )
    second_term <- exp(roots[k] * pmax(difference_xy, 0)) * indicator_le
    R <- R + b[k] * (first_term - second_term)
  }

  # For y > x, exp(phi*x)exp(-phi*y) is evaluated as exp(phi*(x-y)),
  # which is bounded by one and avoids an unnecessary large intermediate.
  positive_term <- exp(phi * pmin(difference_xy, 0)) * indicator_gt

  R <- (2 / sigma^2) * (R + b[n_roots] * positive_term)

  scale_ref <- max(1, max(abs(R)))
  if (min(R) < -1e-7 * scale_ref) {
    stop(
      "The resolvent matrix has materially negative values. ",
      "Check characteristic roots and numerical precision."
    )
  }
  R[R < 0] <- 0
  R
}

contraction_constants <- function(model, roots_by_state, eta) {
  m <- model$m
  K <- numeric(m)

  for (i in seq_len(m)) {
    par <- state_parameters(model, i)
    roots <- roots_by_state[[i]]
    n_roots <- length(roots)

    # Sign correction is needed for an even number of roots (two-component
    # baseline); for the three-component model n_roots=5 and this sign is +1.
    sign_factor <- (-1)^(n_roots + 1L)
    K[i] <- (2 * par$q / par$sigma^2) * sign_factor *
      prod(par$theta - eta) / prod(eta + roots)
  }
  K
}

discrete_contraction_constants <- function(
    resolvent_by_state, q_leave, grid, weights, eta) {
  x_weight <- exp(eta * grid) * weights
  exp_y <- exp(eta * grid)

  vapply(seq_along(resolvent_by_state), function(i) {
    weighted_columns <- colSums(
      sweep(resolvent_by_state[[i]], 1, x_weight, "*")
    )
    q_leave[i] * max(weighted_columns / exp_y)
  }, numeric(1))
}

choose_common_eta <- function(model, roots_by_state,
                              resolvent_by_state, grid, weights) {
  upper <- min(vapply(roots_by_state, function(z) {
    -z[length(z) - 1L]
  }, numeric(1)))

  if (!is.finite(upper) || upper <= 0) {
    stop("No positive admissible interval for eta was found.")
  }

  fractions <- unique(c(
    10^seq(-7, -1, length.out = 300),
    seq(0.001, 0.995, length.out = 1800)
  ))
  candidates <- sort(upper * fractions)

  valid <- list()
  for (eta in candidates) {
    K_cont <- contraction_constants(model, roots_by_state, eta)
    K_disc <- discrete_contraction_constants(
      resolvent_by_state, -diag(model$Q), grid, weights, eta
    )

    if (all(is.finite(K_cont)) && all(K_cont > 0) && all(K_cont < 1) &&
        all(is.finite(K_disc)) && all(K_disc > 0) && all(K_disc < 1)) {
      valid[[length(valid) + 1L]] <- list(
        eta = eta,
        K_cont_by_state = K_cont,
        K_cont = max(K_cont),
        K_disc_by_state = K_disc,
        K_disc = max(K_disc)
      )
    }
  }

  if (length(valid) == 0L) {
    stop(
      "No common eta produced both continuous and discrete contraction ",
      "constants in (0,1). Try a finer grid or inspect the model parameters."
    )
  }

  scores <- vapply(valid, function(z) z$K_disc, numeric(1))
  valid[[which.min(scores)]]
}

# =============================================================================
# 5. Fixed-point iteration
# =============================================================================

fixed_point_solve <- function(model, x_max = 40, n_grid = 401,
                              tol = 1e-7, max_iter = 5000,
                              root_tol = 1e-11, initial = "no_switch",
                              verbose = TRUE) {
  validate_model(model)

  if (length(x_max) != 1L || !is.finite(x_max) || x_max <= 0) {
    stop("x_max must be a positive finite number.")
  }
  if (length(n_grid) != 1L || n_grid < 21L || n_grid != as.integer(n_grid)) {
    stop("n_grid must be an integer of at least 21.")
  }
  if (tol <= 0 || max_iter < 1L) stop("tol and max_iter must be positive.")

  initial <- match.arg(initial, c("no_switch", "zero"))
  m <- model$m
  Q <- model$Q
  q_leave <- -diag(Q)

  grid <- seq(0, x_max, length.out = n_grid)
  weights <- trap_weights(grid)

  roots_by_state <- vector("list", m)
  root_residuals <- vector("list", m)
  b_by_state <- vector("list", m)

  for (i in seq_len(m)) {
    par <- state_parameters(model, i)
    root_obj <- find_characteristic_roots(par, q = q_leave[i], tol = root_tol)
    roots_by_state[[i]] <- root_obj$roots
    root_residuals[[i]] <- root_obj$residuals
    b_by_state[[i]] <- partial_fraction_coefficients(
      root_obj$roots, par$theta
    )
  }

  h_mat <- do.call(cbind, lapply(seq_len(m), function(i) {
    h_function(
      grid, state_parameters(model, i),
      roots_by_state[[i]], b_by_state[[i]], q_leave[i]
    )
  }))

  resolvent_by_state <- lapply(seq_len(m), function(i) {
    resolvent_matrix(
      grid, grid, roots_by_state[[i]], b_by_state[[i]],
      model$sigma[i]
    )
  })

  eta_info <- choose_common_eta(
    model, roots_by_state, resolvent_by_state, grid, weights
  )

  # Initial iterate: ultimate ruin probability in each frozen regime.
  F <- matrix(0, nrow = n_grid, ncol = m)
  if (initial == "no_switch") {
    for (i in seq_len(m)) {
      F[, i] <- single_regime_ruin(
        grid, state_parameters(model, i), root_tol
      )
    }
  }

  history <- data.frame(
    iteration = integer(0),
    successive_difference = numeric(0),
    a_posteriori_bound = numeric(0)
  )
  converged <- FALSE

  for (iter in seq_len(max_iter)) {
    F_new <- h_mat

    for (i in seq_len(m)) {
      for (j in setdiff(seq_len(m), i)) {
        integral_values <- as.vector(
          resolvent_by_state[[i]] %*% (weights * F[, j])
        )
        F_new[, i] <- F_new[, i] + Q[i, j] * integral_values
      }
    }

    # Do not silently truncate materially invalid probabilities.
    F_new <- clamp_probability(F_new, "Fixed-point iterate", tolerance = 1e-6)

    difference <- weighted_norm(F_new - F, grid, weights, eta_info$eta)
    error_bound <- eta_info$K_disc / (1 - eta_info$K_disc) * difference

    history <- rbind(
      history,
      data.frame(
        iteration = iter,
        successive_difference = difference,
        a_posteriori_bound = error_bound
      )
    )

    F <- F_new

    if (verbose && (iter == 1L || iter %% 10L == 0L ||
                    error_bound <= tol)) {
      cat(
        "Iteration:", iter,
        "| weighted difference:", signif(difference, 6),
        "| a posteriori bound:", signif(error_bound, 6), "\n"
      )
    }

    # The stopping rule follows the a posteriori error criterion.
    if (error_bound <= tol) {
      converged <- TRUE
      break
    }
  }

  if (!converged) {
    warning("Fixed-point iteration reached max_iter before the error bound met tol.")
  }

  root_table <- do.call(rbind, lapply(seq_len(m), function(i) {
    data.frame(
      state = i,
      root_index = seq_along(roots_by_state[[i]]),
      root = roots_by_state[[i]],
      partial_fraction_coefficient = b_by_state[[i]],
      scaled_polynomial_residual = root_residuals[[i]]
    )
  }))

  list(
    model = model,
    grid = grid,
    weights = weights,
    values = F,
    h = h_mat,
    roots = roots_by_state,
    partial_fraction = b_by_state,
    root_table = root_table,
    resolvent = resolvent_by_state,
    eta = eta_info$eta,
    K_continuous_by_state = eta_info$K_cont_by_state,
    K_continuous = eta_info$K_cont,
    K_discrete_by_state = eta_info$K_disc_by_state,
    K_discrete = eta_info$K_disc,
    history = history,
    converged = converged,
    iterations = nrow(history),
    final_error_bound = if (nrow(history)) {
      tail(history$a_posteriori_bound, 1)
    } else {
      NA_real_
    },
    x_max = x_max,
    n_grid = n_grid,
    initial = initial
  )
}

predict_fixed_point <- function(solution, x, state, component = "psi") {
  if (any(x < min(solution$grid)) || any(x > max(solution$grid))) {
    stop("Prediction reserve values must lie inside the numerical grid.")
  }
  if (component == "psi") {
    yy <- solution$values[, state]
  } else if (component == "h") {
    yy <- solution$h[, state]
  } else {
    stop("component must be 'psi' or 'h'.")
  }
  approx(
    x = solution$grid, y = yy, xout = x,
    method = "linear", ties = "ordered"
  )$y
}

# =============================================================================
# 6. Independent Monte Carlo simulation
# =============================================================================

brownian_bridge_ruin <- function(x_start, x_end, dt, sigma) {
  if (x_start <= 0 || x_end <= 0) return(TRUE)
  if (dt <= 0 || sigma <= 0) return(FALSE)

  crossing_probability <- exp(
    -2 * x_start * x_end / (sigma^2 * dt)
  )
  runif(1) < min(1, max(0, crossing_probability))
}

sample_transition_state <- function(model, current_state) {
  possible_states <- setdiff(seq_len(model$m), current_state)
  transition_rates <- as.numeric(model$Q[current_state, possible_states])

  if (length(possible_states) == 0L ||
      length(transition_rates) != length(possible_states) ||
      any(!is.finite(transition_rates)) ||
      any(transition_rates < 0) ||
      sum(transition_rates) <= 0) {
    stop("Invalid transition rates when sampling the next economic state.")
  }

  probs <- transition_rates / sum(transition_rates)
  selected <- sample.int(
    n = length(possible_states), size = 1L, prob = probs
  )
  possible_states[selected]
}

sample_claim_size <- function(model, state) {
  probs <- model$p[[state]]
  component <- sample.int(
    n = length(probs), size = 1L, prob = probs / sum(probs)
  )
  rexp(1, rate = model$theta[[state]][component])
}

simulate_path_to_horizons <- function(model, x0, initial_state, horizons) {
  horizons <- sort(unique(as.numeric(horizons)))
  if (length(horizons) == 0L || any(!is.finite(horizons)) ||
      any(horizons <= 0)) {
    stop("All Monte Carlo horizons must be finite and positive.")
  }
  if (initial_state < 1L || initial_state > model$m) {
    stop("Invalid initial economic state.")
  }
  if (x0 <= 0) return(rep(TRUE, length(horizons)))

  n_h <- length(horizons)
  ruined_by <- rep(FALSE, n_h)
  reserve <- x0
  state <- initial_state
  time <- 0
  h_index <- 1L
  max_horizon <- max(horizons)

  while (time < max_horizon && h_index <= n_h) {
    mu <- model$mu[state]
    sigma <- model$sigma[state]
    lambda <- model$lambda[state]
    q_leave <- -model$Q[state, state]

    claim_wait <- if (lambda > 0) rexp(1, rate = lambda) else Inf
    switch_wait <- if (q_leave > 0) rexp(1, rate = q_leave) else Inf

    event_wait <- min(claim_wait, switch_wait)
    event_type <- if (claim_wait < switch_wait) "claim" else "switch"
    event_time <- time + event_wait
    interval_end <- min(event_time, max_horizon)

    # Split Brownian motion at each reporting horizon. The same path is
    # therefore used for all nested horizons.
    while (time < interval_end && h_index <= n_h) {
      next_horizon <- horizons[h_index]
      chunk_end <- min(interval_end, next_horizon)
      dt <- chunk_end - time

      if (dt > 0) {
        x_start <- reserve
        x_end <- x_start + mu * dt + sigma * sqrt(dt) * rnorm(1)

        if (brownian_bridge_ruin(x_start, x_end, dt, sigma)) {
          ruined_by[h_index:n_h] <- TRUE
          return(ruined_by)
        }

        reserve <- x_end
        time <- chunk_end
      }

      if (abs(time - next_horizon) <=
          1e-10 * max(1, abs(next_horizon))) {
        ruined_by[h_index] <- FALSE
        h_index <- h_index + 1L
      }
    }

    # Apply the event if it occurred no later than the largest horizon.
    if (event_time <= max_horizon &&
        event_time <= interval_end + 1e-12) {
      time <- event_time

      if (event_type == "claim") {
        reserve <- reserve - sample_claim_size(model, state)
        if (reserve <= 0) {
          if (h_index <= n_h) ruined_by[h_index:n_h] <- TRUE
          return(ruined_by)
        }
      } else {
        state <- sample_transition_state(model, state)
      }
    } else {
      break
    }
  }

  if (h_index <= n_h) ruined_by[h_index:n_h] <- FALSE
  ruined_by
}

monte_carlo_horizon_study <- function(model, x0, initial_state,
                                      n_paths = 5000,
                                      horizons = c(200, 500, 1000, 2000),
                                      seed = 2026,
                                      progress = TRUE) {
  if (length(n_paths) != 1L || !is.finite(n_paths) ||
      n_paths < 1L || n_paths != as.integer(n_paths)) {
    stop("n_paths must be a positive integer.")
  }

  horizons <- sort(unique(as.numeric(horizons)))
  if (length(horizons) == 0L || any(!is.finite(horizons)) ||
      any(horizons <= 0)) {
    stop("All Monte Carlo horizons must be finite and positive.")
  }

  set.seed(seed)

  # The same simulated path is followed through all nested horizons.
  outcomes <- matrix(FALSE, nrow = n_paths, ncol = length(horizons))
  progress_step <- max(1L, floor(n_paths / 10L))

  for (path_id in seq_len(n_paths)) {
    outcomes[path_id, ] <- simulate_path_to_horizons(
      model = model,
      x0 = x0,
      initial_state = initial_state,
      horizons = horizons
    )
    if (progress && path_id %% progress_step == 0L) {
      cat("Monte Carlo paths:", path_id, "/", n_paths, "\n")
    }
  }

  cumulative_ruined <- colSums(outcomes)
  if (any(diff(cumulative_ruined) < 0)) {
    stop("Nested-horizon Monte Carlo counts are not monotone; inspect path simulation.")
  }

  previous_ruined <- c(0, head(cumulative_ruined, -1L))
  newly_ruined <- cumulative_ruined - previous_ruined
  at_risk <- n_paths - previous_ruined

  rows <- lapply(seq_along(horizons), function(k) {
    ruined <- cumulative_ruined[k]
    estimate <- ruined / n_paths
    ci <- wilson_ci(ruined, n_paths)

    data.frame(
      initial_reserve = x0,
      initial_state = initial_state,
      paths = n_paths,
      previous_horizon = if (k == 1L) 0 else horizons[k - 1L],
      horizon = horizons[k],
      ruined_paths = ruined,
      newly_ruined_paths = newly_ruined[k],
      paths_at_risk_at_interval_start = at_risk[k],
      incremental_ruin_probability = newly_ruined[k] / n_paths,
      conditional_interval_ruin_probability = if (at_risk[k] > 0) {
        newly_ruined[k] / at_risk[k]
      } else {
        NA_real_
      },
      right_censored_paths = n_paths - ruined,
      right_censored_fraction = (n_paths - ruined) / n_paths,
      mc_estimate_by_horizon = estimate,
      mc_standard_error = sqrt(estimate * (1 - estimate) / n_paths),
      ci_lower = unname(ci["lower"]),
      ci_upper = unname(ci["upper"]),
      no_new_ruin_observed = if (k == 1L) NA else newly_ruined[k] == 0,
      low_event_count_warning = ruined < 30L
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

run_monte_carlo_comparison <- function(solution, reserves,
                                       n_paths = 5000,
                                       horizons = c(200, 500, 1000, 2000),
                                       seed = 2026,
                                       progress = TRUE) {
  rows <- list()
  counter <- 0L

  for (state in seq_len(solution$model$m)) {
    for (reserve in reserves) {
      counter <- counter + 1L
      cat("\nMonte Carlo: state", state, "| reserve", reserve, "\n")

      mc <- monte_carlo_horizon_study(
        model = solution$model,
        x0 = reserve,
        initial_state = state,
        n_paths = n_paths,
        horizons = horizons,
        seed = seed + counter,
        progress = progress
      )

      mc$fixed_point_estimate <- predict_fixed_point(
        solution, reserve, state, "psi"
      )
      mc$absolute_difference <- abs(
        mc$fixed_point_estimate - mc$mc_estimate_by_horizon
      )
      mc$fixed_point_inside_mc_ci <-
        mc$fixed_point_estimate >= mc$ci_lower &
        mc$fixed_point_estimate <= mc$ci_upper
      mc$mc_precision_note <- ifelse(
        mc$ruined_paths < 30L,
        "Few observed ruin events; Monte Carlo interval is imprecise",
        "Finite-horizon estimate; paths not ruined by T are right-censored"
      )

      rows[[counter]] <- mc
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# =============================================================================
# 7. Sensitivity and numerical-stability experiments
# =============================================================================

rescale_model <- function(model, mu_mult = 1, lambda_mult = 1,
                          sigma_mult = 1, theta_mult = 1,
                          weight_tilt = 0) {
  p_new <- model$p

  if (weight_tilt != 0) {
    for (i in seq_len(model$m)) {
      ncomp <- length(p_new[[i]])
      # theta is ordered from largest rate (smallest claims) to smallest rate
      # (largest claims); positive tilt shifts mass toward larger claims.
      score <- seq(-1, 1, length.out = ncomp)
      tilted <- p_new[[i]] * exp(weight_tilt * score)
      p_new[[i]] <- tilted / sum(tilted)
    }
  }

  make_model(
    Q = model$Q,
    mu = model$mu * mu_mult,
    sigma = model$sigma * sigma_mult,
    lambda = model$lambda * lambda_mult,
    p = p_new,
    theta = lapply(model$theta, function(z) z * theta_mult),
    state_labels = model$state_labels
  )
}

apply_sensitivity_scenario <- function(model, parameter, level) {
  switch(
    parameter,
    mu = rescale_model(model, mu_mult = level),
    lambda = rescale_model(model, lambda_mult = level),
    sigma = rescale_model(model, sigma_mult = level),
    theta = rescale_model(model, theta_mult = level),
    weight_tilt = rescale_model(model, weight_tilt = level),
    stop("Unknown sensitivity parameter: ", parameter)
  )
}

run_sensitivity_analysis <- function(model, reserve = 5,
                                     scales = seq(0.8, 1.2, by = 0.1),
                                     weight_tilts = seq(-0.5, 0.5, by = 0.25),
                                     x_max = 40, n_grid = 401,
                                     tol = 1e-7, max_iter = 5000) {
  parameters <- c("mu", "lambda", "sigma", "theta")
  rows <- list()
  counter <- 0L

  for (parameter in parameters) {
    for (level in scales) {
      cat("Sensitivity:", parameter, "| multiplier =", level, "\n")
      scenario <- tryCatch(
        apply_sensitivity_scenario(model, parameter, level),
        error = function(e) e
      )

      if (inherits(scenario, "error")) {
        for (state in seq_len(model$m)) {
          counter <- counter + 1L
          rows[[counter]] <- data.frame(
            parameter = parameter, level = level, state = state,
            reserve = reserve, estimate = NA_real_,
            converged = FALSE, status = conditionMessage(scenario)
          )
        }
        next
      }

      sol <- tryCatch(
        fixed_point_solve(
          scenario, x_max, n_grid, tol, max_iter,
          initial = "no_switch", verbose = FALSE
        ),
        error = function(e) e
      )

      for (state in seq_len(model$m)) {
        counter <- counter + 1L
        if (inherits(sol, "error")) {
          rows[[counter]] <- data.frame(
            parameter = parameter, level = level, state = state,
            reserve = reserve, estimate = NA_real_,
            converged = FALSE, status = conditionMessage(sol)
          )
        } else {
          rows[[counter]] <- data.frame(
            parameter = parameter, level = level, state = state,
            reserve = reserve,
            estimate = predict_fixed_point(sol, reserve, state),
            converged = sol$converged,
            status = if (sol$converged) "OK" else "Iteration tolerance not met"
          )
        }
      }
    }
  }

  # Mixture-weight tilt is recorded separately; weights remain positive and sum to 1.
  for (level in weight_tilts) {
    cat("Sensitivity: mixture weights | tilt =", level, "\n")
    scenario <- tryCatch(
      apply_sensitivity_scenario(model, "weight_tilt", level),
      error = function(e) e
    )
    sol <- if (!inherits(scenario, "error")) {
      tryCatch(
        fixed_point_solve(
          scenario, x_max, n_grid, tol, max_iter,
          initial = "no_switch", verbose = FALSE
        ),
        error = function(e) e
      )
    } else {
      scenario
    }

    for (state in seq_len(model$m)) {
      counter <- counter + 1L
      if (inherits(sol, "error")) {
        rows[[counter]] <- data.frame(
          parameter = "weight_tilt", level = level, state = state,
          reserve = reserve, estimate = NA_real_,
          converged = FALSE, status = conditionMessage(sol)
        )
      } else {
        rows[[counter]] <- data.frame(
          parameter = "weight_tilt", level = level, state = state,
          reserve = reserve,
          estimate = predict_fixed_point(sol, reserve, state),
          converged = sol$converged,
          status = if (sol$converged) "OK" else "Iteration tolerance not met"
        )
      }
    }
  }

  do.call(rbind, rows)
}

run_grid_stability <- function(model, reserves = c(5, 10),
                               grids = c(201, 401, 801),
                               x_max = 40, tol = 1e-7,
                               max_iter = 5000) {
  rows <- list()
  counter <- 0L

  for (ng in grids) {
    cat("\nGrid-refinement run: n_grid =", ng, "\n")
    sol <- fixed_point_solve(
      model, x_max, ng, tol, max_iter,
      initial = "no_switch", verbose = FALSE
    )

    for (state in seq_len(model$m)) {
      for (reserve in reserves) {
        counter <- counter + 1L
        rows[[counter]] <- data.frame(
          n_grid = ng,
          dx = x_max / (ng - 1),
          state = state,
          reserve = reserve,
          estimate = predict_fixed_point(sol, reserve, state),
          converged = sol$converged,
          iterations = sol$iterations,
          final_error_bound = sol$final_error_bound
        )
      }
    }
  }
  do.call(rbind, rows)
}

run_domain_stability <- function(model, reserves = c(5, 10),
                                 x_max_values = c(20, 40, 60),
                                 dx = 0.1, tol = 1e-7,
                                 max_iter = 5000) {
  rows <- list()
  counter <- 0L

  for (xmax in x_max_values) {
    ng <- as.integer(round(xmax / dx)) + 1L
    cat(
      "\nDomain-truncation run: x_max =", xmax,
      "| n_grid =", ng, "\n"
    )
    sol <- fixed_point_solve(
      model, xmax, ng, tol, max_iter,
      initial = "no_switch", verbose = FALSE
    )

    for (state in seq_len(model$m)) {
      for (reserve in reserves) {
        if (reserve > xmax) next
        counter <- counter + 1L
        rows[[counter]] <- data.frame(
          x_max = xmax,
          n_grid = ng,
          dx = xmax / (ng - 1),
          state = state,
          reserve = reserve,
          estimate = predict_fixed_point(sol, reserve, state),
          converged = sol$converged,
          iterations = sol$iterations,
          final_error_bound = sol$final_error_bound
        )
      }
    }
  }
  do.call(rbind, rows)
}

compute_two_parameter_sensitivity <- function(
    model, reserve = 5, state = 1,
    lambda_scales = seq(0.8, 1.2, by = 0.1),
    theta_scales = seq(0.8, 1.2, by = 0.1),
    x_max = 40, n_grid = 401,
    tol = 1e-7, max_iter = 5000) {
  grid <- expand.grid(
    lambda_multiplier = lambda_scales,
    theta_multiplier = theta_scales
  )
  grid$estimate <- NA_real_
  grid$converged <- FALSE
  grid$status <- ""

  for (k in seq_len(nrow(grid))) {
    cat(
      "Heatmap scenario", k, "/", nrow(grid),
      "| lambda multiplier =", grid$lambda_multiplier[k],
      "| theta multiplier =", grid$theta_multiplier[k], "\n"
    )

    scenario <- tryCatch(
      rescale_model(
        model,
        lambda_mult = grid$lambda_multiplier[k],
        theta_mult = grid$theta_multiplier[k]
      ),
      error = function(e) e
    )
    sol <- if (!inherits(scenario, "error")) {
      tryCatch(
        fixed_point_solve(
          scenario, x_max, n_grid, tol, max_iter,
          initial = "no_switch", verbose = FALSE
        ),
        error = function(e) e
      )
    } else {
      scenario
    }

    if (inherits(sol, "error")) {
      grid$status[k] <- conditionMessage(sol)
    } else {
      grid$estimate[k] <- predict_fixed_point(sol, reserve, state)
      grid$converged[k] <- sol$converged
      grid$status[k] <- if (sol$converged) "OK" else "Iteration tolerance not met"
    }
  }
  grid
}

# =============================================================================
# 8. Optional two-component baseline reproduction
# =============================================================================

run_baseline_reproduction <- function(
    baseline_model, published_values = NULL,
    x_max = 40, n_grid = 401, tol = 1e-7, max_iter = 5000) {
  component_counts <- vapply(baseline_model$p, length, integer(1))
  if (any(component_counts != 2L)) {
    stop("Baseline reproduction requires exactly two mixture components per state.")
  }

  solution <- fixed_point_solve(
    baseline_model, x_max, n_grid, tol, max_iter,
    initial = "no_switch", verbose = FALSE
  )

  if (is.null(published_values)) {
    return(list(
      solution = solution,
      comparison = NULL,
      note = paste(
        "No published benchmark table was supplied.",
        "The code has computed the two-component baseline, but no claim of",
        "literature reproduction should be made until benchmark values are entered."
      )
    ))
  }

  required <- c("state", "reserve", "published_value")
  if (!all(required %in% names(published_values))) {
    stop("published_values must contain state, reserve, and published_value.")
  }

  comparison <- published_values
  comparison$computed_value <- mapply(
    function(x, i) predict_fixed_point(solution, x, i),
    comparison$reserve, comparison$state
  )
  comparison$absolute_error <- abs(
    comparison$computed_value - comparison$published_value
  )
  comparison$relative_error <- comparison$absolute_error /
    pmax(abs(comparison$published_value), .Machine$double.eps)

  list(solution = solution, comparison = comparison, note = "Benchmark comparison completed.")
}

# =============================================================================
# 9. Six publication-style figures: muted purple-rose palette
# =============================================================================

fig1_ultimate_ruin <- function(solution, path) {
  p <- palette_fyp
  x <- solution$grid
  m <- solution$model$m
  state_cols <- get_state_colors(m)
  h_cols <- get_soft_state_colors(m)
  marker_ids <- unique(round(seq(1, length(x), length.out = min(24, length(x)))))

  png_open(path, 2800, 1900, 280)
  on.exit(close_plot_device(), add = TRUE)
  par(
    mar = c(5.5, 5.8, 4.5, 2),
    bg = p$white, fg = p$text,
    family = "sans", xaxs = "i", yaxs = "i"
  )

  ymax <- max(solution$values, solution$h, na.rm = TRUE)
  plot(
    x, solution$values[, 1], type = "n",
    ylim = c(0, max(0.01, min(1, ymax * 1.10))),
    xlab = "Initial reserve, x",
    ylab = "Ultimate ruin probability",
    main = "Ultimate ruin probability by economic state",
    cex.lab = 1.25, cex.axis = 1.05, cex.main = 1.35,
    col.axis = p$text, col.lab = p$text, col.main = p$text
  )
  abline(h = pretty(c(0, ymax)), col = p$grid, lty = 1)
  abline(v = pretty(x), col = p$grid, lty = 1)

  for (i in seq_len(m)) {
    lines(x, solution$values[, i], col = state_cols[i], lwd = 3.2)
    points(
      x[marker_ids], solution$values[marker_ids, i],
      col = state_cols[i], bg = p$white, pch = 21, cex = 0.9, lwd = 1.8
    )
  }

  for (i in seq_len(m)) {
    lines(x, solution$h[, i], col = h_cols[i], lwd = 2.5, lty = 2)
    points(
      x[marker_ids], solution$h[marker_ids, i],
      col = h_cols[i], pch = 1, cex = 0.72, lwd = 1.2
    )
  }

  legend_labels <- c(
    paste0("Total ruin probability: ", solution$model$state_labels),
    paste0("Ruin before first regime change: ", solution$model$state_labels)
  )
  legend_cols <- c(state_cols, h_cols)
  legend_lty <- c(rep(1, m), rep(2, m))
  legend_pch <- c(rep(21, m), rep(1, m))
  legend(
    "topright", legend = legend_labels,
    col = legend_cols, lty = legend_lty, pch = legend_pch,
    pt.bg = c(state_cols, rep(NA, m)),
    lwd = c(rep(3.2, m), rep(2.5, m)),
    bty = "n", cex = 0.92, inset = 0.02
  )
  mtext(
    "Solid lines: total ultimate ruin probability   |   Dashed lines: h_i(x)",
    side = 1, line = 4.2, cex = 0.92, col = p$text
  )
}

fig2_fixed_point_convergence <- function(solution, path, tol) {
  p <- palette_fyp
  d <- solution$history
  png_open(path, 2500, 1750, 260)
  on.exit(close_plot_device(), add = TRUE)
  par(mar = c(5.2, 5.7, 4.4, 2), bg = p$white, family = "sans")

  yy <- c(d$successive_difference, d$a_posteriori_bound, tol)
  yy <- yy[is.finite(yy) & yy > 0]
  ylim <- range(yy)
  ylim[1] <- max(.Machine$double.xmin, ylim[1] / 2)
  ylim[2] <- max(ylim[2] * 2, ylim[1] * 10)

  plot(
    d$iteration, pmax(d$successive_difference, .Machine$double.xmin),
    type = "o", log = "y", pch = 21, bg = p$light_lavender,
    col = p$purple, lwd = 2.8, ylim = ylim,
    xlab = "Iteration number",
    ylab = "Weighted error (log scale)",
    main = "Fixed-point iteration convergence",
    cex.lab = 1.2, cex.main = 1.3,
    col.axis = p$text, col.lab = p$text, col.main = p$text
  )
  grid(col = p$grid)
  lines(
    d$iteration, pmax(d$a_posteriori_bound, .Machine$double.xmin),
    type = "o", pch = 22, bg = p$blush,
    col = p$rose, lwd = 2.6
  )
  abline(h = tol, col = p$sage, lty = 2, lwd = 2.4)
  legend(
    "topright",
    legend = c("Successive weighted difference", "A posteriori error bound", "Tolerance"),
    col = c(p$purple, p$rose, p$sage),
    lty = c(1, 1, 2), pch = c(21, 22, NA),
    pt.bg = c(p$light_lavender, p$blush, NA),
    lwd = c(2.8, 2.6, 2.4), bty = "n", cex = 0.9
  )
}

fig3_fixed_point_vs_mc <- function(solution, mc, path) {
  p <- palette_fyp
  m <- solution$model$m
  state_cols <- get_state_colors(m)
  horizons <- sort(unique(mc$horizon))
  horizon_cols <- get_soft_state_colors(length(horizons))
  horizon_pch <- c(21, 22, 23, 24, 25)[seq_along(horizons)]

  png_open(path, 2900, 1800, 260)
  on.exit(close_plot_device(), add = TRUE)
  par(
    mfrow = c(1, m),
    mar = c(5.4, 5.8, 4.4, 1.2),
    oma = c(0, 0, 1.2, 0),
    bg = p$white, family = "sans"
  )

  for (state in seq_len(m)) {
    z <- mc[mc$initial_state == state, , drop = FALSE]
    reserves <- sort(unique(z$initial_reserve))
    fp <- vapply(
      reserves, function(rv) predict_fixed_point(solution, rv, state),
      numeric(1)
    )
    ymax <- max(c(z$ci_upper, fp), na.rm = TRUE)
    ymax <- max(ymax, 1e-5)

    plot(
      NA, xlim = c(0, min(1, ymax * 1.18)),
      ylim = c(0.45, length(reserves) + 0.55),
      yaxt = "n",
      xlab = "Ruin probability",
      ylab = "Initial reserve",
      main = solution$model$state_labels[state],
      cex.lab = 1.08, cex.main = 1.18,
      col.axis = p$text, col.lab = p$text, col.main = p$text
    )
    axis(
      2, at = seq_along(reserves),
      labels = paste0("x = ", reserves),
      las = 1, col = p$text, col.axis = p$text
    )
    abline(h = seq_along(reserves), col = p$grid, lty = 1)
    abline(v = pretty(c(0, ymax)), col = p$grid, lty = 1)

    for (r in seq_along(reserves)) {
      rv <- reserves[r]
      zz_r <- z[z$initial_reserve == rv, , drop = FALSE]
      y_base <- r

      # Diamond: fixed-point estimate of ultimate ruin probability.
      points(
        fp[r], y_base, pch = 23, bg = state_cols[state],
        col = state_cols[state], cex = 1.25
      )

      # Horizontal intervals and offset markers: finite-horizon Monte Carlo.
      for (k in seq_along(horizons)) {
        zz <- zz_r[zz_r$horizon == horizons[k], , drop = FALSE]
        if (nrow(zz) != 1L) next
        offset <- (k - (length(horizons) + 1) / 2) * 0.12
        yy <- y_base + offset
        segments(
          zz$ci_lower, yy, zz$ci_upper, yy,
          col = horizon_cols[k], lwd = 2.3
        )
        points(
          zz$mc_estimate_by_horizon, yy,
          pch = horizon_pch[k], bg = horizon_cols[k],
          col = horizon_cols[k], cex = 1.0
        )
      }
    }

    legend_labels <- c(
      "Fixed-point (ultimate)",
      paste0("Monte Carlo, T=", horizons, " (95% CI)")
    )
    legend(
      "bottomright", legend = legend_labels,
      col = c(state_cols[state], horizon_cols),
      lty = c(NA, rep(1, length(horizons))),
      pch = c(23, horizon_pch),
      pt.bg = c(state_cols[state], horizon_cols),
      lwd = c(NA, rep(2.3, length(horizons))),
      bty = "n", cex = 0.76
    )
  }

  mtext(
    "Finite-horizon estimates are benchmarks; paths not ruined by T are right-censored",
    outer = TRUE, side = 3, line = 0.1, cex = 0.92, col = p$text
  )
}

prepare_sensitivity_impact <- function(tab, model) {
  parameter_order <- c("mu", "lambda", "sigma", "theta", "weight_tilt")
  parameter_labels <- c(
    mu = "Premium income rate",
    lambda = "Claim-arrival intensity",
    sigma = "Diffusion volatility",
    theta = "Exponential claim-size rate",
    weight_tilt = "Mixture-weight tilt"
  )

  rows <- list()
  counter <- 0L

  for (parameter in parameter_order) {
    for (state in seq_len(model$m)) {
      z <- tab[
        tab$parameter == parameter & tab$state == state &
          is.finite(tab$estimate) & tab$converged,
        , drop = FALSE
      ]
      if (nrow(z) == 0L) next

      baseline_level <- if (parameter == "weight_tilt") 0 else 1
      base_rows <- z[abs(z$level - baseline_level) < 1e-10, , drop = FALSE]
      if (nrow(base_rows) == 0L) next

      baseline <- base_rows$estimate[1]
      if (!is.finite(baseline) || baseline <= .Machine$double.eps) next

      pct <- 100 * (z$estimate / baseline - 1)
      counter <- counter + 1L
      rows[[counter]] <- data.frame(
        parameter = parameter,
        parameter_label = unname(parameter_labels[parameter]),
        state = state,
        state_label = model$state_labels[state],
        baseline_estimate = baseline,
        min_pct_change = min(pct, na.rm = TRUE),
        max_pct_change = max(pct, na.rm = TRUE),
        max_abs_pct_change = max(abs(pct), na.rm = TRUE)
      )
    }
  }

  if (length(rows) == 0L) {
    stop("No valid baseline sensitivity scenarios are available for the impact plot.")
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

fig4_sensitivity <- function(impact_tab, path, model) {
  p <- palette_fyp
  state_cols <- get_state_colors(model$m)
  soft_state_cols <- get_soft_state_colors(model$m)

  # Keep the full parameter names in the CSV, but use compact axis labels
  # in the figure so that long text cannot be clipped by the image boundary.
  parameter_order <- c("mu", "lambda", "sigma", "theta", "weight_tilt")
  short_parameter_labels <- c(
    mu = "Premium income",
    lambda = "Claim frequency",
    sigma = "Diffusion volatility",
    theta = "Claim-size rate",
    weight_tilt = "Mixture weights"
  )

  tab <- impact_tab
  tab$parameter <- factor(tab$parameter, levels = parameter_order)
  tab <- tab[order(tab$parameter, tab$state), , drop = FALSE]
  n <- nrow(tab)
  y <- rev(seq_len(n))

  x_range <- range(
    c(0, tab$min_pct_change, tab$max_pct_change),
    finite = TRUE
  )
  padding <- max(2, diff(x_range) * 0.12)
  x_range <- x_range + c(-padding, padding)

  # A wider left margin plus concise labels prevents clipping on Windows
  # RStudio graphics devices and in the exported high-resolution PNG.
  png_open(path, 3600, 2100, 300)
  on.exit(close_plot_device(), add = TRUE)
  par(
    mar = c(5.8, 13.8, 4.6, 2.5),
    oma = c(0, 0, 0, 0),
    bg = p$white,
    family = "sans",
    xpd = FALSE
  )

  plot(
    NA,
    xlim = x_range,
    ylim = c(0.4, n + 0.6),
    yaxt = "n",
    xlab = "Change in ruin probability relative to baseline (%)",
    ylab = "",
    main = "Sensitivity impact across model parameters",
    cex.lab = 1.08,
    cex.main = 1.25,
    col.axis = p$text,
    col.lab = p$text,
    col.main = p$text
  )

  abline(h = pretty(seq_len(n)), col = p$grid, lty = 1)
  abline(v = 0, col = p$purple, lty = 2, lwd = 2)

  parameter_key <- as.character(tab$parameter)
  labels <- paste0(
    unname(short_parameter_labels[parameter_key]),
    " — State ",
    tab$state
  )

  axis(
    2,
    at = y,
    labels = labels,
    las = 1,
    cex.axis = 0.82,
    line = 0.1,
    col = p$text,
    col.axis = p$text,
    hadj = 1
  )

  # Each rectangle spans the minimum-to-maximum percentage impact.
  # The circle and triangle mark the two endpoints.
  half_height <- 0.18
  for (k in seq_len(n)) {
    cc <- state_cols[tab$state[k]]
    fill_col <- adjustcolor(soft_state_cols[tab$state[k]], alpha.f = 0.78)
    yy <- y[k]

    rect(
      xleft = tab$min_pct_change[k],
      ybottom = yy - half_height,
      xright = tab$max_pct_change[k],
      ytop = yy + half_height,
      col = fill_col,
      border = cc,
      lwd = 2
    )

    points(
      c(tab$min_pct_change[k], tab$max_pct_change[k]),
      c(yy, yy),
      pch = c(21, 24),
      bg = c(p$white, cc),
      col = cc,
      cex = 1.15,
      lwd = 1.2
    )
  }

  legend(
    "bottomright",
    legend = c(
      "Sensitivity range",
      "Minimum across tested scenarios",
      "Maximum across tested scenarios"
    ),
    fill = c(adjustcolor(p$light_lavender, alpha.f = 0.78), NA, NA),
    border = c(p$purple, NA, NA),
    pch = c(NA, 21, 24),
    pt.bg = c(NA, p$white, p$rose),
    col = c(p$purple, p$purple, p$rose),
    bty = "n",
    cex = 0.80,
    y.intersp = 1.15,
    x.intersp = 0.9,
    bg = adjustcolor(p$white, alpha.f = 0.94)
  )

  mtext(
    "Each rectangle spans the minimum-to-maximum percentage change over the tested parameter levels",
    side = 1,
    line = 4.2,
    cex = 0.85,
    col = p$text
  )
}

fig5_numerical_stability <- function(grid_tab, domain_tab, path, model) {
  p <- palette_fyp
  state_cols <- get_state_colors(model$m)
  soft_state_cols <- get_soft_state_colors(model$m)
  png_open(path, 3200, 1450, 250)
  on.exit(close_plot_device(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(5.1, 5.2, 4.2, 1.0),
      oma = c(0, 0, 1.0, 0), bg = p$white, family = "sans")

  states <- sort(unique(grid_tab$state))
  reserves <- sort(unique(grid_tab$reserve))
  pch_reserve <- c(21, 22, 23, 24, 25)

  z <- grid_tab
  yr <- range(z$estimate, finite = TRUE)
  plot(
    NA, xlim = range(z$dx), ylim = yr,
    xlab = "Grid spacing, delta x",
    ylab = "Estimated ruin probability",
    main = "(a) Grid refinement",
    cex.lab = 1.0, cex.main = 1.12,
    col.axis = p$text, col.lab = p$text, col.main = p$text
  )
  grid(col = p$grid)

  legend_labs <- character(0)
  legend_cols <- character(0)
  legend_pch <- integer(0)
  legend_lty <- integer(0)
  legend_bg <- adjustcolor(p$white, alpha.f = 0.94)
  for (state in states) {
    for (rv_idx in seq_along(reserves)) {
      rv <- reserves[rv_idx]
      zz <- z[z$state == state & z$reserve == rv, ]
      zz <- zz[order(zz$dx), ]
      cc <- state_cols[state]
      pp <- pch_reserve[rv_idx]
      lines(
        zz$dx, zz$estimate, type = "o",
        pch = pp, bg = soft_state_cols[state],
        col = cc, lwd = 2.2
      )
      legend_labs <- c(legend_labs, paste0(model$state_labels[state], ", x=", rv))
      legend_cols <- c(legend_cols, cc)
      legend_pch <- c(legend_pch, pp)
      legend_lty <- c(legend_lty, 1L)
    }
  }
  legend(
    "topright", legend = legend_labs,
    col = legend_cols, pch = legend_pch,
    pt.bg = soft_state_cols[rep(states, each = length(reserves))],
    lty = legend_lty, lwd = 2.2, bty = "o", cex = 0.72,
    bg = legend_bg, box.col = NA, y.intersp = 1.05
  )

  z <- domain_tab
  yr <- range(z$estimate, finite = TRUE)
  plot(
    NA, xlim = range(z$x_max), ylim = yr,
    xlab = expression(x[max]),
    ylab = "Estimated ruin probability",
    main = "(b) Domain truncation",
    cex.lab = 1.0, cex.main = 1.12,
    col.axis = p$text, col.lab = p$text, col.main = p$text
  )
  grid(col = p$grid)

  legend_labs <- character(0)
  legend_cols <- character(0)
  legend_pch <- integer(0)
  for (state in states) {
    for (rv_idx in seq_along(reserves)) {
      rv <- reserves[rv_idx]
      zz <- z[z$state == state & z$reserve == rv, ]
      zz <- zz[order(zz$x_max), ]
      cc <- state_cols[state]
      pp <- pch_reserve[rv_idx]
      lines(
        zz$x_max, zz$estimate, type = "o",
        pch = pp, bg = soft_state_cols[state],
        col = cc, lwd = 2.2
      )
      legend_labs <- c(legend_labs, paste0(model$state_labels[state], ", x=", rv))
      legend_cols <- c(legend_cols, cc)
      legend_pch <- c(legend_pch, pp)
    }
  }
  legend(
    "topright", legend = legend_labs,
    col = legend_cols, pch = legend_pch,
    pt.bg = soft_state_cols[rep(states, each = length(reserves))],
    lty = 1, lwd = 2.2, bty = "o", cex = 0.72,
    bg = legend_bg, box.col = NA, y.intersp = 1.05
  )
}

fig6_two_parameter_heatmap <- function(tab, path, state, reserve) {
  p <- palette_fyp
  lx <- sort(unique(tab$lambda_multiplier))
  ty <- sort(unique(tab$theta_multiplier))

  # Keep both the numerical estimates and the scenario status. A missing
  # estimate caused by the model's net-profit restriction is displayed as an
  # explicitly inadmissible cell, rather than as an unexplained white hole.
  zz <- matrix(NA_real_, nrow = length(lx), ncol = length(ty))
  status_matrix <- matrix("", nrow = length(lx), ncol = length(ty))
  for (i in seq_along(lx)) {
    for (j in seq_along(ty)) {
      idx <- which(
        tab$lambda_multiplier == lx[i] &
        tab$theta_multiplier == ty[j]
      )
      if (length(idx)) {
        zz[i, j] <- tab$estimate[idx[1]]
        if ("status" %in% names(tab)) {
          status_matrix[i, j] <- as.character(tab$status[idx[1]])
        }
      }
    }
  }

  if (all(!is.finite(zz))) {
    stop("No valid heatmap scenarios were computed; inspect the heatmap CSV status.")
  }

  unavailable <- !is.finite(zz)
  status_is_inadmissible <- matrix(
    grepl(
      "net profit condition fails|net profit condition is not satisfied",
      as.vector(status_matrix),
      ignore.case = TRUE
    ),
    nrow = length(lx), ncol = length(ty)
  )
  expected_inadmissible <- unavailable & status_is_inadmissible
  unexpected_unavailable <- unavailable & !expected_inadmissible

  if (any(expected_inadmissible)) {
    cat(
      "\nHeatmap note:", sum(expected_inadmissible),
      "scenario(s) are inadmissible because the statewise net-profit condition fails.\n"
    )
  }
  if (any(unexpected_unavailable)) {
    warning(
      sum(unexpected_unavailable),
      " heatmap scenario(s) are unavailable for reasons other than the expected net-profit restriction; inspect the CSV status."
    )
  }

  zrange <- range(zz, finite = TRUE)
  if (diff(zrange) == 0) zrange <- zrange + c(-1, 1) * 1e-8
  cols <- colorRampPalette(c(
    p$sage, p$light_lavender, p$blush,
    p$dusty_rose, p$rose, p$purple
  ))(120)

  # Cell edges are the midpoints between adjacent multiplier values. This
  # aligns the grey status blocks exactly with the image() heatmap cells.
  cell_edges <- function(v) {
    if (length(v) == 1L) return(c(v[1] - 0.05, v[1] + 0.05))
    mids <- (v[-1] + v[-length(v)]) / 2
    c(v[1] - (v[2] - v[1]) / 2, mids,
      v[length(v)] + (v[length(v)] - v[length(v) - 1]) / 2)
  }
  x_edges <- cell_edges(lx)
  y_edges <- cell_edges(ty)

  png_open(path, 2700, 2250, 260)
  on.exit(close_plot_device(), add = TRUE)
  layout(matrix(c(1, 2), nrow = 1), widths = c(5.5, 0.55))
  par(mar = c(6.4, 5.3, 4.6, 1.0), bg = p$white, family = "sans")

  image(
    x = lx, y = ty, z = zz,
    col = cols, zlim = zrange,
    xlab = "Claim-arrival intensity multiplier",
    ylab = "Exponential claim-size rate multiplier",
    main = paste0("Joint sensitivity: state ", state, ", reserve = ", reserve),
    cex.lab = 1.1, cex.main = 1.2,
    col.axis = p$text, col.lab = p$text, col.main = p$text
  )

  # Replace unavailable cells with a visible neutral-grey block. Expected
  # net-profit violations are labelled separately from unexpected failures.
  for (i in seq_along(lx)) {
    for (j in seq_along(ty)) {
      if (!unavailable[i, j]) next
      rect(
        xleft = x_edges[i], ybottom = y_edges[j],
        xright = x_edges[i + 1L], ytop = y_edges[j + 1L],
        col = "#E7E5E9", border = p$white, lwd = 2
      )
      cell_label <- if (expected_inadmissible[i, j]) {
        "Inadmissible"
      } else {
        "Unavailable"
      }
      text(
        x = lx[i], y = ty[j], labels = cell_label,
        cex = 0.66, font = 2, col = p$text
      )
    }
  }

  # Cell labels give the actual computed ruin probabilities.
  for (i in seq_along(lx)) {
    for (j in seq_along(ty)) {
      if (!is.finite(zz[i, j])) next
      scaled <- (zz[i, j] - zrange[1]) / diff(zrange)
      label_col <- if (scaled > 0.58) p$white else p$text
      is_base <- abs(lx[i] - 1) < 1e-10 && abs(ty[j] - 1) < 1e-10
      cell_label <- formatC(zz[i, j], format = "e", digits = 2)
      if (is_base) cell_label <- paste0("BASE\n", cell_label)
      text(
        x = lx[i], y = ty[j],
        labels = cell_label,
        cex = if (is_base) 0.76 else 0.82,
        font = 2, col = label_col
      )
    }
  }

  mtext(
    "BASE marks the original parameter combination (both multipliers = 1)",
    side = 1, line = 4.25, cex = 0.80, col = p$text
  )
  mtext(
    "Grey cell = inadmissible parameter combination (net-profit condition fails)",
    side = 1, line = 5.25, cex = 0.76, col = p$text
  )

  par(mar = c(6.4, 0.5, 4.6, 3.0), bg = p$white)
  cb_y <- seq(zrange[1], zrange[2], length.out = 120)
  cb_z <- matrix(rep(cb_y, each = 2), nrow = 2)
  image(
    x = c(0, 1), y = cb_y, z = cb_z,
    col = cols, zlim = zrange, axes = FALSE,
    xlab = "", ylab = ""
  )
  axis(4, col = p$text, col.axis = p$text)
  mtext("Ruin probability", side = 4, line = 2.0, col = p$text)
}

# =============================================================================
# 10. Output management and ZIP creation
# =============================================================================

create_zip_archive <- function(folder_path, zip_path) {
  folder_path <- normalizePath(folder_path, winslash = "/", mustWork = TRUE)
  zip_path <- normalizePath(zip_path, winslash = "/", mustWork = FALSE)

  # Prefer PowerShell on Windows; it handles spaces and OneDrive paths.
  if (.Platform$OS.type == "windows") {
    ps <- Sys.which("powershell.exe")
    if (nzchar(ps)) {
      ps_quote <- function(x) {
        paste0("'", gsub("'", "''", x, fixed = TRUE), "'")
      }
      command <- paste(
        "Compress-Archive -LiteralPath", ps_quote(folder_path),
        "-DestinationPath", ps_quote(zip_path), "-Force"
      )
      invisible(tryCatch(
        system2(
          ps, c("-NoProfile", "-ExecutionPolicy", "Bypass", "-Command",
                shQuote(command)),
          stdout = TRUE, stderr = TRUE
        ),
        error = function(e) NULL
      ))
      if (file.exists(zip_path) && file.info(zip_path)$size > 0) return(TRUE)
    }
  }

  # Fallback to utils::zip when a zip executable is available.
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(dirname(folder_path))
  rel_folder <- basename(folder_path)
  files <- list.files(
    rel_folder, recursive = TRUE, all.files = TRUE,
    full.names = FALSE, no.. = TRUE
  )
  if (!length(files)) return(FALSE)

  ok <- tryCatch({
    utils::zip(
      zipfile = zip_path,
      files = file.path(rel_folder, files),
      flags = "-r9X"
    )
    file.exists(zip_path) && file.info(zip_path)$size > 0
  }, error = function(e) FALSE)

  isTRUE(ok)
}

write_model_parameters <- function(model, path) {
  rows <- list()
  counter <- 0L
  for (i in seq_len(model$m)) {
    for (r in seq_along(model$p[[i]])) {
      counter <- counter + 1L
      rows[[counter]] <- data.frame(
        state = i,
        state_label = model$state_labels[i],
        mu = model$mu[i],
        sigma = model$sigma[i],
        lambda = model$lambda[i],
        q_i = -model$Q[i, i],
        component = r,
        p = model$p[[i]][r],
        theta = model$theta[[i]][r],
        mean_claim_size = sum(model$p[[i]] / model$theta[[i]])
      )
    }
  }
  write.csv(do.call(rbind, rows), path, row.names = FALSE)
}

# =============================================================================
# 11. Complete analysis runner: saves everything directly to Desktop
# =============================================================================

run_complete_analysis <- function(
    model,
    desktop_dir = FYP_DESKTOP_DIR,
    folder_name = "FYP_Ruin_Analysis",
    x_max = 40,
    n_grid = 401,
    tol = 1e-7,
    max_iter = 5000,
    reserves = c(5, 10),
    n_paths = 5000,
    horizons = c(200, 500, 1000, 2000),
    run_mc = TRUE,
    run_stability = TRUE,
    run_sensitivity = TRUE,
    make_heatmap = TRUE,
    seed = 2026,
    sensitivity_scales = seq(0.8, 1.2, by = 0.1),
    weight_tilts = seq(-0.5, 0.5, by = 0.25),
    heatmap_scales = seq(0.8, 1.2, by = 0.1),
    baseline_model = NULL,
    published_values = NULL,
    progress_mc = TRUE,
    output_dir = NULL,
    create_archive = TRUE) {

  validate_model(model)

  if (length(reserves) == 0L || any(!is.finite(reserves)) ||
      any(reserves < 0) || any(reserves > x_max)) {
    stop("All selected reserves must be finite and lie in [0, x_max].")
  }
  if (length(horizons) == 0L || any(!is.finite(horizons)) ||
      any(horizons <= 0)) {
    stop("Monte Carlo horizons must be finite and positive.")
  }
  if (length(horizons) > 5L) {
    stop("For the current figure design, use no more than five Monte Carlo horizons.")
  }

  if (is.null(desktop_dir) || !nzchar(desktop_dir)) {
    desktop_dir <- get_desktop()
  }
  if (!dir.exists(desktop_dir)) {
    stop(
      "The specified Desktop folder does not exist or is not accessible: ",
      desktop_dir,
      "\nCheck that drive E: is available and that the folder path is correct."
    )
  }
  desktop_dir <- normalizePath(desktop_dir, winslash = "/", mustWork = TRUE)

  if (is.null(output_dir)) {
    root <- make_dir(file.path(desktop_dir, folder_name))
  } else {
    root <- make_dir(output_dir)
  }
  csv_dir <- make_dir(file.path(root, "01_CSV_Results"))
  fig_dir <- make_dir(file.path(root, "02_Figures"))
  stability_dir <- make_dir(file.path(root, "03_Stability_Analysis"))
  mc_dir <- make_dir(file.path(root, "04_Monte_Carlo"))
  baseline_dir <- NULL

  # Clear only the dedicated generated-output folders, preventing stale CSVs
  # and figures from earlier runs from being mistaken for current results.
  clear_generated_dir(csv_dir)
  clear_generated_dir(fig_dir)
  clear_generated_dir(stability_dir)
  clear_generated_dir(mc_dir)

  cat("\n============================================================\n")
  cat("FYP RUIN PROBABILITY ANALYSIS\n")
  cat("Output folder:", root, "\n")
  cat("============================================================\n")

  # Save parameter values and execution settings first.
  write_model_parameters(
    model, file.path(csv_dir, "model_parameter_table.csv")
  )

  # ---- Main fixed-point solution ----
  cat("\n--- Fixed-point iteration ---\n")
  solution <- fixed_point_solve(
    model = model,
    x_max = x_max,
    n_grid = n_grid,
    tol = tol,
    max_iter = max_iter,
    initial = "no_switch",
    verbose = TRUE
  )

  cat(
    "\nConverged:", solution$converged,
    "\nIterations:", solution$iterations,
    "\neta:", signif(solution$eta, 8),
    "\nContinuous contraction K:", signif(solution$K_continuous, 8),
    "\nDiscrete contraction K:", signif(solution$K_discrete, 8),
    "\nFinal a posteriori bound:", signif(solution$final_error_bound, 8),
    "\nMaximum psi at x_max:", signif(max(solution$values[nrow(solution$values), ]), 8),
    "\n"
  )

  if (!solution$converged) {
    warning(
      "The main fixed-point iteration did not meet the requested tolerance. ",
      "The output will be saved, but do not report it as a converged result."
    )
  }

  # Root and partial-fraction diagnostics.
  write.csv(
    solution$root_table,
    file.path(csv_dir, "characteristic_roots_and_coefficients.csv"),
    row.names = FALSE
  )

  # Ruin probability, h_i, and q-scale values over the reserve grid.
  estimate_table <- data.frame(initial_reserve = solution$grid)
  for (i in seq_len(model$m)) {
    estimate_table[[paste0("psi_state_", i)]] <- solution$values[, i]
    estimate_table[[paste0("h_state_", i)]] <- solution$h[, i]
    Wq <- scale_function(
      solution$grid, solution$roots[[i]],
      solution$partial_fraction[[i]], model$sigma[i]
    )
    estimate_table[[paste0("W_q_state_", i)]] <- Wq
  }
  write.csv(
    estimate_table,
    file.path(csv_dir, "fixed_point_and_scale_function_estimates.csv"),
    row.names = FALSE
  )
  write.csv(
    solution$history,
    file.path(csv_dir, "fixed_point_convergence.csv"),
    row.names = FALSE
  )

  contraction_table <- data.frame(
    state = seq_len(model$m),
    state_label = model$state_labels,
    q_i = -diag(model$Q),
    eta = solution$eta,
    K_i_continuous = solution$K_continuous_by_state,
    K_i_discrete = solution$K_discrete_by_state
  )
  write.csv(
    contraction_table,
    file.path(csv_dir, "contraction_diagnostics.csv"),
    row.names = FALSE
  )

  # Figure 1 and Figure 2 are always generated from the main solution.
  fig1_ultimate_ruin(
    solution, file.path(fig_dir, "Figure1_ultimate_ruin_probability_curves.png")
  )
  fig2_fixed_point_convergence(
    solution, file.path(fig_dir, "Figure2_fixed_point_convergence.png"), tol
  )

  # ---- Monte Carlo comparison ----
  mc_table <- NULL
  if (run_mc) {
    cat("\n--- Independent Monte Carlo comparison ---\n")
    mc_table <- run_monte_carlo_comparison(
      solution = solution,
      reserves = reserves,
      n_paths = n_paths,
      horizons = horizons,
      seed = seed,
      progress = progress_mc
    )
    write.csv(
      mc_table,
      file.path(mc_dir, "monte_carlo_comparison.csv"),
      row.names = FALSE
    )
    diagnostic_columns <- c(
      "initial_reserve", "initial_state", "previous_horizon", "horizon",
      "ruined_paths", "newly_ruined_paths",
      "paths_at_risk_at_interval_start",
      "incremental_ruin_probability",
      "conditional_interval_ruin_probability",
      "right_censored_paths", "right_censored_fraction",
      "no_new_ruin_observed", "low_event_count_warning"
    )
    write.csv(
      mc_table[, diagnostic_columns, drop = FALSE],
      file.path(mc_dir, "monte_carlo_horizon_diagnostics.csv"),
      row.names = FALSE
    )
    fig3_fixed_point_vs_mc(
      solution, mc_table,
      file.path(fig_dir, "Figure3_fixed_point_vs_monte_carlo.png")
    )
    print(mc_table)
  }

  # ---- Sensitivity analysis ----
  sensitivity_table <- NULL
  sensitivity_impact_table <- NULL
  if (run_sensitivity) {
    cat("\n--- Sensitivity analysis ---\n")
    sensitivity_table <- run_sensitivity_analysis(
      model = model,
      reserve = reserves[1],
      scales = sensitivity_scales,
      weight_tilts = weight_tilts,
      x_max = x_max,
      n_grid = n_grid,
      tol = tol,
      max_iter = max_iter
    )
    write.csv(
      sensitivity_table,
      file.path(csv_dir, "sensitivity_analysis_all_parameters.csv"),
      row.names = FALSE
    )
    sensitivity_impact_table <- prepare_sensitivity_impact(
      sensitivity_table, model
    )
    write.csv(
      sensitivity_impact_table,
      file.path(csv_dir, "sensitivity_impact_ranges.csv"),
      row.names = FALSE
    )
    fig4_sensitivity(
      sensitivity_impact_table,
      file.path(fig_dir, "Figure4_sensitivity_impact_ranges.png"),
      model
    )
  }

  # ---- Numerical stability ----
  grid_table <- domain_table <- NULL
  if (run_stability) {
    cat("\n--- Numerical stability analysis ---\n")
    grid_table <- run_grid_stability(
      model, reserves = reserves,
      grids = c(201, 401, 801),
      x_max = x_max, tol = tol, max_iter = max_iter
    )
    domain_table <- run_domain_stability(
      model, reserves = reserves,
      x_max_values = c(20, 40, 60),
      dx = x_max / (n_grid - 1),
      tol = tol, max_iter = max_iter
    )
    write.csv(
      grid_table,
      file.path(stability_dir, "grid_refinement_stability.csv"),
      row.names = FALSE
    )
    write.csv(
      domain_table,
      file.path(stability_dir, "domain_truncation_stability.csv"),
      row.names = FALSE
    )
    fig5_numerical_stability(
      grid_table, domain_table,
      file.path(fig_dir, "Figure5_numerical_stability.png"),
      model
    )
  }

  # ---- Two-parameter heatmap ----
  heatmap_table <- NULL
  if (make_heatmap) {
    cat("\n--- Two-parameter sensitivity heatmap ---\n")
    heatmap_table <- compute_two_parameter_sensitivity(
      model = model,
      reserve = reserves[1],
      state = 1,
      lambda_scales = heatmap_scales,
      theta_scales = heatmap_scales,
      x_max = x_max,
      n_grid = n_grid,
      tol = tol,
      max_iter = max_iter
    )
    write.csv(
      heatmap_table,
      file.path(csv_dir, "two_parameter_sensitivity_heatmap.csv"),
      row.names = FALSE
    )
    fig6_two_parameter_heatmap(
      heatmap_table,
      file.path(fig_dir, "Figure6_two_parameter_sensitivity_heatmap.png"),
      state = 1, reserve = reserves[1]
    )
  }

  # ---- Optional two-component baseline reproduction ----
  baseline_result <- NULL
  if (!is.null(baseline_model)) {
    cat("\n--- Optional two-component baseline reproduction ---\n")
    baseline_dir <- make_dir(file.path(root, "05_Baseline_Reproduction"))
    clear_generated_dir(baseline_dir)
    baseline_result <- run_baseline_reproduction(
      baseline_model = baseline_model,
      published_values = published_values,
      x_max = x_max,
      n_grid = n_grid,
      tol = tol,
      max_iter = max_iter
    )
    write.csv(
      baseline_result$solution$root_table,
      file.path(baseline_dir, "baseline_characteristic_roots.csv"),
      row.names = FALSE
    )
    if (!is.null(baseline_result$comparison)) {
      write.csv(
        baseline_result$comparison,
        file.path(baseline_dir, "baseline_published_comparison.csv"),
        row.names = FALSE
      )
    }
    saveRDS(
      baseline_result,
      file.path(baseline_dir, "baseline_reproduction_results.rds")
    )
    writeLines(
      baseline_result$note,
      file.path(baseline_dir, "baseline_reproduction_note.txt")
    )
  }

  # ---- Reproducibility and environment records ----
  writeLines(
    capture.output(sessionInfo()),
    file.path(root, "R_session_info.txt")
  )

  config_lines <- c(
    "FYP ruin probability analysis configuration",
    "============================================",
    paste("Run time:", Sys.time()),
    paste("R version:", getRversion()),
    paste("Operating system:", Sys.info()[["sysname"]]),
    paste("Desktop directory:", desktop_dir),
    paste("Project output directory:", root),
    paste("Number of states:", model$m),
    paste("Mixture components by state:",
          paste(vapply(model$p, length, integer(1)), collapse = ", ")),
    paste("x_max:", x_max),
    paste("n_grid:", n_grid),
    paste("dx:", x_max / (n_grid - 1)),
    paste("Iteration tolerance:", tol),
    paste("Maximum iterations:", max_iter),
    paste("Monte Carlo enabled:", run_mc),
    paste("Sensitivity analysis enabled:", run_sensitivity),
    paste("Numerical stability analysis enabled:", run_stability),
    paste("Two-parameter heatmap enabled:", make_heatmap),
    paste("Monte Carlo paths per reserve/state:", n_paths),
    paste("Monte Carlo horizons:", paste(horizons, collapse = ", ")),
    paste("Random seed:", seed),
    paste("Fixed-point converged:", solution$converged),
    paste("Fixed-point iterations:", solution$iterations),
    paste("eta:", solution$eta),
    paste("Continuous K:", solution$K_continuous),
    paste("Discrete K:", solution$K_discrete),
    paste("Final a posteriori bound:", solution$final_error_bound),
    "",
    "Interpretation notes:",
    "- The literature baseline is from Bu et al. (2026), Table 5.1; the extension is mean-preserving.",
    "- Monte Carlo estimates are finite-horizon ruin probabilities.",
    "- Paths not ruined by a horizon are right-censored, not proven ultimate survivors.",
    "- Equal estimates across horizons mean no additional ruin was observed in the simulated paths.",
    "- Fixed-point iteration error bounds do not include grid quadrature",
    "  and infinite-domain truncation errors.",
    "- Numerical stability tables assess grid and domain sensitivity."
  )
  writeLines(config_lines, file.path(root, "run_configuration.txt"))

  readme_lines <- c(
    "FYP RUIN ANALYSIS OUTPUT",
    "========================",
    paste("Output folder:", root),
    "",
    "01_CSV_Results:",
    "- model_parameter_table.csv",
    "- characteristic_roots_and_coefficients.csv",
    "- fixed_point_and_scale_function_estimates.csv",
    "- fixed_point_convergence.csv",
    "- contraction_diagnostics.csv",
    "- sensitivity_analysis_all_parameters.csv (if enabled)",
    "- sensitivity_impact_ranges.csv (if enabled)",
    "- two_parameter_sensitivity_heatmap.csv (if enabled)",
    "",
    "02_Figures:",
    "- Figure1_ultimate_ruin_probability_curves.png",
    "- Figure2_fixed_point_convergence.png",
    "- Figure3_fixed_point_vs_monte_carlo.png (if MC enabled; interval-dot comparison)",
    "- Figure4_sensitivity_impact_ranges.png (if sensitivity enabled; horizontal impact ranges)",
    "- Figure5_numerical_stability.png (if stability enabled)",
    "- Figure6_two_parameter_sensitivity_heatmap.png (if heatmap enabled)",
    "",
    "03_Stability_Analysis:",
    "- grid_refinement_stability.csv",
    "- domain_truncation_stability.csv",
    "",
    "04_Monte_Carlo:",
    "- monte_carlo_comparison.csv",
    "- monte_carlo_horizon_diagnostics.csv",
    "",
    "05_Baseline_Reproduction (optional):",
    "- two-component model diagnostics and benchmark comparison if supplied",
    "",
    "Baseline inputs are taken from Bu, Cao, Sun & Jiang (2026), Table 5.1.",
    "The three-component extension preserves the baseline expected claim size.",
    "Its split weights and adjusted rates are a transparent modelling construction,",
    "not parameter values reported in the reference paper."
  )
  writeLines(readme_lines, file.path(root, "README_results.txt"))

  result_object <- list(
    solution = solution,
    monte_carlo = mc_table,
    sensitivity = sensitivity_table,
    sensitivity_impact = sensitivity_impact_table,
    grid_stability = grid_table,
    domain_stability = domain_table,
    heatmap = heatmap_table,
    baseline = baseline_result,
    output_folder = root
  )
  saveRDS(result_object, file.path(root, "analysis_results.rds"))

  # ---- Optional ZIP archive ----
  zip_path <- NA_character_
  zip_ok <- FALSE
  if (isTRUE(create_archive)) {
    zip_path <- file.path(desktop_dir, paste0(folder_name, ".zip"))
    zip_ok <- create_zip_archive(root, zip_path)
  }

  cat("\n============================================================\n")
  cat("ANALYSIS FINISHED\n")
  cat("Output folder:\n", root, "\n", sep = "")
  if (isTRUE(create_archive) && zip_ok) {
    cat("ZIP archive:\n", zip_path, "\n", sep = "")
  } else if (isTRUE(create_archive)) {
    cat("ZIP creation failed; all output files remain in the project folder.\n")
  } else {
    cat("ZIP creation deferred to the two-stage project runner.\n")
  }
  cat("============================================================\n")

  invisible(c(
    result_object,
    list(zip_file = if (zip_ok) zip_path else NA_character_)
  ))
}

# =============================================================================
# 12. Literature parameter set and mean-preserving three-component extension
# =============================================================================

build_literature_models <- function() {
  # Bu, Cao, Sun & Jiang (2026), Table 5.1.
  # Rows are Regimes 1, 2 and 3; off-diagonal entries are q_ij.
  Q_literature <- matrix(
    c(
      -0.30, 0.18, 0.12,
       0.10,-0.22, 0.12,
       0.21, 0.14,-0.35
    ),
    nrow = 3, byrow = TRUE
  )

  p1 <- c(0.65, 0.31, 0.45)
  p2 <- 1 - p1
  theta1 <- c(2.00, 1.80, 2.20)
  theta2 <- c(1.20, 1.00, 1.40)

  sigma <- c(1.00, 0.90, 1.10)
  lambda <- c(1.00, 1.00, 1.00)
  # Use the values as printed in Table 5.1 (four decimal places).
  mu <- c(0.9250, 1.2933, 0.8961)
  labels <- c("Regime 1", "Regime 2", "Regime 3")

  baseline_model <- make_model(
    Q = Q_literature,
    mu = mu,
    sigma = sigma,
    lambda = lambda,
    p = lapply(seq_len(3), function(i) c(p1[i], p2[i])),
    theta = lapply(seq_len(3), function(i) c(theta1[i], theta2[i])),
    state_labels = labels
  )

  # Controlled three-component extension:
  # retain the first component and split the original second-component weight
  # equally across two distinct exponential rates:
  #   p_2/2 at (4/3)*theta_2 and p_2/2 at (4/5)*theta_2.
  # This preserves the mean contribution of the second component because
  #   (1/2)/(4 theta/3) + (1/2)/(4 theta/5) = 1/theta.
  # Thus E[J_i] is unchanged, while the claim-size distribution's shape changes.
  extension_p <- lapply(seq_len(3), function(i) {
    c(p1[i], p2[i] / 2, p2[i] / 2)
  })
  extension_theta <- lapply(seq_len(3), function(i) {
    c(theta1[i], (4 / 3) * theta2[i], (4 / 5) * theta2[i])
  })

  extension_model <- make_model(
    Q = Q_literature,
    mu = mu,
    sigma = sigma,
    lambda = lambda,
    p = extension_p,
    theta = extension_theta,
    state_labels = labels
  )

  mean_baseline <- vapply(seq_len(3), function(i) {
    sum(baseline_model$p[[i]] / baseline_model$theta[[i]])
  }, numeric(1))
  mean_extension <- vapply(seq_len(3), function(i) {
    sum(extension_model$p[[i]] / extension_model$theta[[i]])
  }, numeric(1))

  if (max(abs(mean_baseline - mean_extension)) > 1e-10) {
    stop("The three-component construction failed to preserve mean claim size.")
  }
  if (any(vapply(extension_model$theta, function(z) anyDuplicated(z) > 0L,
                  logical(1)))) {
    stop("The extension requires distinct exponential rates in each regime.")
  }
  validate_model(baseline_model)
  validate_model(extension_model)

  construction_table <- do.call(rbind, lapply(seq_len(3), function(i) {
    data.frame(
      state = i,
      state_label = labels[i],
      q_i = -Q_literature[i, i],
      mu = mu[i],
      sigma = sigma[i],
      lambda = lambda[i],
      baseline_p1 = baseline_model$p[[i]][1],
      baseline_p2 = baseline_model$p[[i]][2],
      baseline_theta1 = baseline_model$theta[[i]][1],
      baseline_theta2 = baseline_model$theta[[i]][2],
      extension_p1 = extension_model$p[[i]][1],
      extension_p2 = extension_model$p[[i]][2],
      extension_p3 = extension_model$p[[i]][3],
      extension_theta1 = extension_model$theta[[i]][1],
      extension_theta2 = extension_model$theta[[i]][2],
      extension_theta3 = extension_model$theta[[i]][3],
      mean_claim_baseline = mean_baseline[i],
      mean_claim_extension = mean_extension[i],
      absolute_mean_difference = abs(mean_baseline[i] - mean_extension[i]),
      second_moment_baseline = 2 * sum(
        baseline_model$p[[i]] / baseline_model$theta[[i]]^2
      ),
      second_moment_extension = 2 * sum(
        extension_model$p[[i]] / extension_model$theta[[i]]^2
      )
    )
  }))

  list(
    Q = Q_literature,
    baseline = baseline_model,
    extension = extension_model,
    construction_table = construction_table
  )
}

# =============================================================================
# 13. Two-stage execution: literature reproduction, then main extension
# =============================================================================

run_two_stage_analysis <- function(
    desktop_dir = FYP_DESKTOP_DIR,
    folder_name = "FYP_Ruin_Analysis",
    x_max = 40,
    n_grid = 401,
    tol = 1e-7,
    max_iter = 5000,
    reserves = c(5, 10),
    n_paths = 5000,
    horizons = c(200, 500, 1000, 2000),
    run_mc = TRUE,
    run_stability = TRUE,
    run_sensitivity = TRUE,
    make_heatmap = TRUE,
    seed = 2026,
    progress_mc = TRUE) {

  if (is.null(desktop_dir) || !nzchar(desktop_dir) || !dir.exists(desktop_dir)) {
    desktop_dir <- get_desktop()
  }
  desktop_dir <- normalizePath(desktop_dir, winslash = "/", mustWork = TRUE)

  project_root <- make_dir(file.path(desktop_dir, folder_name))
  baseline_dir <- file.path(project_root, "01_Baseline_Reproduction")
  extension_dir <- file.path(project_root, "02_Three_Component_Extension")
  comparison_dir <- file.path(project_root, "03_Baseline_vs_Extension")

  # Clear only the known generated subfolders and known legacy output names.
  for (d in c(baseline_dir, extension_dir, comparison_dir)) {
    clear_generated_dir(d)
  }
  legacy_dirs <- c(
    "01_CSV_Results", "02_Figures", "03_Stability_Analysis",
    "04_Monte_Carlo", "05_Baseline_Reproduction"
  )
  for (d in legacy_dirs) {
    old_path <- file.path(project_root, d)
    if (dir.exists(old_path)) unlink(old_path, recursive = TRUE, force = TRUE)
  }
  legacy_files <- c(
    "README_results.txt", "R_session_info.txt", "analysis_results.rds",
    "run_configuration.txt"
  )
  for (f in legacy_files) {
    old_path <- file.path(project_root, f)
    if (file.exists(old_path)) unlink(old_path, force = TRUE)
  }
  make_dir(comparison_dir)

  models <- build_literature_models()

  cat("\n############################################################\n")
  cat("STAGE 1: REPRODUCE THE TWO-COMPONENT LITERATURE BASELINE\n")
  cat("############################################################\n")

  baseline_result <- run_complete_analysis(
    model = models$baseline,
    desktop_dir = desktop_dir,
    folder_name = "FYP_Ruin_Analysis_Baseline",
    output_dir = baseline_dir,
    create_archive = FALSE,
    x_max = x_max,
    n_grid = n_grid,
    tol = tol,
    max_iter = max_iter,
    reserves = reserves,
    n_paths = n_paths,
    horizons = horizons,
    run_mc = FALSE,
    run_stability = FALSE,
    run_sensitivity = FALSE,
    make_heatmap = FALSE,
    seed = seed,
    progress_mc = FALSE
  )

  # Published Table 5.2 and Table 5.3: roots and partial-fraction coefficients.
  published_roots <- c(
    -3.3332, -1.5350, -0.6291, 0.4473,
    -4.1806, -1.6330, -0.4789, 0.2991,
    -3.0695, -1.8362, -0.6568, 0.4813
  )
  published_b <- c(
    -0.1547, -0.0482, -0.2968, 0.4997,
    -0.1792, -0.0186, -0.2071, 0.4050,
    -0.1374, -0.0471, -0.3541, 0.5386
  )
  root_reference <- data.frame(
    state = rep(1:3, each = 4),
    root_index = rep(1:4, times = 3),
    published_root = published_roots,
    published_partial_fraction_coefficient = published_b
  )
  root_comparison <- merge(
    baseline_result$solution$root_table,
    root_reference,
    by = c("state", "root_index"),
    all = TRUE,
    sort = TRUE
  )
  root_comparison$root_absolute_error <- abs(
    root_comparison$root - root_comparison$published_root
  )
  root_comparison$coefficient_absolute_error <- abs(
    root_comparison$partial_fraction_coefficient -
      root_comparison$published_partial_fraction_coefficient
  )

  # Published Table 5.7: regime-switching ruin probabilities.
  reserve_reference <- c(0, 0.5, 1, 1.5, 2, 3)
  published_psi <- c(
    1.0000, 0.7799, 0.6508, 0.5540, 0.4748, 0.3512,
    1.0000, 0.7277, 0.6115, 0.5271, 0.4563, 0.3426,
    1.0000, 0.7966, 0.6668, 0.5676, 0.4861, 0.3590
  )
  ruin_reference <- data.frame(
    state = rep(1:3, each = length(reserve_reference)),
    reserve = rep(reserve_reference, times = 3),
    published_value = published_psi
  )
  ruin_comparison <- ruin_reference
  ruin_comparison$computed_value <- mapply(
    function(x, i) predict_fixed_point(
      baseline_result$solution, x, i, component = "psi"
    ),
    ruin_comparison$reserve,
    ruin_comparison$state
  )
  ruin_comparison$absolute_error <- abs(
    ruin_comparison$computed_value - ruin_comparison$published_value
  )
  ruin_comparison$within_0_005 <- ruin_comparison$absolute_error <= 0.005

  literature_validation_dir <- make_dir(
    file.path(baseline_dir, "05_Literature_Validation")
  )
  write.csv(
    root_comparison,
    file.path(literature_validation_dir, "baseline_roots_and_coefficients_vs_paper.csv"),
    row.names = FALSE
  )
  write.csv(
    ruin_comparison,
    file.path(literature_validation_dir, "baseline_ruin_probabilities_vs_table_5_7.csv"),
    row.names = FALSE
  )
  writeLines(
    c(
      "LITERATURE BASELINE VALIDATION",
      "==============================",
      "Parameter source: Bu, Cao, Sun & Jiang (2026), Table 5.1.",
      "Characteristic-root and coefficient references: Tables 5.2 and 5.3.",
      "Ruin-probability references: Table 5.7.",
      paste("Maximum absolute root error:",
            format(max(root_comparison$root_absolute_error, na.rm = TRUE), digits = 8)),
      paste("Maximum absolute coefficient error:",
            format(max(root_comparison$coefficient_absolute_error, na.rm = TRUE), digits = 8)),
      paste("Maximum absolute ruin-probability error:",
            format(max(ruin_comparison$absolute_error, na.rm = TRUE), digits = 8)),
      paste("Number of Table 5.7 points within 0.005:",
            sum(ruin_comparison$within_0_005, na.rm = TRUE), "of", nrow(ruin_comparison)),
      "Published ruin probabilities are rounded to four decimal places.",
      "Small differences may arise from numerical grid and quadrature settings.",
      "Do not describe the baseline as reproduced exactly unless the comparison table supports that claim."
    ),
    file.path(literature_validation_dir, "literature_validation_note.txt")
  )

  cat("\n############################################################\n")
  cat("STAGE 2: THREE-COMPONENT HYPEREXPONENTIAL EXTENSION\n")
  cat("############################################################\n")

  extension_result <- run_complete_analysis(
    model = models$extension,
    desktop_dir = desktop_dir,
    folder_name = "FYP_Ruin_Analysis_Extension",
    output_dir = extension_dir,
    create_archive = FALSE,
    x_max = x_max,
    n_grid = n_grid,
    tol = tol,
    max_iter = max_iter,
    reserves = reserves,
    n_paths = n_paths,
    horizons = horizons,
    run_mc = run_mc,
    run_stability = run_stability,
    run_sensitivity = run_sensitivity,
    make_heatmap = make_heatmap,
    seed = seed,
    progress_mc = progress_mc
  )

  # Record how the three-component model is constructed from Table 5.1.
  write.csv(
    models$construction_table,
    file.path(comparison_dir, "three_component_mean_preserving_construction.csv"),
    row.names = FALSE
  )

  # Compare baseline and extension at x=1 in each economic regime.
  comparison_at_one <- data.frame(
    state = 1:3,
    state_label = models$baseline$state_labels,
    initial_reserve = 1,
    baseline_two_component = vapply(1:3, function(i) {
      predict_fixed_point(baseline_result$solution, 1, i)
    }, numeric(1)),
    extension_three_component = vapply(1:3, function(i) {
      predict_fixed_point(extension_result$solution, 1, i)
    }, numeric(1)),
    mean_claim_size_baseline = models$construction_table$mean_claim_baseline,
    mean_claim_size_extension = models$construction_table$mean_claim_extension
  )
  comparison_at_one$absolute_change <- abs(
    comparison_at_one$extension_three_component -
      comparison_at_one$baseline_two_component
  )
  comparison_at_one$percentage_change <- 100 * (
    comparison_at_one$extension_three_component /
      comparison_at_one$baseline_two_component - 1
  )
  write.csv(
    comparison_at_one,
    file.path(comparison_dir, "baseline_vs_extension_at_x1.csv"),
    row.names = FALSE
  )

  # Save the full reserve-wise comparison on the common computational grid.
  curve_comparison <- data.frame(initial_reserve = extension_result$solution$grid)
  for (i in 1:3) {
    base_curve <- baseline_result$solution$values[, i]
    ext_curve <- extension_result$solution$values[, i]
    curve_comparison[[paste0("baseline_psi_state_", i)]] <- base_curve
    curve_comparison[[paste0("extension_psi_state_", i)]] <- ext_curve
    curve_comparison[[paste0("difference_state_", i)]] <- ext_curve - base_curve
  }
  write.csv(
    curve_comparison,
    file.path(comparison_dir, "baseline_vs_extension_full_curves.csv"),
    row.names = FALSE
  )

  combined_results <- list(
    baseline = baseline_result,
    extension = extension_result,
    baseline_root_comparison = root_comparison,
    baseline_ruin_comparison = ruin_comparison,
    model_comparison_at_x1 = comparison_at_one,
    full_curve_comparison = curve_comparison,
    construction_table = models$construction_table,
    output_folder = project_root
  )
  saveRDS(combined_results, file.path(project_root, "two_stage_analysis_results.rds"))

  top_readme <- c(
    "FYP RUIN PROBABILITY ANALYSIS — TWO-STAGE RESULTS",
    "=================================================",
    paste("Output folder:", project_root),
    "",
    "01_Baseline_Reproduction:",
    "- Three regimes and two-component hyperexponential claim sizes.",
    "- Parameters Q, mu, sigma, lambda, p and theta are from Bu et al. (2026), Table 5.1.",
    "- Root/coefficient checks use Tables 5.2 and 5.3; ruin-probability checks use Table 5.7.",
    "- Monte Carlo, sensitivity and stability runs are disabled for this short validation stage.",
    "",
    "02_Three_Component_Extension:",
    "- Three regimes and three-component hyperexponential claim sizes.",
    "- Q, mu, sigma and lambda are unchanged from the literature baseline.",
    "- The original second-component weight is split equally into two components.",
    "- Their rates are (4/3)*theta_2 and (4/5)*theta_2, preserving E[J_i] exactly.",
    "- Fixed-point iteration, Monte Carlo, sensitivity, stability and heatmap outputs are stored here.",
    "",
    "03_Baseline_vs_Extension:",
    "- Construction details and mean-preservation checks.",
    "- Ruin-probability comparison at x=1 and over the full reserve grid.",
    "",
    "Monte Carlo settings retained from the accepted implementation:",
    paste("- Paths per reserve/state:", n_paths),
    paste("- Horizons:", paste(horizons, collapse = ", ")),
    "- Brownian-bridge correction, 95% Wilson confidence intervals and right-censoring diagnostics.",
    "- No additional Monte Carlo tuning or sample-size increase was introduced.",
    "",
    "Interpretation:",
    "- The baseline parameters are literature-derived.",
    "- The three-component split is a transparent extension construction, not a parameter set printed in the paper.",
    "- Finite-horizon Monte Carlo estimates are not ultimate ruin probabilities; unruined paths are right-censored."
  )
  writeLines(top_readme, file.path(project_root, "README_two_stage_analysis.txt"))
  writeLines(
    capture.output(sessionInfo()),
    file.path(project_root, "R_session_info.txt")
  )

  zip_path <- file.path(desktop_dir, paste0(folder_name, ".zip"))
  zip_ok <- create_zip_archive(project_root, zip_path)

  cat("\n============================================================\n")
  cat("TWO-STAGE FYP ANALYSIS FINISHED\n")
  cat("Project folder:\n", project_root, "\n", sep = "")
  if (zip_ok) {
    cat("Combined ZIP archive:\n", zip_path, "\n", sep = "")
  } else {
    cat("ZIP creation failed; all results remain in the project folder.\n")
  }
  cat("============================================================\n")

  invisible(c(
    combined_results,
    list(zip_file = if (zip_ok) zip_path else NA_character_)
  ))
}

# =============================================================================
# 14. One-step execution
# =============================================================================
# In RStudio:
#   1. (Recommended) Session > Restart R.
#   2. Run source(file.choose()) and select this complete .R file.
#   3. The script runs the literature baseline first, then the three-component
#      extension, and saves both stages plus a combined ZIP on the Desktop.
#
# The main extension uses the accepted Monte Carlo settings unchanged:
# 5,000 paths, horizons 200/500/1000/2000, Brownian-bridge correction,
# 95% Wilson confidence intervals and right-censoring diagnostics.
# =============================================================================

RUN_FYP_ANALYSIS <- TRUE

if (isTRUE(RUN_FYP_ANALYSIS)) {
  fyp_results <- run_two_stage_analysis(
    desktop_dir = FYP_DESKTOP_DIR,
    folder_name = "FYP_Ruin_Analysis",
    x_max = 40,
    n_grid = 401,
    tol = 1e-7,
    max_iter = 5000,
    reserves = c(5, 10),
    n_paths = 5000,
    horizons = c(200, 500, 1000, 2000),
    run_mc = TRUE,
    run_stability = TRUE,
    run_sensitivity = TRUE,
    make_heatmap = TRUE,
    seed = 2026,
    progress_mc = TRUE
  )
}

# =============================================================================
# End of script
# =============================================================================