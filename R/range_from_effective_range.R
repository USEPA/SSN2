# Convert a practical range to the covariance function's range parameter.
range_from_effective_range <- local({
  matern_roots <- new.env(parent = emptyenv())
  stream_roots <- new.env(parent = emptyenv())
  wave_root <- uniroot(function(x) sin(x) / x - exp(-3), c(2, pi), tol = 1e-12)$root
  jbessel_root <- uniroot(function(x) besselJ(x, 0) - exp(-3), c(2, 2.4), tol = 1e-12)$root
  mariah_root <- uniroot(function(x) log1p(90 * x) / (90 * x) - exp(-3), c(0.01, 4), tol = 1e-12)$root
  gaussian_root <- uniroot(function(x) 2 * exp(-x^2) * (1 - pnorm(x * sqrt(2))) - exp(-3), c(0, 4), tol = 1e-12)$root
  function(component, type, er, extra = NULL) {
    if (component %in% c("tailup", "taildown")) {
      return(switch(type,
        linear =, spherical =, epa = er,
        exponential = er / 3,
        mariah = er / mariah_root,
        gaussian = er / gaussian_root,
        wave = {
          if (!exists("wave", envir = stream_roots, inherits = FALSE)) {
            root <- uniroot(function(x) stream_wave_connected(x, 1) - exp(-3),
                            c(2, pi), tol = 1e-12)$root
            assign("wave", root, envir = stream_roots)
          }
          er / get("wave", envir = stream_roots, inherits = FALSE)
        },
        stop("Unsupported spatial covariance type.", call. = FALSE)
      ))
    }
    switch(type,
      exponential = er / 3,
      gaussian = er / sqrt(3),
      spherical =, circular =, cubic =, pentaspherical = er,
      gravity = er / sqrt(expm1(6)),
      rquad = er / sqrt(expm1(3)),
      magnetic = er / sqrt(expm1(2)),
      # Very small shapes can overflow or underflow the conversion.
      cauchy = er / sqrt(expm1(3 / extra)),
      pexponential = er^extra / 3,
      wave = er / wave_root,
      jbessel = jbessel_root / er,
      matern = {
        key <- sprintf("%.17g", extra)
        if (!exists(key, envir = matern_roots, inherits = FALSE)) {
          root <- uniroot(function(x) {
            eta <- sqrt(2 * extra) * x
            2^(1 - extra) / gamma(extra) * eta^extra * besselK(eta, extra) - exp(-3)
          }, c(0.01, 10), tol = 1e-12)$root
          assign(key, root, envir = matern_roots)
        }
        root <- get(key, envir = matern_roots, inherits = FALSE)
        er / root
      },
      stop("Unsupported spatial covariance type.", call. = FALSE)
    )
  }
})

effective_range_from_range <- function(component, type, range, extra = NULL) {
  if (type == "matern") return(3 * range)
  if (type == "pexponential") return((3 * range)^(1 / extra))
  if (type == "jbessel") return(range_from_effective_range(component, type, 1) / range)
  range / range_from_effective_range(component, type, 1, extra)
}
