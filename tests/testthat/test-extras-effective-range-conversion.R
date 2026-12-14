skip_on_cran()
skip_if_not(identical(Sys.getenv("SSN2_RUN_EXTRAS"), "true"),
            "set SSN2_RUN_EXTRAS = 'true' to run the extras suite")

test_that("effective ranges agree with covariance functions", {
  types <- c("exponential", "gaussian", "spherical", "circular", "cubic",
    "pentaspherical", "gravity", "rquad", "magnetic", "wave", "jbessel",
    "matern", "cauchy", "pexponential")
  compact <- c("spherical", "circular", "cubic", "pentaspherical")
  for (type in types) {
    shapes <- if (type == "matern") c(0.2, 0.5, 1, 2, 5) else if (euclid_has_extra(type)) c(0.5, 1, 1.6) else NA_real_
    for (shape in shapes) {
      extra <- if (is.na(shape)) NULL else shape
      range <- range_from_effective_range("euclid", type, 2, extra)
      params <- do.call(euclid_params, c(list(type, de = 1, range = range),
        if (!is.null(extra)) list(extra = extra)))
      expected <- if (type %in% compact) 0 else exp(-3)
      expect_equal(as.numeric(cov_matrix(params, list(euclid_mat = 2), FALSE)),
                   expected, tolerance = 1e-9, info = paste(type, shape))
    }
  }
  expect_equal(range_from_effective_range("euclid", "jbessel", 2) /
                 range_from_effective_range("euclid", "jbessel", 4), 2)
})

check_effective_range_transform <- function(component, type, extra = NULL, proportion = 0.4) {
  cap <- 12
  r_cap <- if (type == "matern") cap / 3 else range_from_effective_range(component, type, cap, extra)
  class_name <- paste(component, type, sep = "_")
  initial <- structure(list(initial = c(range = proportion * r_cap, extra = extra),
    is_known = c(range = FALSE)), class = class_name)
  transformed <- orig2optim_range_component(initial, TRUE, cap, component)
  expect_equal(unname(transformed$value), qlogis(min(proportion, 0.99)) + log(r_cap))
  restored <- optim2orig_range_component(transformed$value, cap, component,
    setNames(class_name, component), extra)
  expect_equal(restored, r_cap * min(proportion, 0.99), tolerance = 1e-10)
  scaled_cap <- if (type == "matern") 1000 * cap / 3 else
    range_from_effective_range(component, type, 1000 * cap, extra)
  initial$initial[["range"]] <- proportion * scaled_cap
  scaled <- orig2optim_range_component(initial, TRUE, 1000 * cap, component)
  expect_equal(unname(scaled$value - transformed$value),
    log(1000) * if (type == "pexponential") extra else 1, tolerance = 1e-10)
}

test_that("constrained range transforms use the effective range", {
  for (type in c("exponential", "gaussian", "spherical", "circular", "cubic",
                 "pentaspherical", "gravity", "rquad", "magnetic", "wave",
                 "matern", "cauchy", "pexponential")) {
    check_effective_range_transform("euclid", type, if (euclid_has_extra(type)) 1)
  }
  check_effective_range_transform("euclid", "exponential", proportion = 3.98 / 4)
  for (shape in c(0.5, 1.6)) {
    check_effective_range_transform("euclid", "pexponential", shape)
    check_effective_range_transform("euclid", "pexponential", shape, 0.995)
  }
})

check_stream_effective_range <- function(types) {
  for (component in c("tailup", "taildown")) {
    constructor <- get(paste0(component, "_params"))
    for (type in types) {
      range <- range_from_effective_range(component, type, 1)
      params <- constructor(type, de = 1, range = range)
      distance <- list(hydro_mat = 1, a_mat = 0, b_mat = 1, mask_mat = 1, w_mat = 1)
      expected <- if (type %in% c("linear", "spherical", "epa")) 0 else exp(-3)
      expect_equal(as.numeric(cov_matrix(params, distance)), expected, tolerance = 1e-9)
      expect_equal(effective_range_from_range(component, type, range), 1)
      check_effective_range_transform(component, type)
    }
  }
}

test_that("stream effective ranges agree with covariance functions", {
  check_stream_effective_range(c("linear", "spherical", "epa", "exponential", "mariah", "gaussian"))
})

test_that("stream wave uses the first effective-range crossing", {
  skip_if_not_installed("pracma")
  check_stream_effective_range("wave")
  range <- range_from_effective_range("tailup", "wave", 1)
  expect_true(all(stream_wave_connected(seq(0, 0.9999, length.out = 1000), range) > exp(-3)))
})

test_that("jbessel fits are unaffected by range_constrain", {
  ssn <- mf04p
  ssn$obs$binary <- rep(0:1, length.out = nrow(ssn$obs))
  for (glm in c(FALSE, TRUE)) {
    fit <- function(constrain) {
      if (glm) {
        ssn_glm(binary ~ ELEV_DEM, ssn, family = "binomial", euclid_type = "jbessel",
                range_constrain = constrain)
      } else {
        ssn_lm(Summer_mn ~ ELEV_DEM, ssn, euclid_type = "jbessel",
               ddf = "asymptotic", range_constrain = constrain)
      }
    }
    a <- fit(FALSE)
    b <- fit(TRUE)
    expect_identical(coef(a), coef(b))
    expect_identical(coef(a, "ssn"), coef(b, "ssn"))
    expect_identical(as.numeric(logLik(a)), as.numeric(logLik(b)))
  }
})

test_that("range cap setup respects supplied shapes and degenerate extent", {
  data <- sf::st_as_sf(data.frame(x = 0:1, y = 0), coords = c("x", "y"))
  initial <- list(tailup_initial = tailup_initial("exponential", range = 1, known = "range"),
    taildown_initial = taildown_initial("exponential"),
    euclid_initial = euclid_initial("cauchy", range = 3, extra = 2))
  setup <- get_range_constrain_setup(data, initial, TRUE)
  expect_true(setup$euclid_range_constrain)
  expect_true(setup$taildown_range_constrain)
  expect_false(setup$tailup_range_constrain)
  setup <- get_range_constrain_setup(data[c(1, 1), ], initial, TRUE)
  expect_null(setup$range_constrain_value)
})

test_that("random-dominant decorrelation grids use the low effective range", {
  bbox <- sf::st_bbox(mf04p$obs)
  D <- sqrt(sum((as.numeric(bbox)[3:4] - as.numeric(bbox)[1:2])^2))
  for (type in c("jbessel", "pexponential")) {
    grid <- ssn_decorrelate_grid(Summer_mn ~ ELEV_DEM, mf04p,
      tailup_type = "exponential", euclid_type = type, additive = "afvArea",
      random = ~netID, dense_grid = FALSE)
    random_column <- grep("^randcov_", names(grid), value = TRUE)
    rows <- grid[which(grid$euclid_type == type & grid[[random_column]] > 10 * grid$euclid_de), ]
    expect_equal(nrow(rows), if (type == "jbessel") 1L else 2L)
    extra <- if (type == "pexponential") rows$euclid_extra else rep(NA_real_, nrow(rows))
    er <- mapply(function(range, extra) effective_range_from_range("euclid", type, range, extra),
                 rows$euclid_range, extra)
    expect_equal(unname(er), rep(0.25 * D, nrow(rows)), tolerance = 1e-10)
    expect_length(unique(rows$tailup_range), 1)
    expect_equal(unique(rows$tailup_range), min(grid$tailup_range[grid$tailup_type == "exponential"]))
  }
})

test_that("component transforms decode the current Euclidean shape before the range", {
  classes <- c(tailup = "tailup_exponential", taildown = "taildown_none")
  for (type in c("cauchy", "pexponential")) {
    extra <- 1.6
    range <- 0.4 * range_from_effective_range("euclid", type, 12, extra)
    initial <- list(tailup_initial = tailup_initial("exponential", de = 1, range = 1),
      taildown_initial = taildown_initial_NA(taildown_initial("none")),
      euclid_initial = euclid_initial(type, de = 1, range = range, extra = extra, rotate = 0, scale = 1),
      nugget_initial = nugget_initial("nugget", nugget = 1))
    data <- list(tailup_range_constrain = TRUE, euclid_range_constrain = TRUE,
                 range_constrain_value = 12)
    val <- orig2optim_ssn_components(initial, data)$value
    recovered <- optim2orig_ssn_components(val, c(classes, euclid = paste0("euclid_", type)), 12)
    expect_equal(recovered[c("tailup_range", "euclid_range", "euclid_extra")],
                 c(tailup_range = 1, euclid_range = range, euclid_extra = extra), tolerance = 1e-10)
  }
})

test_that("mixed model fits constrain ranges by default", {
  ssn <- mf04p
  ssn$obs$count <- rep(c(1, 3, 2, 4), length.out = nrow(ssn$obs))
  args <- list(ssn.object = ssn, tailup_type = "exponential", taildown_type = "spherical",
               euclid_type = "gaussian", additive = "afvArea")
  model <- list(ssn_lm, ssn_glm)
  inputs <- list(c(list(formula = Summer_mn ~ ELEV_DEM, ddf = "asymptotic"), args),
                 c(list(formula = count ~ ELEV_DEM, family = "poisson"), args))
  for (i in seq_along(model)) {
    a <- do.call(model[[i]], inputs[[i]])
    b <- do.call(model[[i]], c(inputs[[i]], list(range_constrain = TRUE)))
    expect_equal(coef(a, "ssn"), coef(b, "ssn"))
  }
})
