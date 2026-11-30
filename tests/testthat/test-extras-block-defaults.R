skip_on_cran()
skip_if_not(identical(Sys.getenv("SSN2_RUN_EXTRAS"), "true"))

test_that("block spread and hybrid selections match explicit rows", {
  set.seed(2)
  network <- mf04p
  network$obs <- network$obs[seq_len(24), ]
  network$preds$CapeHorn <- network$preds$CapeHorn[seq_len(12), ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network,
    tailup_type = "none", taildown_type = "none",
    euclid_initial = euclid_initial("exponential", 1, 10000, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  c0 <- colMeans(as.matrix(covmatrix(fit, "CapeHorn")))
  for (size in c(1L, 7L, 24L, 30L)) {
    for (method in c("subset", "hybrid")) {
      set.seed(2)
      if (size >= fit$n) {
        keep <- seq_len(fit$n)
      } else if (method == "subset") {
        keep <- get_block_spread_index("random", fit$ssn.object$obs, size)
      } else {
        near <- order(abs(c0), decreasing = TRUE)[seq_len(floor(size / 2))]
        rest <- setdiff(seq_len(fit$n), near)
        spread <- get_block_spread_index("random", fit$ssn.object$obs[rest, ], size - length(near))
        keep <- c(near, rest[spread])
      }
      set.seed(2)
      actual <- predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
        local = list(method = method, size = size, size_new = Inf, ordering = "random"))
      expected <- predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
        local = list(method = "all", index = keep, size_new = Inf))
      expect_equal(actual, expected, tolerance = 1e-10)
    }
  }
})

test_that("block defaults preserve full selections without sampling", {
  local <- get_local_list_prediction_block(TRUE)
  expect_identical(local$method, "subset")
  expect_identical(local$method_new, "subset")
  expect_identical(local$ordering, "grts")
  expect_identical(get_local_list_prediction_block(list(size = Inf))$size, Inf)
  set.seed(2)
  seed <- .Random.seed
  expect_identical(get_block_spread_index("grts", mf04p$obs, Inf), seq_len(nrow(mf04p$obs)))
  expect_identical(.Random.seed, seed)
})

test_that("block selection validates controls and uses explicit rows independently", {
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[1:12, ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network,
    tailup_type = "none", taildown_type = "none",
    euclid_initial = euclid_initial("exponential", 1, 10000, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  bad <- list(method = "bad")
  set.seed(2)
  seed <- .Random.seed
  expect_equal(predict(fit, "CapeHorn", block = TRUE, type = "terms", local = bad),
    predict(fit, "CapeHorn", block = TRUE, type = "terms", local = FALSE))
  expect_equal(predict(fit, "CapeHorn", block = TRUE, interval = "confidence", local = bad),
    predict(fit, "CapeHorn", block = TRUE, interval = "confidence", local = FALSE))
  expect_identical(.Random.seed, seed)
  expect_error(predict(fit, "CapeHorn", block = TRUE, local = bad), "Invalid local method")
  expect_error(predict(fit, "CapeHorn", block = TRUE, .block_keep = 0), "block_keep")
  keep <- seq_len(fit$n) %in% c(1L, 4L, 7L)
  expect_equal(predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
    local = list(method = "subset", size_new = Inf), .block_keep = keep),
    predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
      local = list(index = which(keep), size_new = Inf)), tolerance = 1e-10)
  testthat::local_mocked_bindings(has_spsurvey = function() FALSE, .package = "SSN2")
  expect_error(predict(fit, "CapeHorn", block = TRUE,
    local = list(size = 4, index_new = 1:3)), "local\\$index\\.$")
  expect_error(predict(fit, "CapeHorn", block = TRUE,
    local = list(index = 1:4, size_new = 3)), "local\\$index_new\\.$")
  expect_no_error(predict(fit, "CapeHorn", block = TRUE,
    local = list(index = 1:4, index_new = 1:3)))
})

test_that("block ordering uses transformed coordinates with anisotropy", {
  skip_if_not_installed("GPvecchia")
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[1:12, ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network, anisotropy = TRUE,
    tailup_type = "none", taildown_type = "none",
    euclid_initial = euclid_initial("exponential", 1, 10000,
      rotate = pi / 4, scale = .2, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  obs <- get_block_selection_data(fit, fit$ssn.object$obs)
  grid <- get_block_selection_data(fit, fit$ssn.object$preds$CapeHorn)
  keep <- get_block_spread_index("maxmin", obs, 8)
  nodes <- get_block_spread_index("maxmin", grid, 4)
  raw <- get_block_spread_index("maxmin", fit$ssn.object$obs, 8)
  expect_false(identical(keep, raw))
  actual <- predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
    local = list(method = "subset", size = 8, method_new = "subset", size_new = 4, ordering = "maxmin"))
  expected <- predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
    local = list(index = keep, index_new = nodes, method_new = "subset"))
  expect_equal(actual, expected, tolerance = 1e-10)
})

test_that("block cross covariance uses kept columns in their original order", {
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[1:12, ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network,
    tailup_type = "none", taildown_type = "none",
    euclid_initial = euclid_initial("exponential", 1, 10000, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  keep <- c(12L, 2L, 18L, 5L)
  smaller <- fit
  smaller$ssn.object$obs <- fit$ssn.object$obs[keep, ]
  smaller$n <- length(keep)
  full <- get_block_quantities(fit, "CapeHorn", 1:12, 1:12, 1:3, 4)
  reduced <- get_block_quantities(fit, "CapeHorn", 1:12, 1:12, 1:3, 4, object_cross = smaller)
  expect_equal(reduced$c0, full$c0[keep], tolerance = 1e-10)
  expect_identical(reduced$s0, full$s0)
})

test_that("multiple blocks reuse the observed subset", {
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[1:8, ]
  network$preds$pred1km <- network$preds$pred1km[1:8, ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network,
    tailup_type = "none", taildown_type = "none",
    euclid_initial = euclid_initial("exponential", 1, 10000, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  original <- get_block_spread_index
  observed_calls <- 0L
  testthat::local_mocked_bindings(get_block_spread_index = function(ordering, data, k, index_name = "index") {
    if (identical(index_name, "index")) observed_calls <<- observed_calls + 1L
    original(ordering, data, k, index_name)
  }, .package = "SSN2")
  sets <- c("CapeHorn", "pred1km")
  set.seed(2)
  keep <- sample.int(fit$n, 8L)
  nodes <- lapply(sets, function(name) sample.int(nrow(fit$ssn.object$preds[[name]]), 4L))
  set.seed(2)
  result <- predict(fit, sets, block = TRUE, se.fit = TRUE,
    local = list(size = 8, size_new = 4, ordering = "random"))
  expect_identical(observed_calls, 1L)
  expect_identical(names(result), sets)
  for (i in seq_along(sets)) {
    pinned <- predict(fit, sets[i], block = TRUE, se.fit = TRUE,
      local = list(index = keep, index_new = nodes[[i]]))
    expect_equal(result[[i]], pinned, tolerance = 1e-10)
  }
  fit$ssn.object$preds$CapeHorn <- fit$ssn.object$preds$CapeHorn[FALSE, ]
  observed_calls <- 0L
  result <- predict(fit, c("CapeHorn", "pred1km"), block = TRUE,
    local = list(size = 8, size_new = 4, ordering = "random"))
  expect_null(result$CapeHorn)
  expect_identical(observed_calls, 1L)
  fit$ssn.object$preds$pred1km <- fit$ssn.object$preds$pred1km[FALSE, ]
  observed_calls <- 0L
  result <- predict(fit, c("CapeHorn", "pred1km"), block = TRUE,
    local = list(size = 8, size_new = 4, ordering = "random"))
  expect_identical(observed_calls, 0L)
  expect_identical(names(result), c("CapeHorn", "pred1km"))
})

test_that("block batch defaults follow the cross-covariance width", {
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[rep(1:12, length.out = 205), ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network,
    tailup_type = "none", taildown_type = "none",
    euclid_initial = euclid_initial("exponential", 1, 10000, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  batches <- integer()
  testthat::local_mocked_bindings(get_block_obs_covariance = function(object, newdata_name, rows, ...) {
    batches <<- c(batches, length(rows))
    matrix(0, nrow = length(rows), ncol = object$n)
  }, .package = "SSN2")
  cross <- fit
  cross$n <- 50000L
  get_block_quantities(fit, "CapeHorn", 1:205, 1:205, 1:2, NULL,
    compute_s0 = FALSE, object_cross = cross)
  expect_identical(batches, 205L)
  batches <- integer()
  cross$n <- 50001L
  get_block_quantities(fit, "CapeHorn", 1:205, 1:205, 1:2, NULL,
    compute_s0 = FALSE, object_cross = cross)
  expect_identical(batches, c(100L, 100L, 5L))
  batches <- integer()
  get_block_quantities(fit, "CapeHorn", 1:205, 1:205, 1:2, 150L,
    compute_s0 = FALSE, object_cross = cross)
  expect_identical(batches, c(150L, 55L))
})

test_that("automatic block defaults activate above 10000 for each side", {
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[rep(1:12, length.out = 10001), ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network,
    tailup_type = "none", taildown_type = "none",
    euclid_initial = euclid_initial("exponential", 1, 10000, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  calls <- list()
  testthat::local_mocked_bindings(
    get_block_spread_index = function(ordering, data, k, index_name = "index") {
      calls <<- c(calls, setNames(list(k), index_name))
      seq_len(min(k, nrow(data)))
    },
    get_block_quantities = function(...) stop("selection recorded"), .package = "SSN2")
  check <- function(model, count) {
    model$ssn.object$preds$CapeHorn <- model$ssn.object$preds$CapeHorn[seq_len(count), ]
    messages <- character()
    expect_error(withCallingHandlers(predict(model, "CapeHorn", block = TRUE),
      message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") }),
      "selection recorded")
    messages
  }
  fit$n <- 10000L
  small <- check(fit, 10000)
  expect_length(small, 0)
  expect_identical(calls, list(index_new = Inf))
  calls <- list()
  large_grid <- check(fit, 10001)
  expect_match(large_grid, "prediction locations")
  expect_identical(calls, list(index_new = 4000L))
  calls <- list()
  fit$n <- 10001L
  large_obs <- check(fit, 10000)
  expect_match(large_obs, "sample size")
  expect_identical(calls, list(index = 4000L, index_new = Inf))
  calls <- list()
  large_both <- check(fit, 10001)
  expect_match(large_both, "sample size and the number of prediction locations")
  expect_identical(calls, list(index = 4000L, index_new = 4000L))
})

test_that("covariance and hybrid rank negative covariance by magnitude", {
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[1:12, ]
  network$obs$g <- factor(rep(c("a", "b"), each = 12))
  network$obs$x <- rep(c(-2, 1), 12)
  network$preds$CapeHorn$g <- factor(rep("a", 12), levels = c("a", "b"))
  network$preds$CapeHorn$x <- 1
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network, random = ~(x | g),
    tailup_type = "none", taildown_type = "none", euclid_type = "none",
    nugget_initial = nugget_initial("nugget", 1, known = "given"),
    randcov_initial = randcov_initial(`1 | g` = .1, `x | g` = 2, known = "given"))
  c0 <- colMeans(as.matrix(covmatrix(fit, "CapeHorn")))
  expect_true(any(c0 < 0) && any(c0 > 0))
  expect_false(identical(order(c0, decreasing = TRUE)[1], order(abs(c0), decreasing = TRUE)[1]))
  near <- order(abs(c0), decreasing = TRUE)[1]
  rest <- setdiff(seq_len(fit$n), near)
  for (method in c("covariance", "hybrid")) {
    size <- if (method == "covariance") 1L else 2L
    keep <- if (method == "covariance") {
      order(abs(c0))[fit$n]
    } else c(near, rest[1])
    actual <- predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
      local = list(method = method, size = size, size_new = Inf, ordering = "none"))
    expected <- predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
      local = list(index = keep, size_new = Inf))
    expect_equal(actual, expected, tolerance = 1e-10)
  }
})


test_that("kept cross covariances agree across stream distance backends", {
  network <- mf04p
  network$path <- withr::local_tempdir()
  file.copy(file.path(mf04p$path, "binaryID.db"), network$path)
  network$obs <- network$obs[c(23, 2, 15, 4, 19, 6, 21, 8, 17, 10, 13, 12), ]
  network$obs$Summer_mn[2] <- NA
  network$preds <- list(CapeHorn = network$preds$CapeHorn[c(9, 1, 7, 2, 5, 4), ])
  ssn_create_distmat(network, predpts = "CapeHorn", among_predpts = TRUE, overwrite = TRUE)
  ssn_create_bigdist(network, predpts = "CapeHorn", among_predpts = TRUE,
    overwrite = TRUE, no_cores = 1, verbose = FALSE)
  for (types in list(c("exponential", "none"), c("none", "exponential"),
                     c("exponential", "exponential"))) {
    fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network, additive = "afvArea",
      tailup_initial = tailup_initial(types[1], de = .3, range = 10000, known = "given"),
      taildown_initial = taildown_initial(types[2], de = .3, range = 10000, known = "given"),
      nugget_initial = nugget_initial("nugget", .2, known = "given"))
    for (keep in list(c(7L, 1L, 4L), c(7L, 3L, 5L))) {
      smaller <- fit
      smaller$ssn.object$obs <- fit$ssn.object$obs[keep, ]
      smaller$n <- length(keep)
      for (name in c("CapeHorn", ".missing")) {
        for (backend in c("dense", "bigdata")) {
          rows <- seq_len(nrow(fit$ssn.object$preds[[name]]))
          full <- get_block_obs_covariance(fit, name, rows, backend = backend)
          selected <- get_block_obs_covariance(smaller, name, rows, backend = backend)
          expect_equal(unname(selected), unname(full[, keep, drop = FALSE]), tolerance = 1e-10)
        }
      }
    }
  }
})

test_that("a block spanning networks uses the selected rows on both sides", {
  network <- mf04p
  grid <- network$preds$pred1km
  network_id <- ssn_get_netgeom(grid, "NetworkID", reformat = TRUE)$NetworkID
  rows <- unlist(lapply(split(seq_along(network_id), network_id), head, 4), use.names = FALSE)
  expect_gt(length(unique(network_id[rows])), 1L)
  network$preds$pred1km <- grid[rows, ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network, additive = "afvArea",
    tailup_initial = tailup_initial("exponential", .4, 10000, known = "given"),
    taildown_initial = taildown_initial("exponential", .3, 10000, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  keep <- get_block_spread_index("pid", fit$ssn.object$obs, 8)
  nodes <- get_block_spread_index("pid", fit$ssn.object$preds$pred1km, 4, "index_new")
  actual <- predict(fit, "pred1km", block = TRUE, se.fit = TRUE,
    local = list(method = "subset", size = 8, method_new = "subset", size_new = 4, ordering = "pid"))
  expected <- predict(fit, "pred1km", block = TRUE, se.fit = TRUE,
    local = list(index = keep, index_new = nodes, method_new = "subset"))
  expect_equal(actual, expected, tolerance = 1e-10)
})


