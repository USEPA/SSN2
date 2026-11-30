skip_on_cran()

skip_if_not(identical(Sys.getenv("SSN2_RUN_EXTRAS"), "true"))

test_that("group labels preserve model matrix names and missing values", {
  d <- data.frame(g = rep(c("a", "b", "c"), 4), h = rep(c("q", "r"), 6),
    f = factor(rep(c("u", "v"), 6), levels = c("u", "v", "w")))
  for (form in list(~g - 1, ~g:h - 1, ~h:g - 1, ~f - 1, ~g:f - 1, ~as.factor(h) - 1)) {
    matrix <- model.matrix(form, d)
    expect_identical(model_matrix_group_labels(form, d), colnames(matrix)[max.col(matrix)])
  }
  expect_identical(model_matrix_group_labels(~g:h - 1,
    data.frame(g = c("a", NA), h = c("q", "r")), na_pass = TRUE), c("ga:hq", NA_character_))
})

test_that("GRTS rows reproduce block predictions with explicit indices", {
  skip_if_not_installed("spsurvey")
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[1:12, ]
  fit <- ssn_lm(Summer_mn ~ ELEV_DEM, network,
    tailup_type = "none", taildown_type = "none",
    euclid_initial = euclid_initial("exponential", 1, 10000, known = "given"),
    nugget_initial = nugget_initial("nugget", .2, known = "given"))
  set.seed(2)
  keep <- get_block_spread_index("grts", fit$ssn.object$obs, 8)
  nodes <- get_block_spread_index("grts", fit$ssn.object$preds$CapeHorn, 4, "index_new")
  set.seed(2)
  actual <- predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
    local = list(size = 8, size_new = 4))
  expected <- predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE,
    local = list(index = keep, index_new = nodes))
  expect_equal(actual, expected, tolerance = 1e-10)
  for (x in list(seq_len(24), rep(1, 24), rep(1:8, 3))) {
    data <- sf::st_as_sf(data.frame(x = x, y = 0), coords = c("x", "y"), crs = NA)
    set.seed(2)
    selected <- get_block_spread_index("grts", data, 8)
    expect_length(unique(selected), 8)
    expect_true(all(selected %in% seq_len(24)))
  }
})

test_that("single-level character groups match full-level factor groups", {
  network <- mf04p
  network$obs <- network$obs[1:24, ]
  network$preds$CapeHorn <- network$preds$CapeHorn[1:8, ]
  network$obs$g <- rep(c("a", "b", "c"), length.out = 24)
  network$obs$h <- rep(c("x", "y"), length.out = 24)
  network$preds$CapeHorn$g <- "a"
  network$preds$CapeHorn$h <- "x"
  cases <- list(list(random = ~(1 | g)), list(random = ~(1 | g:h)),
    list(random = ~(1 | g/h)), list(partition_factor = ~g))
  for (options in cases) {
    fit <- do.call(ssn_lm, c(list(formula = Summer_mn ~ ELEV_DEM, ssn.object = network,
      tailup_type = "none", taildown_type = "none",
      euclid_initial = euclid_initial("exponential", 1, 10000, known = "given"),
      nugget_initial = nugget_initial("nugget", .2, known = "given")), options))
    factors <- fit
    for (name in c("g", "h")) {
      levels <- unique(fit$ssn.object$obs[[name]])
      factors$ssn.object$obs[[name]] <- factor(fit$ssn.object$obs[[name]], levels = levels)
      factors$ssn.object$preds$CapeHorn[[name]] <- factor(fit$ssn.object$preds$CapeHorn[[name]], levels = levels)
    }
    keep <- which(fit$ssn.object$obs$g == "a" & fit$ssn.object$obs$h == "x")
    for (local in list(FALSE, list(index = keep, index_new = 1:3))) {
      expect_equal(predict(fit, "CapeHorn", block = TRUE, se.fit = TRUE, local = local),
        predict(factors, "CapeHorn", block = TRUE, se.fit = TRUE, local = local), tolerance = 1e-10)
    }
  }
})
