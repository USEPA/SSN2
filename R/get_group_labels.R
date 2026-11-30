#' Row group labels derived from a one-sided formula's model.matrix()
#'
#' @param reform A one-sided formula for the grouping variable(s).
#' @param data The data.
#' @param xlev Optional factor levels to enforce (from \code{.getXlevels()}),
#'   so this call spans the same levels as a different (e.g. full) data set.
#' @param na_pass If \code{TRUE}, use \code{na.action = na.pass} (for newdata-side
#'   calls, where a missing predictor value should surface as \code{NA} rather
#'   than error or drop the row); if \code{FALSE}, use the default \code{na.action}
#'   (for data/obdata-side calls, matching existing behavior there)
#'
#' @details Factor and character groups use the "varname + level" convention
#'   of \code{model.matrix()}, joined by colons for interactions. Other column
#'   types use \code{model.matrix()} directly.
#'
#' @return A character vector, one group label per row of \code{data}.
#'
#' @noRd
model_matrix_group_labels <- function(reform, data, xlev = NULL, na_pass = FALSE) {
  mf <- if (na_pass) {
    model.frame(reform, data, na.action = na.pass, xlev = xlev)
  } else if (is.null(xlev)) {
    model.frame(reform, data)
  } else {
    model.frame(reform, data, xlev = xlev)
  }
  if (ncol(mf) > 0L && all(vapply(mf, function(x) is.factor(x) || is.character(x), logical(1)))) {
    labels <- do.call(paste, c(Map(function(v, x) paste0(v, as.character(x)), names(mf), mf), sep = ":"))
    labels[!complete.cases(mf)] <- NA_character_
    return(labels)
  }
  mx <- model.matrix(reform, mf)
  names_mx <- colnames(mx)
  split_rows <- split(mx, seq_len(NROW(mx)))
  names_mx[vapply(split_rows, function(y) which(as.logical(y)), numeric(1))]
}
