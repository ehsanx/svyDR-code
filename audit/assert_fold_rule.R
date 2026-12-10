assert_fold_rule <- function(fit, rule = c("S", "W"), V, strata = NULL, psu = NULL) {
  rule <- match.arg(rule)
  need <- function(ok, msg) if (!isTRUE(ok)) stop("fold rule (", rule, ") not realized: ", msg, call. = FALSE)
  ft <- fit$folds
  need(is.data.frame(ft) && all(c("stratum", "psu", "fold") %in% names(ft)), "the fit carries no fold table")
  key <- paste(ft$stratum, ft$psu, sep = "\r")
  need(!anyDuplicated(key), "a PSU appears twice in the fold table")
  if (!is.null(strata)) {
    need(!is.null(psu) && length(psu) == length(strata), "`strata` and `psu` must be given together, one value per row")
    des <- unique(paste(strata, psu, sep = "\r"))
    need(setequal(des, key), sprintf("the fold table holds %d PSUs and the design %d, or they are not the same PSUs", length(key), length(des)))
  }
  per <- split(as.integer(ft$fold), as.character(ft$stratum))
  need(all(lengths(per) == 2L), sprintf("%d stratum/strata hold other than two PSUs", sum(lengths(per) != 2L)))
  need(identical(sort(unique(as.integer(ft$fold))), seq_len(V)), sprintf("the folds are not 1 to %d", V))
  differ <- vapply(per, function(f) f[1L] != f[2L], logical(1))
  if (rule == "S") {
    need(V == 2L, "rule (S) has two folds")
    need(all(differ), sprintf("in %d stratum/strata both PSUs are in one fold", sum(!differ)))
  } else {
    need(!any(differ), sprintf("in %d stratum/strata the two PSUs are in different folds", sum(differ)))
    per_fold <- table(vapply(per, `[`, integer(1), 1L))
    need(length(unique(as.integer(per_fold))) == 1L, "the folds hold unequal numbers of strata")
  }

  cd <- fit$cf_diagnostics
  need(isTRUE(fit$strict_folds), "the fit was not made with strict_folds = TRUE")
  need(identical(as.integer(cd$folds_requested), as.integer(V)) && identical(as.integer(cd$folds_used), as.integer(V)),
       "the package reports another number of folds requested or used")
  need(identical(fit$scope$rule, rule), sprintf("the package reports rule %s", format(fit$scope$rule)))
  need(isTRUE(fit$scope$covered), paste("the package reports a computation outside the stated configuration:", paste(fit$scope$why_not, collapse = "; ")))
  invisible(TRUE)
}
