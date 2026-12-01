# Source this file from a checkout; installation is optional.
local({
  target <- parent.env(environment())
  paths <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1L]
  }, character(1))
  paths <- paths[nzchar(paths)]
  if (!length(paths)) stop('Load with source("/path/to/MRcMLinf/load.R").')
  root <- dirname(normalizePath(tail(paths, 1L), mustWork = TRUE))
  implementation <- new.env(parent = target)
  for (file in sort(list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE)))
    sys.source(file, envir = implementation)
  exports <- c("mr_cMLinf", "mr_cMLinf_reselect", "mr_cMLinf_summary",
    "mr_cMLinf_se", "simulate_mr_data", "select_mr_data", "subset_mr_ld")
  for (name in exports) assign(name, get(name, implementation, inherits = FALSE), envir = target)
  invisible(NULL)
})
