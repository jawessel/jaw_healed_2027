# utils

# Concatenation operator
"%&%" <- function(x, y) paste0(x, y)

# find script dir when run with Rscript or sourced
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", args[file_arg]))))
  }
  if (!is.null(sys.frames()[[1]]$ofile)) {
    return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  }
  return(getwd())
}

# parser for key=value CLI args
parse_key_value_args <- function(args) {
  opts <- list()
  for (a in args) {
    if (grepl("=", a)) {
      kv <- strsplit(a, "=")[[1]]
      opts[[kv[1]]] <- kv[2]
    }
  }
  opts
}
