# Condition helpers (internal) ---------------------------------------------
#
# The package keeps three situations apart:
#   * invalid input          -> abort_input(): classed error whose message says
#                               what is wrong, where (argument, column, rows)
#                               and how to fix it.
#   * estimate not available -> not an error: the result holds NA plus a
#                               `status`/`reason` column.
#   * programming error      -> abort_internal(): a bug in this package. Never
#                               turned into NA.
#
# Base R only. errorCondition() and warningCondition() need R >= 3.6.0.

# Signal an input error. `call` defaults to the call of the function that
# called abort_input(), so the user sees their own call in the message.
# Extra named arguments in `...` are stored in the condition object
# (e.g. column = "abundance", rows = c(3L, 8L)) for programmatic handling.
abort_input <- function(message, ..., class = character(), call = sys.call(-1)) {
  stop(errorCondition(
    message,
    ...,
    class = c(class, "must_error_input", "must_error"),
    call = call
  ))
}

# Call of an S3 method as the user wrote it, with the name of the generic
# instead of that of the method, for error messages.
generic_call <- function(generic, call = sys.call(-1)) {
  call[[1L]] <- as.name(generic)
  call
}

# Signal a bug: an internal invariant does not hold.
abort_internal <- function(message, call = sys.call(-1)) {
  stop(errorCondition(
    paste0(
      "Internal error: ", message,
      "\nThis is a bug in must, not a problem with your data. ",
      "Please report it with a minimal reproducible example."
    ),
    class = c("must_error_internal", "must_error"),
    call = call
  ))
}

# Optional dependencies (Suggests) ------------------------------------------

# Thin wrapper so that tests can simulate a missing package with
# testthat::local_mocked_bindings(is_installed = function(pkg, ...) FALSE)
# (needs testthat >= 3.1.7). With `version`, an older installed version
# counts as missing.
is_installed <- function(pkg, version = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    return(FALSE)
  }
  is.null(version) || utils::packageVersion(pkg) >= version
}

# Stop with an informative message when an optional package is missing or,
# with `version`, older than that version (one minimum for all of `pkg`).
# `purpose` completes the sentence "Package 'x' is required to ...".
check_installed <- function(pkg, purpose, version = NULL, call = sys.call(-1)) {
  ok <- vapply(pkg, function(p) {
    if (is.null(version)) is_installed(p) else is_installed(p, version)
  }, logical(1))
  missing <- pkg[!ok]
  if (length(missing) == 0L) {
    return(invisible(TRUE))
  }
  # Installed versions older than the one required, for the message
  older <- vapply(missing, function(p) {
    v <- tryCatch(utils::packageVersion(p), error = function(e) NULL)
    if (is.null(version) || is.null(v) || v >= version) NA_character_ else as.character(v)
  }, character(1))
  installed <- if (all(is.na(older))) {
    ""
  } else if (length(missing) == 1L) {
    sprintf("; version %s is installed", older)
  } else {
    paste0("; installed: ", paste0(quote_items(missing[!is.na(older)]), " ",
                                   older[!is.na(older)], collapse = ", "))
  }
  stop(errorCondition(
    sprintf(
      "%s %s %s required to %s%s. %s %s with install.packages(%s).",
      if (length(missing) == 1L) "Package" else "Packages",
      paste0(quote_items(missing), if (is.null(version)) "" else paste0(" (>= ", version, ")"),
             collapse = " and "),
      if (length(missing) == 1L) "is" else "are",
      purpose,
      installed,
      if (all(!is.na(older))) "Update" else "Install",
      if (length(missing) == 1L) "it" else "them",
      if (length(missing) == 1L) {
        paste0("\"", missing, "\"")
      } else {
        paste0("c(", paste0("\"", missing, "\"", collapse = ", "), ")")
      }
    ),
    package = missing,
    class = c("must_error_missing_package", "must_error"),
    call = call
  ))
}

# Message formatting ----------------------------------------------------------

# "a, b, c, d, e and 2 more"
format_items <- function(x, max = 5L) {
  x <- as.character(x)
  n <- length(x)
  if (n == 0L) {
    return("")
  }
  shown <- x[seq_len(min(n, max))]
  out <- paste(shown, collapse = ", ")
  if (n > max) {
    out <- paste0(out, " and ", n - max, " more")
  }
  out
}

# "row 3" / "rows 3, 8, 12 and 4 more"
format_rows <- function(rows, max = 5L) {
  paste0(if (length(rows) == 1L) "row " else "rows ", format_items(rows, max))
}

quote_items <- function(x) {
  paste0("'", x, "'")
}

# Text used in messages to name an argument from its expression.
arg_name <- function(expr) {
  paste(deparse(expr, width.cutoff = 500L), collapse = " ")
}

# Short description of an unexpected value, for messages.
describe_value <- function(x) {
  if (is.null(x)) {
    return("NULL")
  }
  if (is.character(x) && length(x) == 1L && !is.na(x)) {
    return(quote_items(x))
  }
  if (length(x) == 1L && (is.numeric(x) || is.logical(x))) {
    return(format(x))
  }
  sprintf("an object of class '%s' and length %d", class(x)[1L], length(x))
}
