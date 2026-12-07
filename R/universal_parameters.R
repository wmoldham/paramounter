# universal_parameters.R

# The universal quantities measured by a Paramounter analysis, in canonical order.
PM_QUANTITIES <- c(
  "ppm", "ppm_step", "mz_diff", "noise", "width_seconds", "width_scans",
  "sn", "height", "mass_shift", "rt_shift", "scan_interval"
)

#' An empty set of universal-parameter distributions
#'
#' A named list with one empty numeric vector per quantity in `PM_QUANTITIES`,
#' the template the analysis fills in.
#'
#' @return A named list of empty numeric vectors.
#' @noRd
empty_distributions <- function() {
  stats::setNames(rep(list(numeric(0)), length(PM_QUANTITIES)), PM_QUANTITIES)
}

#' Universal LC-MS parameters measured from the data
#'
#' The result of a Paramounter analysis: the software-agnostic parameter
#' distributions measured across the input files, together with the settings and
#' the files they came from. Software-specific parameter sets (for xcms,
#' MS-DIAL, and MZmine) are produced from this object by the translation
#' functions, and `plot()` draws its distributions. Normally created by the
#' analysis rather than by hand.
#'
#' The `summary` property is computed on access from `distributions`, so it
#' always reflects them: one row per quantity giving the count and the minimum,
#' maximum, mean, and median. The translation layer reads whichever statistic a
#' given software parameter requires.
#'
#' @param distributions Named list holding one finite numeric vector per
#'   universal quantity. Must contain exactly `ppm` and `mz_diff` (relative mass
#'   tolerance in ppm and absolute in Da, each zone's 2 SD), `ppm_step` (each
#'   zone's largest step from its running mean m/z, in ppm, which outside
#'   `legacy` sets the `ppm` estimate; empty under `legacy`), `noise`,
#'   `width_seconds` and `width_scans` (peak width in seconds and in scans),
#'   `sn`, `height`, `mass_shift` (Da), `rt_shift` (seconds), and
#'   `scan_interval` (each file's mean MS1 scan interval in seconds, which
#'   outside `legacy` floors [to_xcms()]'s lower `peakwidth` bound; empty under
#'   `legacy`). A quantity with no measurements, such as the shifts when only
#'   one file was analysed, is an empty vector.
#' @param files Character vector of the files the parameters were measured from.
#' @param config The [pm_config] used for the analysis.
#'
#' @return A `universal_parameters` object. Its `summary` property is a data
#'   frame with columns `quantity`, `n`, `min`, `max`, `mean`, and `median`.
#'
#' @include pm_config.R
#'
#' @examples
#' # normally produced by the analysis; an empty instance shows the structure
#' universal_parameters()@summary
#'
#' @export
universal_parameters <- new_class(
  "universal_parameters",
  properties = list(
    distributions = new_property(
      class_any,
      # quoted for the same reason as `config` below, and additionally because
      # an evaluated list here is a *value* while the generated \usage holds a
      # `list(...)` *call*: they deparse identically but do not compare equal,
      # which R CMD check reports as a codoc mismatch it cannot render.
      default = quote(empty_distributions()),
      validator = function(value) {
        if (!is.list(value) || is.null(names(value))) {
          return("`distributions` must be a named list.")
        }
        if (!setequal(names(value), PM_QUANTITIES)) {
          return(sprintf(
            "`distributions` must have exactly these names: %s.",
            paste(PM_QUANTITIES, collapse = ", ")
          ))
        }
        for (nm in names(value)) {
          v <- value[[nm]]
          if (!is.numeric(v) || any(!is.finite(v))) {
            return(sprintf("`distributions$%s` must be a finite numeric vector.", nm))
          }
        }
        NULL
      }
    ),
    files = new_property(
      class_any,
      default = character(0),
      validator = function(value) {
        if (!is.character(value)) "`files` must be a character vector." else NULL
      }
    ),
    # quote() so the default is evaluated when an object is built rather than
    # when the class is defined. Constructing it here instead left roxygen
    # deparsing an already-built S7 object into `config = <object>`, which is
    # not valid R and so produced a malformed \usage section.
    config = new_property(pm_config, default = quote(pm_config())),
    summary = new_property(
      class_any,
      getter = function(self) {
        d <- self@distributions[PM_QUANTITIES]
        safe <- function(f) {
          vapply(d, function(v) if (length(v)) f(v) else NA_real_, numeric(1))
        }
        data.frame(
          quantity = PM_QUANTITIES,
          n = lengths(d),
          min = safe(min),
          max = safe(max),
          mean = safe(mean),
          median = safe(stats::median),
          row.names = NULL
        )
      }
    )
  )
)

method(print, universal_parameters) <- function(x, ...) {
  cat("<universal_parameters>\n")
  cat(sprintf(
    "  files: %d   config: <pm_config> legacy = %s\n",
    length(x@files),
    x@config@legacy
  ))
  cat("  parameters (from trimmed distributions):\n")
  s <- x@summary
  s[] <- lapply(s, function(col) if (is.numeric(col)) signif(col, 5) else col)
  print(s, row.names = FALSE)
  invisible(x)
}

#' Plot the universal-parameter distributions
#'
#' Draws a diagnostic panel of histograms, one per measured quantity, each marked
#' at the value its software parameter is drawn from:
#'
#' * the minimum, for the thresholds (`noise`, `width_scans`, `sn`, `height`);
#' * [pm_config]'s `tolerance_quantile` (`q95` by default), for the tolerances
#'   `ppm_step` and `mz_diff`, and its `width_quantile` (`q90`) for the upper
#'   bound of `width_seconds`, or their maximum under `legacy = TRUE`, where
#'   `ppm` stands in for `ppm_step`;
#' * the maximum after dropping the top `1 - trim`, for the instrument shifts
#'   (`mass_shift`, `rt_shift`), which sets [to_xcms()]'s anchor grouping
#'   (`q97` outside `legacy`, `max` under it, where the distribution arrives
#'   trimmed), and outside `legacy` also their `tolerance_quantile`, which sets
#'   the alignment tolerances of [to_msdial()] and [to_mzmine()].
#'
#' `ppm_step`, each zone's largest step from its running mean m/z, is what the
#' `ppm` estimate is drawn from outside `legacy`, so there it takes the panel of
#' `ppm`, the zones' 2 SD, which then sets only the ppm cutoff.
#'
#' Peak width in seconds sets both `peakwidth` bounds, so it is also marked at
#' its lower end: at `1 - tolerance_quantile` (`q5` by default), or its minimum
#' under `legacy = TRUE`. The MS1 scan interval is marked at its median, the
#' value [to_xcms()]'s floor on the lower bound is drawn from. Quantities with no measurements, such as the instrument
#' shifts when only one file was analysed, are omitted. The parameters
#' themselves are derived from the marked values, rounded (and padded, under
#' `legacy`); the exact per-software values come from [to_xcms()],
#' [to_msdial()], and [to_mzmine()].
#'
#' @param x A [universal_parameters] object.
#' @param y Ignored, and present only because the `plot` generic it specialises
#'   takes it. The panel is drawn entirely from `x`.
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#'
# No \usage block. roxygen2 renders an S7 method on an S4 generic as a bare
# `plot(x, y, ...)`, which R CMD check reads as documenting `plot` itself and
# wants an \alias{plot} for; the \S4method{} form it would accept cannot express
# the `paramounter::universal_parameters` signature, because the `::` breaks its
# \usage parser. The call is just `plot(params)`, shown in the examples.
#' @usage NULL
#'
#' @examples
#' \dontrun{
#' params <- paramounter(files)
#' plot(params)
#' }
#'
#' @export
method(plot, universal_parameters) <- function(x, y, ...) {
  marks <- plot_marks(x)
  if (length(marks) == 0L) {
    stop("No non-empty distributions to plot.", call. = FALSE)
  }
  labels <- c(
    ppm = "mass tolerance (ppm)",
    ppm_step = "step from running mean (ppm)",
    mz_diff = "mass tolerance (Da)",
    noise = "noise level",
    width_seconds = "peak width (s)",
    width_scans = "peak width (scans)",
    sn = "signal / noise",
    height = "peak height (log10)",
    mass_shift = "mass shift (Da)",
    rt_shift = "RT shift (s)",
    scan_interval = "MS1 scan interval (s)"
  )

  n <- length(marks)
  ncols <- if (n == 1L) 1L else if (n <= 4L) 2L else 3L
  nrows <- ceiling(n / ncols)
  op <- graphics::par(mfrow = c(nrows, ncols), mar = c(4, 4, 3, 1))
  on.exit(graphics::par(op))

  for (q in names(marks)) {
    scale <- if (q == "height") log10 else identity
    graphics::hist(
      scale(x@distributions[[q]]),
      main = labels[[q]],
      xlab = "",
      ylab = "count",
      col = "grey85",
      border = "white"
    )
    m <- marks[[q]]
    graphics::abline(v = scale(m), col = "firebrick", lty = 2, lwd = 2)
    graphics::mtext(
      sprintf("%s %.4g", names(m), m),
      side = 3,
      at = scale(m),
      # two marks can sit close together: end the lower label at its line and
      # start the upper one at its line
      adj = if (length(m) == 2L) c(1, 0) else 0.5,
      cex = 0.7,
      col = "firebrick"
    )
  }
  invisible(x)
}

#' Where `plot()` marks each distribution
#'
#' The value each point estimate is drawn from, as listed in the `plot()` method:
#' the minimum of a threshold, the maximum of an instrument shift (with, outside
#' `legacy`, its alignment tolerance), the median scan interval, and the upper
#' end of a tolerance as `point_estimates()` takes it, through the same
#' `tolerance_upper()`, with the lower peak-width bound through `width_lower()`.
#' Separate from the plot so the marks can be tested.
#'
#' @param x A [universal_parameters] object.
#'
#' @return A named list with one element per non-empty quantity, in
#'   `PM_QUANTITIES` order: a numeric vector of marks named by their labels
#'   (`"min"`, `"max"`, `"median"`, or `"q95"`, `"q5"` and `"q90"` for the
#'   default `tolerance_quantile` and `width_quantile`).
#' @noRd
plot_marks <- function(x) {
  d <- x@distributions
  present <- PM_QUANTITIES[lengths(d[PM_QUANTITIES]) > 0L]
  # outside legacy the ppm estimate is drawn from the step, not from 2 SD, so
  # the step takes the 2 SD panel
  if (!x@config@legacy && "ppm_step" %in% present) {
    present <- setdiff(present, "ppm")
  }
  label <- function(p) if (x@config@legacy) names(p) else sprintf("q%g", 100 * p)
  upper_label <- label(c(max = x@config@tolerance_quantile))
  lower_label <- label(c(min = 1 - x@config@tolerance_quantile))
  width_label <- label(c(max = x@config@width_quantile))
  marks <- lapply(present, function(q) {
    v <- d[[q]]
    upper <- function() stats::setNames(tolerance_upper(v, x@config), upper_label)
    switch(
      q,
      ppm = ,
      ppm_step = ,
      mz_diff = upper(),
      width_seconds = c(
        stats::setNames(width_lower(v, x@config), lower_label),
        stats::setNames(tolerance_upper(v, x@config, x@config@width_quantile), width_label)
      ),
      mass_shift = ,
      rt_shift = c(
        if (!x@config@legacy) upper(),
        stats::setNames(shift_anchor(v, x@config), label(c(max = x@config@trim)))
      ),
      scan_interval = c(median = stats::median(v)),
      c(min = min(v))
    )
  })
  stats::setNames(marks, present)
}
