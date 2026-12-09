# universal_parameters.R

# The universal quantities measured by a Paramounter analysis, in canonical order.
PM_QUANTITIES <- c(
  "ppm", "ppm_step", "mz_diff", "ppm_apex", "mz_apex", "mz_range", "noise", "width_seconds", "width_scans",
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

#' Distributions measured by paramounter()
#'
#' [paramounter()] returns a `universal_parameters` object. It holds one
#' distribution for each measured quantity, the files measured, and the
#' [pm_config] used. Pass it to [to_xcms()], [to_msdial()], [to_mzmine()],
#' [check_estimates()] or `plot()`.
#'
#' | quantity | description |
#' |---|---|
#' | `ppm`, `mz_diff` | twice the standard deviation of a zone's masses, in ppm and in Da |
#' | `ppm_step` | the largest step of a zone's masses from their running mean, in ppm |
#' | `ppm_apex`, `mz_apex` | the largest distance of a zone's masses from its apex mass, in ppm and in Da |
#' | `mz_range` | the full m/z span of a zone's masses, in Da |
#' | `noise` | the noise cutoff of each bin |
#' | `width_seconds` | the base width of a zone, in seconds |
#' | `width_scans` | the number of scans a zone's mass trace spans |
#' | `sn` | the signal-to-noise ratio of a zone |
#' | `height` | the apex intensity of a zone |
#' | `mass_shift`, `rt_shift` | the range of an ion's apex m/z, in Da, and of its apex retention time, in seconds, across files |
#' | `scan_interval` | the mean MS1 scan interval of each file, in seconds |
#'
#' A quantity that was not measured is an empty vector. `mass_shift` and
#' `rt_shift` need two or more files. The `summary` property gives the count,
#' minimum, maximum, mean and median of each distribution.
#'
#' @param distributions A named list with one numeric vector for each quantity in
#'   the table.
#' @param files Paths of the files measured.
#' @param config The [pm_config] used.
#'
#' @return A `universal_parameters` object.
#'
#' @include pm_config.R
#'
#' @examples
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
  cat(sprintf("  files: %d\n", length(x@files)))
  cat("  parameters (from trimmed distributions):\n")
  s <- x@summary
  s[] <- lapply(s, function(col) if (is.numeric(col)) signif(col, 5) else col)
  print(s, row.names = FALSE)
  invisible(x)
}

#' Plot the measured distributions
#'
#' `plot()` draws a histogram of each measured distribution. A dashed line marks
#' each value a setting is read from.
#'
#' | quantity | marked at |
#' |---|---|
#' | the thresholds `noise`, `width_scans`, `sn` and `height` | the minimum |
#' | the mass tolerances `ppm_step`, `ppm_apex`, `mz_apex` and `mz_range` | `tolerance_quantile` |
#' | `width_seconds` | `1 - tolerance_quantile` and `width_quantile` |
#' | `mass_shift`, `rt_shift` | `tolerance_quantile`, and the maximum after `trim` |
#' | `scan_interval` | the median |
#'
#' `ppm` and `mz_diff` are not drawn, because no software setting is read from
#' them.
#'
#' @param x A [universal_parameters] object.
#' @param y Unused. The `plot()` generic requires it.
#' @param ... Unused.
#'
#' @return `x`, invisibly.
#'
# No \usage block. roxygen2 renders this S7 method as a bare `plot(x, y, ...)`, which
# R CMD check reads as documenting `plot` itself. See CLAUDE.md.
#' @usage NULL
#'
#' @examples
#' \donttest{
#' files <- list.files(
#'   system.file("extdata", package = "paramounter"),
#'   pattern = "\\.mzXML$",
#'   full.names = TRUE
#' )
#' params <- paramounter(files[1:2])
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
    ppm_apex = "distance from apex (ppm)",
    mz_apex = "distance from apex (Da)",
    mz_range = "m/z range (Da)",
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
    text <- sprintf("%s %.4g", names(m), m)
    # two marks can sit close together: end the lower label at its line and
    # start the upper one at its line
    adj <- if (length(m) == 2L) c(1, 0) else 0.5
    graphics::mtext(
      text,
      side = 3,
      at = fit_labels(
        scale(m),
        adj,
        # mtext's cex is absolute, strwidth's is relative to par("cex")
        graphics::strwidth(text, cex = 0.7 / graphics::par("cex")),
        graphics::par("usr")[1:2]
      ),
      adj = adj,
      cex = 0.7,
      col = "firebrick"
    )
  }
  invisible(x)
}

#' Keep a panel's mark labels inside its plot region
#'
#' Shifts the labels together so that none is clipped at the edge of the plot.
#'
#' @param at Numeric. The marks' positions, in user coordinates.
#' @param adj Numeric. Each label's `adj`, as `mtext()` takes it.
#' @param width Numeric. Each label's width, in user coordinates.
#' @param lim Numeric of length 2. The plot region's x limits.
#' @return `at`, shifted.
#' @noRd
fit_labels <- function(at, adj, width, lim) {
  left <- at - adj * width
  right <- left + width
  at + max(0, lim[1] - min(left)) - max(0, max(right) - lim[2])
}

#' Where `plot()` marks each distribution
#'
#' Returns the values that the `plot()` method marks. It uses the same helpers
#' as `point_estimates()`, so each mark is the value a setting is read from. It
#' is separate from the plot so that the marks can be tested.
#'
#' @param x A [universal_parameters] object.
#'
#' @return A named list with one element per non-empty quantity, in
#'   `PM_QUANTITIES` order. Each element is a numeric vector of marks named by
#'   their labels, such as `"min"`, `"median"` or `"q95"`.
#' @noRd
plot_marks <- function(x) {
  d <- x@distributions
  present <- PM_QUANTITIES[lengths(d[PM_QUANTITIES]) > 0L]
  # the ppm estimate is drawn from the step, not from 2 SD, so the step takes
  # the 2 SD panel
  if ("ppm_step" %in% present) {
    present <- setdiff(present, "ppm")
  }
  # no setting reads the 2 SD in Da either, so the apex distance takes its panel
  if ("mz_apex" %in% present) {
    present <- setdiff(present, "mz_diff")
  }
  label <- function(p) sprintf("q%g", 100 * p)
  upper_label <- label(x@config@tolerance_quantile)
  lower_label <- label(1 - x@config@tolerance_quantile)
  width_label <- label(x@config@width_quantile)
  marks <- lapply(present, function(q) {
    v <- d[[q]]
    upper <- function() stats::setNames(tolerance_upper(v, x@config), upper_label)
    switch(
      q,
      ppm = ,
      ppm_step = ,
      mz_diff = ,
      ppm_apex = ,
      mz_apex = ,
      mz_range = upper(),
      width_seconds = c(
        stats::setNames(width_lower(v, x@config), lower_label),
        stats::setNames(tolerance_upper(v, x@config, x@config@width_quantile), width_label)
      ),
      mass_shift = ,
      rt_shift = c(
        upper(),
        stats::setNames(shift_anchor(v, x@config), label(x@config@trim))
      ),
      scan_interval = c(median = stats::median(v)),
      c(min = min(v))
    )
  })
  stats::setNames(marks, present)
}
