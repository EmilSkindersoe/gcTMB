#' Colours and theme of the gcTMB plots
#'
#' The plots of gcTMB (\code{\link{plot.gcTMB}}, \code{\link{viewcurves}} and the plot of
#' \code{\link{profile.gcTMB}}) share a palette and a theme, which these functions make available
#' for other graphs. Groups (factors) are coloured by the discrete palette \emph{Bloom}: lake, berry,
#' amber, moss, iris, rose, clay, sky, ash and navy, in that order; more than ten groups get colours
#' interpolated between these. Numeric covariates are coloured by the gradient \emph{Ember}, from sand
#' through rust and wine to aubergine. A single curve is drawn in lake. The theme is
#' \code{\link[ggplot2]{theme_bw}} with light beige facet strips.
#'
#' Other colours can be set for all gcTMB plots with the options \code{gcTMB.palette} (a vector of
#' colours for the groups, used in order) and \code{gcTMB.palette.numeric} (a vector of colours that
#' the gradient runs through, from the lowest value to the highest), e.g.
#' \code{options(gcTMB.palette = c("#1B9E77", "#D95F02", "#7570B3"))}; \code{NULL} restores the
#' defaults. As the graphs are ggplot2 graphs, the colours of a single graph can also be changed by
#' adding a scale, e.g. \code{p + ggplot2::scale_colour_manual(values = cols)} (with the same
#' \code{scale_fill_manual} for the confidence bands).
#'
#' @param n Integer. The number of colours.
#' @param type Character string. "discrete" (default) for the colours of groups, "numeric" for the
#'   gradient of numeric covariates.
#' @param discrete Logical. TRUE (default) for groups (factors), FALSE for a numeric variable.
#' @param ... Further arguments of \code{\link[ggplot2]{discrete_scale}} (e.g. \code{name},
#'   \code{drop}) or \code{\link[ggplot2]{scale_colour_gradientn}} (e.g. \code{name}, \code{limits}).
#' @param base_size Numeric. The base font size of the theme.
#'
#' @return \code{gcTMBpalette}: a character vector of colours. \code{scale_colour_gcTMB},
#'   \code{scale_fill_gcTMB}: a ggplot2 scale. \code{theme_gcTMB}: a ggplot2 theme.
#'
#' @examples
#' gcTMBpalette(4)
#' gcTMBpalette(5, type="numeric")
#' library(ggplot2)
#' ggplot(FabaHeights26, aes(DAS, Height, colour=Genotype)) +
#'   geom_point(alpha=0.4) +
#'   scale_colour_gcTMB() +
#'   facet_wrap(~ Soil) +
#'   theme_gcTMB()
#' @export
gcTMBpalette <- function(n, type=c("discrete", "numeric")){
  type <- match.arg(type)
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 0 || n != round(n)) stop("n must be a non-negative whole number.", call.=FALSE)
  if (n == 0) return(character(0))
  if (type == "numeric") return(grDevices::colorRampPalette(numericcolours())(n))
  cols <- discretecolours()
  if (n <= length(cols)) unname(cols[seq_len(n)]) else grDevices::colorRampPalette(cols)(n)
}

#' @rdname gcTMBpalette
#' @export
scale_colour_gcTMB <- function(..., discrete=TRUE){
  if (discrete) ggplot2::discrete_scale("colour", palette=function(n) gcTMBpalette(n), ...)
  else ggplot2::scale_colour_gradientn(colours=numericcolours(), ...)
}

#' @rdname gcTMBpalette
#' @export
scale_color_gcTMB <- scale_colour_gcTMB

#' @rdname gcTMBpalette
#' @export
scale_fill_gcTMB <- function(..., discrete=TRUE){
  if (discrete) ggplot2::discrete_scale("fill", palette=function(n) gcTMBpalette(n), ...)
  else ggplot2::scale_fill_gradientn(colours=numericcolours(), ...)
}

#' @rdname gcTMBpalette
#' @export
theme_gcTMB <- function(base_size=11){
  ggplot2::theme_bw(base_size=base_size) +
    ggplot2::theme(strip.background=ggplot2::element_rect(fill=gcTMBcol$strip, colour="grey20"))
}

# the colours of the groups: option gcTMB.palette, or Bloom
discretecolours <- function(){
  o <- gcTMBoption("gcTMB.palette")
  if (!is.null(o)) return(o)
  c(lake="#1F78B4", berry="#A3304D", amber="#F29E1F", moss="#4C9A5B", iris="#7B5EA7", rose="#E37C9B",
    clay="#B5653A", sky="#8CC8EC", ash="#7F8A8C", navy="#23395D")
}

# the colours the numeric gradient runs through: option gcTMB.palette.numeric, or Ember
numericcolours <- function(){
  o <- gcTMBoption("gcTMB.palette.numeric")
  if (!is.null(o)) return(o)
  c("#EBCB8B", "#D98C4A", "#B5523B", "#7E2F45", "#3F1E3A")
}

# fixed colours of the plots: a single curve (the first colour of the groups), the facet strips, and
# the highlights of the diagnostics (outliers, smoothers, QQ lines)
gcTMBcol <- list(strip="#F3EAD7", highlight="#D7263D")
singlecolour <- function() unname(discretecolours()[1])
