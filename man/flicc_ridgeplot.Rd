% Generated manually (roxygen2 style)
\name{flicc_ridgeplot}
\alias{flicc_ridgeplot}
\title{Plot length frequencies as ridges along the time axis}
\usage{
flicc_ridgeplot(lfd, lhpar = NULL, cohorts = !is.null(lhpar), ref = TRUE,
  scale = 0.9, iter = 1, colours = NULL, ncol = 1)
}
\arguments{
\item{lfd}{An \code{FLQuant} or named \code{FLQuants} (one per gear) of length
frequencies, as used by \code{\link{fiticc}}. Units (sexes) and seasons are summed.}

\item{lhpar}{Optional \code{FLPar} with \code{linf} and \code{k} (and optionally
\code{t0}, default 0, and \code{L50}) for cohort and reference lines.}

\item{cohorts}{Logical. Draw von Bertalanffy cohort lines (needs \code{lhpar}).
Default \code{TRUE} when \code{lhpar} is given.}

\item{ref}{Logical. Draw L50 (dotted) and Linf (dashed) when they are in
\code{lhpar}. Default \code{TRUE}.}

\item{scale}{Ridge height as a fraction of the space to the next year
(default 0.9; values above 1 make ridges overlap).}

\item{iter}{Iteration to plot (default 1).}

\item{colours}{Optional fill colours, one per gear (recycled).}

\item{ncol}{Number of panel columns (default 1, gears stacked).}
}
\value{
A \code{ggplot} object.
}
\description{
Draws each year's length distribution as a ridge on a continuous time axis,
one panel per gear, so that modes (strong year classes) can be followed from
year to year. Optional von Bertalanffy cohort lines (up to 95\% of Linf) show where a year class
is expected to be; optional reference lines mark L50 and Linf.

Adapted from FLRef's \code{plot_lfd_ridgeline()} and the \code{type = "ridge"}
option of FLOSS's \code{plot_lfd()}, for FLicc length data (an \code{FLQuant} or
\code{FLQuants} by gear, with length classes given by their lower bounds).
}
\details{
Each year's distribution is scaled to its own maximum, so ridges show the
shape of the composition, not the sample size (see \code{\link{plot_lfdn}} for
that). Lengths are plotted at the midpoints of the classes. Cohort lines start
at age 0 in each calendar year; with an annual time step a ridge drawn at year
\code{y} covers \code{y} to \code{y + scale}.
}
\examples{
\dontrun{
data(alfonsino)
flicc_ridgeplot(lfd_alfonsino)
flicc_ridgeplot(lfd_alfonsino, lhpar = attr(stklen_alfonsino, "lhpar"))
}
}
\seealso{
\code{\link{plot_lfd}}, \code{\link{plot_lfdn}}, \code{\link{plot_growth_lfd}}
}
