#' Political violence, 1976--1996 (Besley and Persson 2009)
#'
#' Country-year data on political violence used by Bagozzi, Hill, Moore and
#' Mukherjee (2015) to introduce the zero-inflated ordered probit in conflict
#' research. The outcome is ordered -- no violence, repression, civil war --
#' and its bottom category mixes countries that are structurally at peace with
#' countries that are at risk but happened not to experience violence that
#' year: a zero-inflated ordered outcome. Rows are the complete cases of the
#' published specification.
#'
#' @section Provenance and terms:
#' Taken from the public replication archive of the cited article and
#' redistributed here, with the variables renamed and recoded as documented in
#' `data-raw/make_data.R`, so that the published results can be reproduced;
#' the archive states the original terms of use.
#' @format A data frame with 1984 rows and 8 variables:
#' \describe{
#'   \item{country}{Country name.}
#'   \item{year}{Year.}
#'   \item{violence}{Ordered factor: `none` < `repression` < `civil war`.}
#'   \item{loggdppc}{Log real GDP per capita.}
#'   \item{parliament}{1 if a parliamentary democracy.}
#'   \item{disaster}{Number of natural disasters in the year.}
#'   \item{major_oil}{1 if a major oil exporter.}
#'   \item{major_primary}{1 if a major primary-commodity exporter.}
#' }
#' @source Besley, T. and Persson, T. (2009). Repression or civil war?
#'   \emph{American Economic Review: Papers and Proceedings}, 99, 292-297
#'   (replication data); as analyzed in Bagozzi, B.E., Hill, D.W., Moore,
#'   W.H. and Mukherjee, B. (2015). Modeling two types of peace: The
#'   zero-inflated ordered probit (ZiOP) model in conflict research.
#'   \emph{Journal of Conflict Resolution}, 59, 728-752.
#' @docType data
#' @name bp
#' @usage data(bp)
#' @keywords datasets
#' @seealso [iop()]; `vignette("iop")` and `vignette("quantities")` analyze
#'   these data.
#' @family datasets
#' @examples
#' data(bp)
#' table(bp$violence)
#' m <- iop(violence ~ loggdppc + parliament + disaster + major_oil + major_primary |
#'            loggdppc + parliament + disaster + major_oil + major_primary,
#'          data = bp, inflate = "bottom")
#' summary(m)
NULL

#' Escape-flexibility provisions in preferential trade agreements
#'
#' Agreement-level data from Baccini, Dur and Elsig (2015) on the number of
#' flexibility provisions (safeguards, suspension of tariff cuts, anti-dumping
#' and countervailing duties) in 559 preferential trade agreements, 1945--2009.
#' The top category (all four provisions) holds 46 percent of agreements and
#' mixes step-by-step insurance-seeking members with members adopting maximum
#' flexibility at once for protectionist reasons: the top-inflated ordered
#' outcome analyzed by Bagozzi, Joo and Mukherjee (2024, Table 1). Rows are
#' the complete cases of that specification.
#'
#' @section Provenance and terms:
#' Taken from the public replication archive of the cited article and
#' redistributed here, with the variables renamed and recoded as documented in
#' `data-raw/make_data.R`, so that the published results can be reproduced;
#' the archive states the original terms of use.
#' @format A data frame with 559 rows and 11 variables:
#' \describe{
#'   \item{agreement}{Agreement name.}
#'   \item{year}{Year of signature.}
#'   \item{flexibility}{Number of escape-flexibility provisions, 0--4 (the
#'     ordered outcome).}
#'   \item{depth}{Depth of trade-liberalization commitments (index).}
#'   \item{gdp}{Log GDP of the member states.}
#'   \item{gdppc}{Log GDP per capita.}
#'   \item{trade}{Log imports plus exports.}
#'   \item{democracy}{1 if the least democratic member has a Polity IV score
#'     above 5.}
#'   \item{gattwto}{1 if all members are GATT/WTO members.}
#'   \item{members}{Number of member states.}
#'   \item{democratization}{1 if at least one member democratized over the
#'     previous ten years.}
#' }
#' @source Baccini, L., Dur, A. and Elsig, M. (2015). The politics of trade
#'   agreement design: Revisiting the depth-flexibility nexus.
#'   \emph{International Studies Quarterly}, 59, 765-775 (replication data);
#'   as analyzed in Bagozzi, B.E., Joo, M.M. and Mukherjee, B. (2024).
#'   Top-category inflation in ordered international relations outcomes.
#'   \emph{Foreign Policy Analysis}, 20, orae006 (replication archive, Harvard
#'   Dataverse).
#' @docType data
#' @name pta
#' @usage data(pta)
#' @keywords datasets
#' @seealso [iop()]; `vignette("iop")` and `vignette("model")` analyze these
#'   data.
#' @family datasets
#' @examples
#' data(pta)
#' table(pta$flexibility)
#' m <- iop(flexibility ~ depth * democracy + gdp + gdppc + trade + gattwto + members +
#'            democratization | gdp + gdppc + democracy + democratization,
#'          data = pta, inflate = "top")
#' summary(m)
NULL

#' State repression of nonviolent campaigns
#'
#' Campaign-year data from Girod, Stewart and Walters (2018) on the intensity
#' of state repression against nonviolent anti-government campaigns
#' (0 = none to 3 = extreme). The top category holds 77 percent of
#' observations and mixes targeted repression of campaign activity with
#' indiscriminate repression of non-campaign actors: the top-inflated ordered
#' outcome analyzed in the appendix of Bagozzi, Joo and Mukherjee (2024).
#' Rows are campaign-years with nonviolent campaign activity and complete
#' cases of that specification.
#'
#' @section Provenance and terms:
#' Taken from the public replication archive of the cited article and
#' redistributed here, with the variables renamed and recoded as documented in
#' `data-raw/make_data.R`, so that the published results can be reproduced;
#' the archive states the original terms of use.
#' @format A data frame with 367 rows and 8 variables:
#' \describe{
#'   \item{campaign}{Campaign name.}
#'   \item{country}{Country.}
#'   \item{year}{Year.}
#'   \item{repression}{Repression intensity, 0--3 (the ordered outcome).}
#'   \item{negxpol}{Authoritarianism (negative Polity score).}
#'   \item{oilrent}{Lagged log oil rents per capita.}
#'   \item{dom_media}{Domestic media salience of the campaign.}
#'   \item{civil_war}{1 if an internal armed conflict is ongoing.}
#' }
#' @source Girod, D.M., Stewart, M.A. and Walters, M.R. (2018). Mass protests
#'   and the resource curse: The politics of demobilization in rentier
#'   autocracies. \emph{Conflict Management and Peace Science}, 35, 503-522
#'   (replication data); as analyzed in Bagozzi, B.E., Joo, M.M. and
#'   Mukherjee, B. (2024), \emph{Foreign Policy Analysis}, 20, orae006,
#'   appendix Table A.5.
#' @docType data
#' @name repression
#' @usage data(repression)
#' @keywords datasets
#' @seealso [iop()]; `vignette("iop")` analyzes these data.
#' @family datasets
#' @examples
#' data(repression)
#' table(repression$repression)
#' m <- iop(repression ~ negxpol * oilrent | dom_media + civil_war,
#'          data = repression, inflate = "top")
#' summary(m)
NULL
