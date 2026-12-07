#' check if the input data are in appropriate forms for all methods
#' @param formula           a two-sided formula giving the relationship between the response variable and covariates.
#'                          The response is a survival object as returned by the `survival::Surv(time, event)` function,
#'                          where event is a binary indicator for event (0 = no event, 1 = event has occurred). The type
#'                          of censoring is assumed to be right-censoring.
#' @param data.list         a list of `data.frame`s. The first element in the list is the current data, and the rest
#'                          are the historical data sets. For fitting piecewise exponential (PWE) models, all
#'                          historical data sets will be stacked into one historical data set.
#' @param breaks            a strictly increasing numeric vector specifying the boundaries of the piecewise intervals. It
#'                          must contain at least two values, starting at 0 and ending at or beyond the maximum observed
#'                          time. All boundaries must be finite except the last, which may be `Inf`.
#' @param strata.list       a list of vectors specifying the stratum ID for each observation in the corresponding data set
#'                          in `data.list`. The first element in the list corresponds to the current data, and the rest
#'                          correspond to the historical data sets. Each vector should have the same length as the number
#'                          of rows in the respective data set in `data.list`, with values representing stratum labels
#'                          as positive integers (e.g., 1, 2, 3, ...). Defaults to NULL.
#' @param is.stratified.pp  whether the method is the stratified power prior. Defaults to FALSE.
#'
#' @noRd
data.checks.pwe = function(
    formula, data.list, breaks, strata.list = NULL, is.stratified.pp = FALSE
) {
  if ( !inherits(formula, "formula") )
    stop('formula must be of type "formula"')
  if ( !formula.tools::is.two.sided(formula) )
    stop('formula must be two-sided')
  varnames = all.vars(formula)
  if ( !( is.list(data.list) ) )
    stop("data.list must be a list of data.frames")
  for( i in seq_len( length(data.list) ) ){
    if ( !( is.data.frame(data.list[[i]]) ) )
      stop("element ", i, " in data.list must be a data.frame")
    if ( any( is.na(data.list[[i]]) ) )
      stop("element ", i, " in data.list cannot contain missing values")
    if ( !( all( varnames %in% names(data.list[[i]]) ) ) )
      stop("formula contains terms not in element ", i, " in data.list")
  }

  if( !is.numeric(breaks) || length(dim(breaks)) > 1 ){
    stop('breaks must be a vector of numeric values')
  }
  if( length(breaks) < 2 ){
    stop("breaks must contain at least two boundaries")
  }
  if( anyNA(breaks) ){
    stop("breaks must not contain missing values")
  }
  if( any(!is.finite(breaks[-length(breaks)])) ){
    stop("Only the final break may be Inf")
  }
  if( any(diff(breaks) <= 0) ){
    stop("breaks must be strictly increasing")
  }
  if( breaks[1] != 0 ){
    stop("The first break must be 0")
  }

  ## check that the intervals cover all survival times
  last_break = breaks[length(breaks)]
  time.name  = varnames[1]

  for (i in seq_along(data.list)) {
    times = data.list[[i]][[time.name]]

    if( !is.numeric(times) || any(!is.finite(times)) || any(times < 0) )
      stop("Survival times in element ", i, " must be finite, nonnegative numeric values")

    if( any(times > last_break) )
      stop("The final break must be at least the maximum observed time ", "in element ", i)
  }

  if( is.stratified.pp ){
    if ( !( is.list(strata.list) ) )
      stop("strata.list must be a list of vectors giving the stratum ID for each observation")
    if ( length(strata.list) != length(data.list) )
      stop("strata.list and data.list must have equal lengths")
    for( i in seq_len( length(strata.list) ) ){
      if ( !( is.vector(strata.list[[i]]) ) )
        stop("element ", i, " in strata.list must be a vector")
      if ( any( is.na(strata.list[[i]]) ) )
        stop("element ", i, " in strata.list cannot contain missing values")
      if ( length(strata.list[[i]]) != nrow(data.list[[i]]) )
        stop("the length of element ", i, " in strata.list must be equal to the number of rows in element ", i, " in data.list")
    }
  }
}


#' transfer a scalar/vector/NULL into a vector of given length and (default) values
#' @param param         a scalar or a vector if param is not NULL
#' @param default.value default value for param. Defaults to 0.
#' @param len           length (number of elements) of param. Defaults to 1.
#' @noRd
to.vector = function(
    param, default.value = 0, len = 1
) {
  if ( is.null(param) ){
    param = rep(default.value, len)
  }else if ( length(param) == 1 ){
    param = rep(as.numeric(param), len)
  }else {
    param = as.numeric(param)
  }
  return(param)
}


#' change the variable names of the `draws_df` object obtained from the input `CmdStanMCMC` object and
#' reorder the variables so that the updated variable names appear at the top of the `draws_df` object.
#' @param fit      an object of class `CmdStanMCMC`.
#' @param oldnames a vector of `character` giving the parameter/variable names in fit to be changed.
#' @param newnames a vector of `character` giving the new parameter/variable names.
#' @noRd
rename.params = function(
    fit, oldnames, newnames
) {
  pars = fit$metadata()$model_params
  pars = c(
    intersect("lp__", pars),
    oldnames,
    setdiff(pars, c("lp__", oldnames))
  )
  d    = fit$draws(format = 'draws_df', variables = pars)
  posterior::variables(d)[posterior::variables(d) %in% oldnames] = newnames
  return(d)
}
