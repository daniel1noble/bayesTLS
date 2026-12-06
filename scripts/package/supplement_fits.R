# Helpers shared by scripts/package/check_cached_fits_stancode.R and
# scripts/package/check_case_study_outputs.R.
#
# supplement_cached_fits() finds every fit ms/supplement.qmd creates with
#   fit_4pl(..., file = file.path(models_dir, "<name>"))
# and returns, per fit, the cached brmsfit, the supplement's own model
# arguments (evaluated) and a data frame rebuilt from the fit's data with the
# metadata standardize_data() would attach (duration unit, response type and
# detection limit read from the supplement's standardize_data() call for that
# data object; censoring switched on when the fit's data carry a `censored`
# column; temp_mean = `tbar`, default 0 = the centred scale, because the
# paper's raw temperatures are not stored in the fit). supplement_workflow()
# turns one entry into a bayes_tls workflow with the cached fit attached.
#
# An argument that names another supplement object (`prior = zf_prior_sdweak`)
# is rebuilt from the supplement's own statements for that object, in document
# order and up to the fit_4pl() call: its assignment, any later change to it
# (`zf_prior_sdweak$prior[...] <- "exponential(1)"`), and the objects those
# statements name in turn. The call's data object is replaced by the fit's
# data throughout. An object that the supplement builds from a model fit is
# not rebuilt (that would fit the model); the entry is reported as UNRESOLVED.
#
# The functions call whichever bayesTLS is loaded (library() or
# devtools::load_all()) at the time they run, so the same code serves a
# baseline checkout and the working tree.

supplement_parse <- function(root) {
  lines  <- readLines(file.path(root, "ms", "supplement.qmd"), warn = FALSE)
  starts <- grep("^```\\{r", lines)
  ends   <- grep("^```\\s*$", lines)
  calls <- list(); assigns <- list(); statements <- list()
  # The object an assignment changes: `x` in `x <- v`, `x$a[i] <- v`,
  # `attr(x, "a") <- v` or `names(x) <- v`
  target <- function(lhs) {
    while (is.call(lhs) && length(lhs) >= 2) lhs <- lhs[[2]]
    if (is.name(lhs)) as.character(lhs) else NA_character_
  }
  for (s in starts) {
    e <- ends[ends > s][1]
    if (is.na(e)) next
    code <- paste(lines[(s + 1):(e - 1)], collapse = "\n")
    ex <- tryCatch(parse(text = code, keep.source = TRUE), error = function(e) NULL)
    if (is.null(ex)) next
    first_line <- vapply(attr(ex, "srcref"), function(r) as.integer(r[1]), integer(1))
    for (i in seq_along(ex)) {
      x <- ex[[i]]
      if (!is.call(x) || !(identical(x[[1]], as.name("<-")) || identical(x[[1]], as.name("="))))
        next
      if (is.name(x[[2]]))                      # top-level `sym <- expr`
        assigns[[as.character(x[[2]])]] <- x[[3]]
      sym <- target(x[[2]])                     # every statement that sets or changes `sym`
      if (!is.na(sym))
        statements[[sym]] <- c(statements[[sym]],
                               list(list(line = s + first_line[i], expr = x)))
    }
    pd <- utils::getParseData(ex)
    for (id in pd$id[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text == "fit_4pl"]) {
      call_id <- pd$parent[pd$id == pd$parent[pd$id == id]]
      calls[[length(calls) + 1]] <- list(
        line = s + pd$line1[pd$id == id],
        expr = str2lang(utils::getParseText(pd, call_id)))
    }
  }
  list(calls = calls, assigns = assigns, statements = statements)
}

# The data object a fit_4pl() call is built on. The argument is usually a bare
# object (`zf_std`) but can be an expression on one
# (`subset(zf_std, day %in% zf_both_days)`). Returns the name of the object the
# supplement builds with standardize_data(), failing that the first name in the
# expression that the supplement assigns at top level, and NA if there is none.
supplement_data_symbol <- function(expr, assigns) {
  if (is.name(expr)) return(as.character(expr))
  if (!is.call(expr)) return(NA_character_)
  syms <- intersect(all.names(expr, functions = FALSE, unique = TRUE), names(assigns))
  if (!length(syms)) return(NA_character_)
  from_sd <- vapply(syms, function(s) {
    rhs <- assigns[[s]]
    is.call(rhs) && "standardize_data" %in% all.names(rhs)
  }, logical(1))
  if (any(from_sd)) syms[from_sd][1] else syms[1]
}

supplement_cached_fits <- function(root,
                                   models_dir = file.path(root, "output", "models"),
                                   tbar = 0) {
  sp <- supplement_parse(root)
  not_model   <- c("chains", "iter", "warmup", "cores", "seed", "control",
                   "file", "file_refit", "refresh", "backend", "init", "silent",
                   "fit")
  to_stancode <- c("sample_prior", "threads", "normalize", "stanvars")
  sd_formals  <- formals(standardize_data)
  out <- list()
  for (cl in sp$calls) {
    a <- as.list(cl$expr)[-1]
    f <- a$file
    if (is.null(f) || !is.call(f) || !identical(f[[2]], as.name("models_dir"))) next
    name  <- f[[3]]
    path  <- file.path(models_dir, paste0(name, ".rds"))
    entry <- list(name = name, line = cl$line, status = "ok")
    if (!file.exists(path)) {
      entry$status <- "no cached file"
      out[[name]] <- entry
      next
    }
    fit <- readRDS(path)
    if (inherits(fit, "bayes_tls")) fit <- fit$fit
    nm  <- names(a)
    if (is.null(nm)) nm <- rep("", length(a))
    data_expr <- if ("data" %in% nm) a[["data"]] else a[[which(nm == "")[1]]]
    data_sym  <- supplement_data_symbol(data_expr, sp$assigns)
    # duration unit and response type from the supplement's standardize_data()
    sd_call <- if (is.na(data_sym)) NULL else sp$assigns[[data_sym]]
    unit <- sd_formals$duration_unit
    rtype <- "count"
    limit <- NULL
    if (!is.null(sd_call) && is.call(sd_call)) {
      m <- tryCatch(match.call(standardize_data, sd_call), error = function(e) NULL)
      if (!is.null(m$duration_unit)) unit <- eval(m$duration_unit)
      if (!is.null(m$proportion)) rtype <- "proportion"
      if (!is.null(m$detection_limit))
        limit <- tryCatch(eval(m$detection_limit), error = function(e) NULL)
    }
    d <- fit$data
    d$duration <- 10^d$logd           # model time units, as standardize_data()
    d$temp     <- d$temp_c + tbar     # tbar = 0: the centred scale
    # fit_4pl() puts a `censored` column in the model data only for a fit with a
    # detection limit, and then writes the response as `survival | cens(censored)`
    cens <- "censored" %in% names(d)
    attr(d, "tdt_meta") <- list(temp_mean = tbar, duration_unit = unit,
                                random_effects = NULL, response_type = rtype,
                                response_var = if (rtype == "proportion") "survival",
                                detection_limit = if (cens) limit,
                                censored = cens,
                                n_censored = if (cens)
                                  c(left = sum(d$censored == "left"),
                                    right = sum(d$censored == "right")))
    env <- new.env(parent = globalenv())
    assign("data", d, envir = env)
    # Evaluate an argument; only when that fails (an object defined elsewhere
    # in the supplement, e.g. `prior = priors_sex`) build the objects it names
    # from the supplement's own statements, with the call's data object
    # replaced by `data`, and try again. Formulas evaluate without lookups.
    fits_a_model <- c("fit_4pl", "fit_lognormal", "fit_weibull", "brm")
    building <- character()
    problems <- character()
    build <- function(s) {                 # one supplement object, in `env`
      st_all <- Filter(function(st) st$line < cl$line, sp$statements[[s]])
      if (exists(s, envir = env, inherits = FALSE) || !length(st_all) || s %in% building)
        return(invisible())
      building <<- c(building, s)
      for (st in st_all) {
        x <- st$expr
        if (any(fits_a_model %in% all.names(x)))
          stop("`", s, "` comes from a model fit (supplement line ", st$line, ")",
               call. = FALSE)
        if (!is.na(data_sym))
          x <- do.call(substitute,
                       list(x, stats::setNames(list(as.name("data")), data_sym)))
        resolve(x)
      }
    }
    resolve <- function(expr) {
      res <- tryCatch(eval(expr, env), error = function(e) e)
      if (!inherits(res, "error")) return(res)
      for (s in all.names(expr, functions = FALSE, unique = TRUE)) {
        ok <- tryCatch(build(s), error = function(e) e)
        if (inherits(ok, "error")) problems <<- c(problems, conditionMessage(ok))
      }
      res <- tryCatch(eval(expr, env), error = function(e) e)
      if (inherits(res, "error"))
        stop(paste(unique(c(conditionMessage(res), problems)), collapse = "; "),
             call. = FALSE)
      res
    }
    keep <- setdiff(nm[nzchar(nm)], c("data", not_model))
    args <- tryCatch(stats::setNames(lapply(keep, function(k) resolve(a[[k]])), keep),
                     error = function(e) e)
    if (inherits(args, "error")) {
      entry$status <- paste("UNRESOLVED:", conditionMessage(args))
      out[[name]] <- entry
      next
    }
    entry$fit       <- fit
    entry$data      <- d
    entry$args      <- args[setdiff(names(args), to_stancode)]
    entry$stan_args <- args[intersect(names(args), to_stancode)]
    out[[name]] <- entry
  }
  out
}

# A bayes_tls workflow for one entry: the loaded package's fit_4pl() spec for
# the supplement's call, with the cached brmsfit attached.
supplement_workflow <- function(entry) {
  wf <- do.call(fit_4pl, c(list(entry$data), entry$args, list(fit = FALSE)))
  wf$fit <- entry$fit
  wf
}
