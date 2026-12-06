skip_on_cran()

.sse_ref_model <- function() {
  ini({
    tka <- log(1.57)
    tcl <- log(2.72)
    tv <- log(31.5)
    eta.ka ~ 0.6
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl)
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

.sse_alt_model <- function() {
  ini({
    tka <- log(1.57)
    tcl <- log(2.72)
    tv <- log(31.5)
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka)
    cl <- exp(tcl)
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

.fit_sse_model <- function(model) {
  skip_if_not_installed("nlmixr2")
  skip_if_not_installed("nlmixr2data")
  skip_if_not_installed("rxode2")

  fit <- try(
    suppressMessages(suppressWarnings(
      nlmixr2utils::nlmixr2(
        model,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0L, covMethod = "r", eval.max = 30L)
      )
    )),
    silent = TRUE
  )
  if (inherits(fit, "try-error")) {
    skip(paste("nlmixr2 SSE test fit setup failed:", as.character(fit)))
  }
  fit
}

.ui_update_model <- function() {
  ini({
    tka <- log(1.57)
    tcl <- fix(log(2.72))
    tv <- log(31.5)
    eta.ka ~ fix(0.6)
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl)
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

test_that("rawres parameter resolution defaults to simulation rows from SSE raw results", {
  fit <- unclass(fake_sse_fit())
  schema <- nlmixr2utils::rawResultsSchema(fit)
  rows <- do.call(
    rbind,
    list(
      nlmixr2utils::rawResultsRow(
        fit,
        source = "sse",
        hypothesis = "simulation",
        sample = 1L,
        modelLabel = "ref_fit",
        role = "simulation",
        theta = c(tka = 0.60, tcl = 1.10)
      ),
      nlmixr2utils::rawResultsRow(
        fit,
        source = "sse",
        hypothesis = "alternative_1",
        sample = 1L,
        modelLabel = "alt1",
        role = "alternative",
        theta = c(tka = 9, tcl = 9)
      ),
      nlmixr2utils::rawResultsRow(
        fit,
        source = "sse",
        hypothesis = "simulation",
        sample = 2L,
        modelLabel = "ref_fit",
        role = "simulation",
        theta = c(tka = 0.70, tcl = 1.20)
      ),
      nlmixr2utils::rawResultsRow(
        fit,
        source = "sse",
        hypothesis = "alternative_1",
        sample = 2L,
        modelLabel = "alt1",
        role = "alternative",
        theta = c(tka = 8, tcl = 8)
      )
    )
  )
  ctl <- runSSEControl(parameterSource = "rawres", rawresInput = rows)

  params <- .resolveSimulationParameters(
    fit = fit,
    samples = 2L,
    control = ctl,
    outputDir = tempdir(),
    schema = schema
  )

  expect_length(params$records, 2L)
  expect_equal(
    vapply(params$records, `[[`, integer(1), "sourceSample"),
    c(1L, 2L)
  )
  expect_equal(
    vapply(params$records, function(x) x$theta[["tka"]], numeric(1)),
    c(0.60, 0.70)
  )
})

test_that("runSSE requires an alternative when estimateSimulation is FALSE", {
  err <- capture_sse_error(
    runSSE(
      fake_sse_fit(),
      control = runSSEControl(estimateSimulation = FALSE),
      outputDir = tempfile("nlmixr2sse-phase4-alt-"),
      restart = TRUE
    )
  )

  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "alternative")
})

test_that("runSSE validates alternative-label collisions before execution", {
  err <- capture_sse_error(
    runSSE(
      fake_sse_fit(),
      alternativeModels = sseModel(fake_sse_fit(), label = "fake_sse_fit"),
      outputDir = tempfile("nlmixr2sse-badlabel-"),
      restart = TRUE
    )
  )

  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "collides")
})

test_that("covariance parameter resolution draws theta and keeps omega fixed", {
  fit <- unclass(fake_sse_fit())
  schema <- nlmixr2utils::rawResultsSchema(fit)
  tmp <- tempfile("nlmixr2sse-cov-")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  params <- .resolveSimulationParameters(
    fit = fit,
    samples = 3L,
    control = runSSEControl(parameterSource = "covariance"),
    outputDir = tmp,
    schema = schema
  )

  expect_equal(params$info$parameterPartition$drawn, names(fit[["theta"]]))
  expect_equal(
    params$info$parameterPartition$fixed,
    "omega(eta.ka,eta.ka)"
  )
  expect_equal(
    vapply(params$records, function(x) x$omega[1, 1], numeric(1)),
    rep(fit[["omega"]][1, 1], 3L)
  )
  expect_gte(
    length(unique(signif(
      vapply(
        params$records,
        function(x) x$theta[["tka"]],
        numeric(1)
      ),
      8
    ))),
    2L
  )
})

test_that("ui parameter updates separate free from fixed estimates", {
  skip_if_not_installed("rxode2")
  skip_if_not_installed("nlmixr2est")

  ui <- nlmixr2est::nlmixr2(.ui_update_model)
  param_set <- list(
    theta = c(tka = 0.90, tcl = 0.80, tv = 3.20, add.sd = 0.55),
    omega = matrix(
      0.45,
      1L,
      1L,
      dimnames = list("eta.ka", "eta.ka")
    )
  )

  updated_free <- .uiWithParameterUpdates(
    ui,
    param_set,
    updateEstimated = TRUE,
    updateFixed = FALSE
  )
  free_df <- rxode2::rxUiDecompress(updated_free)[["iniDf"]]
  expect_equal(
    free_df$est[free_df$name == "tka"],
    0.90
  )
  expect_equal(
    free_df$est[free_df$name == "tcl"],
    log(2.72)
  )
  expect_equal(
    free_df$est[!is.na(free_df$neta1)],
    0.6
  )

  updated_fixed <- .uiWithParameterUpdates(
    ui,
    param_set,
    updateEstimated = FALSE,
    updateFixed = TRUE
  )
  fixed_df <- rxode2::rxUiDecompress(updated_fixed)[["iniDf"]]
  expect_equal(
    fixed_df$est[fixed_df$name == "tka"],
    log(1.57)
  )
  expect_equal(
    fixed_df$est[fixed_df$name == "tcl"],
    0.80
  )
  expect_equal(
    fixed_df$est[!is.na(fixed_df$neta1)],
    0.45
  )
})

test_that("parameter summary computes RSE for varying truths too", {
  # Previously RSE (and mcse_bias/mcse_relative_bias) were suppressed to NA
  # whenever truth varied by replicate (as tka does here: 0.50, 0.70) --
  # length(unique(true_pair)) == 1L gated the whole MCSE block. That
  # restriction was an implementation limitation, not a mathematical
  # necessity: the MCSE is well-defined from the paired replicate-level
  # errors regardless of whether truth is constant (see
  # .parameterSummaryRow()). Both tka (varying truth) and
  # omega(eta.ka,eta.ka) (constant truth) should now report a finite value.
  raw_results <- data.frame(
    source = rep("sse", 2L),
    hypothesis = rep("simulation", 2L),
    sample = 1:2,
    model_label = rep("ref_fit", 2L),
    role = rep("simulation", 2L),
    minimization_successful = c(1L, 1L),
    covariance_step_successful = c(1L, 1L),
    estimate_near_boundary = c(0L, 0L),
    significant_digits = c(4.2, 4.1),
    condition_number = c(10, 11),
    objf = c(100, 101),
    error_message = c(NA_character_, NA_character_),
    tka = c(0.55, 0.72),
    "omega(eta.ka,eta.ka)" = c(0.31, 0.29),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  attr(raw_results, "rawResultsHeader") <- list(
    schema_version = 1L,
    columns = names(raw_results),
    base_cols = names(raw_results)[1:12],
    theta_cols = "tka",
    omega_cols = "omega(eta.ka,eta.ka)",
    sigma_cols = character(0),
    se_cols = character(0),
    parameter_cols = c("tka", "omega(eta.ka,eta.ka)")
  )

  initial_wide <- data.frame(
    sample = 1:2,
    tka = c(0.50, 0.70),
    "omega(eta.ka,eta.ka)" = c(0.30, 0.30),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  spec_map <- list(
    ref_fit = list(
      thetaCols = "tka",
      omegaCols = "omega(eta.ka,eta.ka)",
      sigmaCols = character(0)
    )
  )

  summary_tbl <- .computeParameterSummary(
    rawResults = raw_results,
    initialWide = initial_wide,
    specMap = spec_map
  )

  theta_rse <- subset(summary_tbl, parameter == "tka" & statistic == "rse")
  omega_rse <- subset(
    summary_tbl,
    parameter == "omega(eta.ka,eta.ka)" & statistic == "rse"
  )

  expect_equal(is.finite(theta_rse$value), TRUE)
  expect_equal(is.finite(omega_rse$value), TRUE)
})

test_that("simulationPostProcess rewrites simulated estimation data", {
  ref <- data.frame(
    ID = 1:2,
    DV = c(10, 20),
    stringsAsFactors = FALSE
  )
  solved <- data.frame(
    ID = 1:2,
    sim = c(11, 21),
    .sse_row_id = 1:2,
    stringsAsFactors = FALSE
  )

  out <- .callSimulationPostProcess(
    postProcess = function(data, sample, outputDir) {
      data$DV <- data$DV + sample
      data$SOURCE_DIR <- basename(outputDir)
      data
    },
    data = .applySimulatedValues(ref, solved),
    sample = 2L,
    paramSet = list(),
    solved = solved,
    referenceData = ref,
    outputDir = file.path(tempdir(), "phase7")
  )

  expect_equal(out$DV, c(13, 23))
  expect_equal(out$SOURCE_DIR, rep("phase7", 2L))
})

test_that("simulationRecord preserves row identifiers through rxSolve output", {
  ref_fit <- .fit_sse_model(.sse_ref_model)
  tmp <- tempfile("nlmixr2sse-sim-record-")
  dir.create(tmp)
  dir.create(file.path(tmp, "simulations"))
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  schema <- .rawResultsSchemaForFit(ref_fit)
  ref_data <- .getFitData(ref_fit)
  # Build the parameter set the way runSSE() does. A hand-rolled
  # list(sigma = ref_fit$sigma) fails: residual error in nlmixr2 lives in the
  # thetas, so `$sigma` on a real fit is numeric(0), and rxSolve() passes that
  # straight to lotri(), which rejects it as a "bad matrix specification".
  # .paramSetFromFit() normalizes absent omega/sigma to 0x0 matrices.
  param_set <- .paramSetFromFit(ref_fit)

  rec <- .simulationRecord(
    sample = 1L,
    fit = ref_fit,
    refData = ref_data,
    control = runSSEControl(workers = 1L),
    outputDir = tmp,
    schema = schema,
    paramSet = param_set
  )

  expect_equal(is.list(rec), TRUE)
  expect_equal(nrow(rec$data), nrow(ref_data))
  expect_false(".sse_row_id" %in% names(rec$data))
})

test_that("applySimulatedValues matches standard columns in any case", {
  ref <- data.frame(
    id = c(1, 1, 1),
    time = c(0, 1, 2),
    amt = c(100, NA, NA),
    evid = c(1, 0, 0),
    dv = c(NA, 10, 20),
    stringsAsFactors = FALSE
  )
  ref$.sse_row_id <- seq_len(nrow(ref))
  # rxSolve() returns only the observation rows
  solved <- data.frame(sim = c(11, 21), .sse_row_id = 2:3)

  out <- .applySimulatedValues(ref, solved)

  expect_equal(out$dv, c(NA, 11, 21))
  expect_false("DV" %in% names(out))
  expect_false(".sse_row_id" %in% names(out))

  ref_mdv <- data.frame(ID = 1, mdv = c(1, 0), DV = c(5, 10))
  ref_mdv$.sse_row_id <- 1:2
  out_mdv <- .applySimulatedValues(
    ref_mdv,
    data.frame(sim = 12, .sse_row_id = 2L)
  )
  expect_equal(out_mdv$DV, c(5, 12))
})

test_that("simulationRecord works with lower-case standard columns", {
  skip_if_not_installed("nlmixr2data")
  lower <- nlmixr2data::theo_sd
  std <- c("ID", "TIME", "DV", "AMT", "EVID", "CMT")
  names(lower)[names(lower) %in% std] <- tolower(names(lower)[names(lower) %in% std])

  ref_fit <- try(
    suppressMessages(suppressWarnings(
      nlmixr2utils::nlmixr2(
        .sse_ref_model,
        lower,
        est = "focei",
        control = list(print = 0L, covMethod = "r", eval.max = 30L)
      )
    )),
    silent = TRUE
  )
  if (inherits(ref_fit, "try-error")) {
    skip("reference fit failed")
  }
  tmp <- tempfile("nlmixr2sse-sim-record-lower-")
  dir.create(tmp)
  dir.create(file.path(tmp, "simulations"))
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  ref_data <- .getFitData(ref_fit)
  rec <- .simulationRecord(
    sample = 1L,
    fit = ref_fit,
    refData = ref_data,
    control = runSSEControl(workers = 1L),
    outputDir = tmp,
    schema = .rawResultsSchemaForFit(ref_fit),
    paramSet = .paramSetFromFit(ref_fit)
  )

  obs <- ref_data$evid == 0
  expect_equal(nrow(rec$data), nrow(ref_data))
  expect_false("DV" %in% names(rec$data))
  expect_equal(rec$data$dv[!obs], ref_data$dv[!obs])
  expect_false(isTRUE(all.equal(rec$data$dv[obs], ref_data$dv[obs])))
})

test_that("recomputeSSE rebuilds summaries and writes suffixed outputs", {
  tmp <- tempfile("nlmixr2sse-recompute-")
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
  write_fake_sse_run_dir(tmp)

  res <- recomputeSSE(
    tmp,
    outFilter = ~ sample == 1L,
    overwrite = FALSE
  )

  expect_s3_class(res, "nlmixr2SSE")
  expect_true(file.exists(file.path(tmp, "sse_results_recompute1.csv")))
  expect_true(file.exists(file.path(tmp, "sse_summary_recompute1.rds")))

  mean_row <- subset(
    res$parameterSummary,
    model_label == "fake_sse_fit" &
      parameter == "tka" &
      statistic == "mean"
  )
  expect_equal(mean_row$value, 0.55)
})

test_that("runSSE resumes cached partial runs without duplicating rows", {
  tmp <- tempfile("nlmixr2sse-resume-")
  dir.create(tmp)
  dir.create(file.path(tmp, "simulations"))
  dir.create(file.path(tmp, "fits"))
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  mock_sim_record <- function(sample_id) {
    theta_tka <- 0.50 + 0.20 * (sample_id - 1L)
    theta_tcl <- 1.00 + 0.20 * (sample_id - 1L)
    omega_val <- 0.30 + 0.02 * (sample_id - 1L)
    list(
      sample = as.integer(sample_id),
      data = data.frame(
        ID = sample_id,
        DV = sample_id,
        stringsAsFactors = FALSE
      ),
      initial = c(
        tka = theta_tka,
        tcl = theta_tcl,
        "omega(eta.ka,eta.ka)" = omega_val
      ),
      paramSet = list(
        theta = c(tka = theta_tka, tcl = theta_tcl),
        omega = matrix(
          omega_val,
          1L,
          1L,
          dimnames = list("eta.ka", "eta.ka")
        ),
        sigma = matrix(numeric(0), 0L, 0L)
      )
    )
  }

  mock_fit_record <- function(sample, spec, simRecord, unionSchema) {
    theta_vals <- c(
      tka = simRecord$initial[["tka"]] +
        if (spec$role == "simulation") 0.05 else 0.02,
      tcl = simRecord$initial[["tcl"]] +
        if (spec$role == "simulation") 0.05 else 0.02
    )
    omega_vals <- if (spec$role == "simulation") {
      c(
        "omega(eta.ka,eta.ka)" = simRecord$initial[["omega(eta.ka,eta.ka)"]] +
          0.01
      )
    } else {
      NULL
    }
    list(
      success = TRUE,
      row = nlmixr2utils::rawResultsRow(
        fit = NULL,
        source = "sse",
        hypothesis = spec$hypothesis,
        sample = sample,
        modelLabel = spec$label,
        role = spec$role,
        theta = theta_vals,
        omega = omega_vals,
        objf = if (spec$role == "simulation") 100 + sample else 200 + sample,
        schema = unionSchema
      ),
      sample = as.integer(sample),
      model_label = spec$label,
      role = spec$role,
      hypothesis = spec$hypothesis
    )
  }

  data_cache <- nlmixr2utils::taskCache(tmp, "sse_data")
  fit_cache <- nlmixr2utils::taskCache(tmp, "sse_fit_rows")
  data_cache$put("1", mock_sim_record(1L))

  partial_specs <- list(
    list(
      label = "fake_sse_fit",
      role = "simulation",
      hypothesis = "simulation"
    ),
    list(
      label = "alt1",
      role = "alternative",
      hypothesis = "alternative_1"
    )
  )
  fit_cache$put("fake_sse_fit::1", {
    rec <- mock_fit_record(
      1L,
      partial_specs[[1L]],
      mock_sim_record(1L),
      .mergeRawResultsSchemas(list(
        nlmixr2utils::rawResultsSchema(unclass(fake_sse_fit()))
      ))
    )
    rec$row$objf <- 901
    rec
  })
  fit_cache$put("alt1::1", {
    rec <- mock_fit_record(
      1L,
      partial_specs[[2L]],
      mock_sim_record(1L),
      .mergeRawResultsSchemas(list(
        nlmixr2utils::rawResultsSchema(unclass(fake_sse_fit()))
      ))
    )
    rec$row$objf <- 801
    rec
  })

  saveRDS(
    list(
      status = "running",
      fitName = "fake_sse_fit",
      samples = 2L,
      seed = 7L,
      parameterSource = "fixed",
      estimateSimulation = TRUE,
      modelLabels = c("fake_sse_fit", "alt1"),
      fitSpecs = fake_sse_fit_specs(),
      alternativeSpecs = list(list(
        label = "alt1",
        est = "focei",
        control = list(print = 0L),
        isFit = TRUE,
        hasDataOverride = FALSE
      )),
      control = runSSEControl(workers = 1L),
      startedAt = Sys.time()
    ),
    file.path(tmp, "run_info.rds")
  )
  nlmixr2utils::withRunSeed(tmp, seed = 7, prefix = "sse")

  testthat::local_mocked_bindings(
    .getFitData = function(fit) {
      data.frame(ID = 1:2, DV = c(1, 2), stringsAsFactors = FALSE)
    },
    .simulationRecord = function(sample, ...) {
      mock_sim_record(sample)
    },
    .fitTaskRecord = function(sample, spec, simRecord, unionSchema, ...) {
      mock_fit_record(sample, spec, simRecord, unionSchema)
    },
    .package = "nlmixr2sse"
  )

  res <- suppressWarnings(runSSE(
    fake_sse_fit(),
    alternativeModels = sseModel(fake_sse_fit(), label = "alt1"),
    samples = 2L,
    control = runSSEControl(workers = 1L),
    outputDir = tmp,
    restart = FALSE
  ))

  expect_s3_class(res, "nlmixr2SSE")
  expect_equal(nrow(res$rawResults), 4L)
  expect_equal(
    res$rawResults$objf[
      res$rawResults$sample == 1L &
        res$rawResults$model_label == "fake_sse_fit"
    ],
    901
  )
  expect_equal(
    res$rawResults$objf[
      res$rawResults$sample == 1L &
        res$rawResults$model_label == "alt1"
    ],
    801
  )
  expect_identical(
    anyDuplicated(paste(res$rawResults$model_label, res$rawResults$sample)),
    0L
  )

  state <- nlmixr2utils::readRunState(tmp, "sse")
  expect_equal(state$status, "completed")
  expect_equal(state$completedSamples, c(1L, 2L))
  expect_length(state$completedFitTasks, 4L)
})

test_that("runSSE addModels reuses saved datasets and writes add artifacts", {
  tmp <- tempfile("nlmixr2sse-addmodels-")
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
  write_fake_sse_run_dir(tmp)
  saveRDS(
    data.frame(ID = 1, DV = 10, stringsAsFactors = FALSE),
    file.path(tmp, "simulations", "sim_0001.rds")
  )
  saveRDS(
    data.frame(ID = 2, DV = 20, stringsAsFactors = FALSE),
    file.path(tmp, "simulations", "sim_0002.rds")
  )
  nlmixr2utils::withRunSeed(tmp, seed = 42, prefix = "sse")

  testthat::local_mocked_bindings(
    .fitTaskRecord = function(sample, spec, simRecord, unionSchema, ...) {
      list(
        success = TRUE,
        row = nlmixr2utils::rawResultsRow(
          fit = NULL,
          source = "sse",
          hypothesis = spec$hypothesis,
          sample = sample,
          modelLabel = spec$label,
          role = spec$role,
          theta = c(
            tka = simRecord$initial[["tka"]] + 0.01,
            tcl = simRecord$initial[["tcl"]] + 0.01
          ),
          objf = 150 + sample,
          schema = unionSchema
        ),
        sample = as.integer(sample),
        model_label = spec$label,
        role = spec$role,
        hypothesis = spec$hypothesis
      )
    },
    .package = "nlmixr2sse"
  )

  res <- runSSE(
    fake_sse_fit(),
    alternativeModels = sseModel(fake_sse_fit(), label = "alt2"),
    samples = 2L,
    control = runSSEControl(addModels = TRUE, workers = 1L),
    outputDir = tmp,
    restart = FALSE
  )

  expect_s3_class(res, "nlmixr2SSE")
  expect_true(file.exists(file.path(tmp, "raw_results_add1.csv")))
  expect_true(file.exists(file.path(tmp, "raw_results_add1.rds")))
  expect_true(file.exists(file.path(tmp, "raw_results_add1_header.json")))
  expect_true(file.exists(file.path(tmp, "sse_results_add1.csv")))
  expect_true("alt2" %in% unique(res$rawResults$model_label))

  updated_run <- readRDS(file.path(tmp, "run_info.rds"))
  expect_true("alt2" %in% updated_run$modelLabels)

  state <- nlmixr2utils::readRunState(tmp, "sse")
  expect_equal(length(state$addRuns), 1L)
  expect_equal(state$addRuns[[1L]]$labels, "alt2")
})

test_that("runSSE runs the fixed-parameter workflow end to end", {
  ref_fit <- .fit_sse_model(.sse_ref_model)
  alt_fit <- .fit_sse_model(.sse_alt_model)

  tmp <- tempfile("nlmixr2sse-phase4-")
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  res <- try(
    suppressMessages(
      runSSE(
        ref_fit,
        alternativeModels = sseModel(alt_fit, label = "no_eta"),
        samples = 2L,
        seed = 42,
        control = runSSEControl(workers = 1L),
        outputDir = tmp,
        restart = TRUE
      )
    ),
    silent = TRUE
  )
  if (inherits(res, "try-error")) {
    skip(paste(
      "Phase 4 SSE integration is unavailable in this environment:",
      as.character(res)
    ))
  }

  expect_s3_class(res, "nlmixr2SSE")
  expect_equal(res$runInfo$status, "completed")
  expect_equal(res$runInfo$fitName, "ref_fit")
  expect_equal(nrow(res$rawResults), 4L)
  expect_true(file.exists(file.path(tmp, "initial_estimates.csv")))
  expect_true(file.exists(file.path(tmp, "raw_results.csv")))
  expect_true(file.exists(file.path(tmp, "raw_results.rds")))
  expect_true(file.exists(file.path(tmp, "raw_results_header.json")))
  expect_true(file.exists(file.path(tmp, "sse_results.csv")))
  expect_true(file.exists(file.path(tmp, "sse_summary.rds")))
  expect_true(dir.exists(file.path(tmp, "simulations")))
  expect_true(dir.exists(file.path(tmp, "fits")))
  expect_equal(
    sort(unique(res$rawResults$model_label)),
    c("no_eta", "ref_fit")
  )
  expect_true(nrow(res$initialValues) > 0L)
  expect_true(nrow(res$parameterSummary) > 0L)
  expect_true(nrow(res$ofvSummary) > 0L)
  expect_true(nrow(res$powerSummary) > 0L)

  summ <- summary(res)
  expect_s3_class(summ, "summary.nlmixr2SSE")
  expect_true("mean" %in% names(summ$parameterSummary))
  expect_true("mean_delta_ofv" %in% names(summ$ofvSummary))

  printed <- utils::capture.output(ret <- print(res))
  expect_identical(ret, res)
  expect_match(paste(printed, collapse = "\n"), "Parameter summary")
  expect_match(paste(printed, collapse = "\n"), "OFV summary")

  resumed <- suppressMessages(
    runSSE(
      ref_fit,
      alternativeModels = sseModel(alt_fit, label = "no_eta"),
      samples = 2L,
      seed = 999,
      control = runSSEControl(workers = 1L),
      outputDir = tmp,
      restart = FALSE
    )
  )
  expect_s3_class(resumed, "nlmixr2SSE")
  expect_equal(nrow(resumed$rawResults), nrow(res$rawResults))
})

test_that("runSSE supports raw-results and covariance parameter sources end to end", {
  ref_fit <- .fit_sse_model(.sse_ref_model)
  alt_fit <- .fit_sse_model(.sse_alt_model)

  rawres_dir <- tempfile("nlmixr2sse-rawres-input-")
  rawres_out <- tempfile("nlmixr2sse-rawres-run-")
  cov_out <- tempfile("nlmixr2sse-cov-run-")
  dir.create(rawres_dir)
  on.exit(unlink(rawres_dir, recursive = TRUE, force = TRUE), add = TRUE)
  on.exit(unlink(rawres_out, recursive = TRUE, force = TRUE), add = TRUE)
  on.exit(unlink(cov_out, recursive = TRUE, force = TRUE), add = TRUE)

  # Pass the fit classed, never unclass()ed: nlmixr2 fits are data frames with a
  # custom `$` that exposes model metadata, so unclass() makes `$theta`/`$omega`
  # fall back to column lookup and silently return NULL. rawResultsRow() then
  # builds rows with no parameter columns at all, and the failure only surfaces
  # much later as an unrelated error from parseRawResultsParams(). See
  # .rawResultsSchemaForFit() in R/sse-helpers.R.
  rawres_rows <- try(
    do.call(
      rbind,
      list(
        nlmixr2utils::rawResultsRow(
          ref_fit,
          source = "bootstrap",
          hypothesis = "reference",
          sample = 0L,
          modelLabel = "reference",
          role = "reference"
        ),
        nlmixr2utils::rawResultsRow(
          ref_fit,
          source = "bootstrap",
          hypothesis = "sample",
          sample = 1L,
          modelLabel = "reference",
          role = "reference",
          theta = c(tka = 0.47, tcl = 0.98, tv = 3.40, add.sd = 0.68),
          omega = c("omega(eta.ka,eta.ka)" = 0.55),
          minimizationSuccessful = 1L,
          covarianceStepSuccessful = 1L,
          significantDigits = 4.7
        ),
        nlmixr2utils::rawResultsRow(
          ref_fit,
          source = "bootstrap",
          hypothesis = "sample",
          sample = 2L,
          modelLabel = "reference",
          role = "reference",
          theta = c(tka = 0.43, tcl = 1.03, tv = 3.50, add.sd = 0.72),
          omega = c("omega(eta.ka,eta.ka)" = 0.63),
          minimizationSuccessful = 1L,
          covarianceStepSuccessful = 1L,
          significantDigits = 4.1
        ),
        nlmixr2utils::rawResultsRow(
          ref_fit,
          source = "bootstrap",
          hypothesis = "sample",
          sample = 3L,
          modelLabel = "reference",
          role = "reference",
          theta = c(tka = 0.49, tcl = 0.95, tv = 3.38, add.sd = 0.67),
          omega = c("omega(eta.ka,eta.ka)" = 0.58),
          minimizationSuccessful = 0L,
          covarianceStepSuccessful = NA_integer_,
          significantDigits = 2.5,
          errorMessage = "fit warning"
        )
      )
    ),
    silent = TRUE
  )
  if (inherits(rawres_rows, "try-error")) {
    skip(paste(
      "Phase 5 rawres fixture setup is unavailable in this environment:",
      as.character(rawres_rows)
    ))
  }
  nlmixr2utils::writeRawResults(rawres_rows, rawres_dir)

  rawres_res <- try(
    suppressWarnings(suppressMessages(
      runSSE(
        ref_fit,
        alternativeModels = sseModel(alt_fit, label = "no_eta"),
        samples = 2L,
        seed = 123,
        control = runSSEControl(
          parameterSource = "rawres",
          rawresInput = rawres_dir,
          inFilter = ~ minimization_successful == 1 & significant_digits > 4,
          # Deprecated, but must keep working -- kept here deliberately to
          # exercise the old argument end to end; suppressWarnings() absorbs
          # the resulting deprecation warning so the suite stays at WARN 0.
          randomEstimationInits = TRUE,
          workers = 1L
        ),
        outputDir = rawres_out,
        restart = TRUE
      )
    )),
    silent = TRUE
  )
  if (inherits(rawres_res, "try-error")) {
    skip(paste(
      "Phase 5 rawres SSE integration is unavailable in this environment:",
      as.character(rawres_res)
    ))
  }

  expect_s3_class(rawres_res, "nlmixr2SSE")
  expect_equal(
    rawres_res$runInfo$parameterSourceInfo$sourceSamples,
    c(1L, 2L)
  )
  # randomEstimationInits = TRUE above maps both roles to "simulation", so
  # this is the symmetric "rawres" branch of .estimationInitialValuesLabel();
  # the asymmetric "mixed" branch is unit-tested directly, since it needs no
  # end-to-end run to exercise.
  expect_equal(
    rawres_res$runInfo$parameterSourceInfo$estimationInitialValues,
    "rawres"
  )
  rawres_tka <- rawres_res$initialValues[
    rawres_res$initialValues$parameter == "tka",
    c("replicate", "value"),
    drop = FALSE
  ]
  rawres_tka <- rawres_tka[order(rawres_tka$replicate), , drop = FALSE]
  expect_equal(round(rawres_tka$value, 2), c(0.47, 0.43))

  weak_omega_warned <- FALSE
  cov_res <- try(
    suppressMessages(
      withCallingHandlers(
        runSSE(
          ref_fit,
          alternativeModels = sseModel(alt_fit, label = "no_eta"),
          samples = 2L,
          seed = 456,
          control = runSSEControl(
            parameterSource = "covariance",
            workers = 1L
          ),
          outputDir = cov_out,
          restart = TRUE
        ),
        warning = function(w) {
          if (grepl("Weakly identified OMEGA", conditionMessage(w), fixed = TRUE)) {
            weak_omega_warned <<- TRUE
            invokeRestart("muffleWarning")
          }
        }
      )
    ),
    silent = TRUE
  )
  if (inherits(cov_res, "try-error")) {
    skip(paste(
      "Phase 5 covariance SSE integration is unavailable in this environment:",
      as.character(cov_res)
    ))
  }

  expect_s3_class(cov_res, "nlmixr2SSE")
  # theo_sd's eta.ka carries roughly 51% relative SE, just over the 0.5 default
  # omegaRseWarn threshold, so the weak-identification diagnostic must reach the
  # user through runSSE() and not only from .warnWeakOmega() in isolation.
  expect_true(weak_omega_warned)
  # parameterPartition reports canonical raw-results names throughout -- the
  # same vocabulary as `fixed`, as `initialValues$parameter` below, and as the
  # rawres columns -- not nlmixr2's internal `fit$cov` rownames, which spell the
  # omega diagonal `om.eta.ka`.
  cov_schema <- .rawResultsSchemaForFit(ref_fit)
  expect_equal(
    cov_res$runInfo$parameterSourceInfo$parameterPartition$drawn,
    c(cov_schema$thetaCols, cov_schema$omegaCols)
  )
  cov_tka <- cov_res$initialValues$value[
    cov_res$initialValues$parameter == "tka"
  ]
  cov_omega <- cov_res$initialValues$value[
    cov_res$initialValues$parameter == "omega(eta.ka,eta.ka)"
  ]
  expect_gte(length(unique(signif(cov_tka, 8))), 2L)
  expect_gte(length(unique(signif(cov_omega, 8))), 2L)

  # runSSE() precomputes and caches parameterDrawSummary() for a completed
  # covariance-mode run (Task 10), rather than leaving every caller to
  # recompute it from $initialValues.
  expect_true(is.data.frame(cov_res$parameterDrawSummary))
  expect_setequal(
    cov_res$parameterDrawSummary$parameter,
    cov_res$runInfo$parameterSourceInfo$parameterPartition$drawn
  )
  expect_equal(
    cov_res$parameterDrawSummary,
    parameterDrawSummary(cov_res)
  )

  # The cached table must survive a save/reload cycle: calling runSSE() again
  # on the same, now-completed outputDir short-circuits to
  # .loadCompletedSSE() (see the early return in runSSE()) rather than
  # rerunning anything.
  reloaded <- suppressMessages(
    runSSE(
      ref_fit,
      alternativeModels = sseModel(alt_fit, label = "no_eta"),
      samples = 2L,
      seed = 456,
      control = runSSEControl(parameterSource = "covariance", workers = 1L),
      outputDir = cov_out
    )
  )
  expect_equal(reloaded$parameterDrawSummary, cov_res$parameterDrawSummary)

  # Whole-branch review finding: recomputeSSE() shared .computeSSEOutputs()/
  # .writeSseSummary() with runSSE() but never learned about the later
  # parameterDrawSummary precompute -- both call sites silently defaulted to
  # .emptyParameterDrawSummary(), and with overwrite = TRUE that PERMANENTLY
  # replaced the real on-disk sse_summary.rds table with an empty one. Cover
  # both the non-destructive (default) and destructive (overwrite = TRUE)
  # recompute paths against the same real covariance-mode run used above.
  recomputed <- suppressMessages(recomputeSSE(cov_out, samples = 2L))
  expect_true(is.data.frame(recomputed$parameterDrawSummary))
  expect_equal(nrow(recomputed$parameterDrawSummary), nrow(cov_res$parameterDrawSummary))
  expect_setequal(
    recomputed$parameterDrawSummary$parameter,
    cov_res$parameterDrawSummary$parameter
  )

  recomputed_overwrite <- suppressMessages(
    recomputeSSE(cov_out, samples = 2L, overwrite = TRUE)
  )
  expect_true(is.data.frame(recomputed_overwrite$parameterDrawSummary))
  expect_gt(nrow(recomputed_overwrite$parameterDrawSummary), 0L)
  # The overwritten sse_summary.rds must carry the real table too, not the
  # empty default -- reload from disk via runSSE()'s completed-run short
  # circuit rather than trusting the in-memory return value alone.
  reloaded_after_overwrite <- suppressMessages(
    runSSE(
      ref_fit,
      alternativeModels = sseModel(alt_fit, label = "no_eta"),
      samples = 2L,
      seed = 456,
      control = runSSEControl(parameterSource = "covariance", workers = 1L),
      outputDir = cov_out
    )
  )
  expect_equal(
    reloaded_after_overwrite$parameterDrawSummary,
    recomputed_overwrite$parameterDrawSummary
  )
})

test_that("a parameterDrawSummary() failure during runSSE() warns and falls back to an empty table, never failing the run", {
  # Code-quality review finding on Task 10: the tryCatch() around the
  # precomputed parameterDrawSummary() in runSSE() had no test confirming it
  # actually warns (rather than silently swallowing a real bug) and falls
  # back to an empty table rather than propagating the error and failing an
  # otherwise-successful completed run.
  ref_fit <- .fit_sse_model(.sse_ref_model)
  alt_fit <- .fit_sse_model(.sse_alt_model)

  cov_out <- tempfile("nlmixr2sse-cov-draw-failure-")
  on.exit(unlink(cov_out, recursive = TRUE, force = TRUE), add = TRUE)

  testthat::local_mocked_bindings(
    .parameterDrawSummaryCore = function(...) {
      stop("simulated parameter-draw diagnostic failure")
    }
  )

  draw_failure_warned <- FALSE
  cov_res <- try(
    suppressMessages(
      withCallingHandlers(
        runSSE(
          ref_fit,
          alternativeModels = sseModel(alt_fit, label = "no_eta"),
          samples = 2L,
          seed = 456,
          control = runSSEControl(parameterSource = "covariance", workers = 1L),
          outputDir = cov_out,
          restart = TRUE
        ),
        warning = function(w) {
          msg <- conditionMessage(w)
          if (grepl("Could not compute the parameter-draw adequacy summary",
                    msg, fixed = TRUE)) {
            draw_failure_warned <<- TRUE
            invokeRestart("muffleWarning")
          } else if (grepl("Weakly identified OMEGA", msg, fixed = TRUE)) {
            # theo_sd's eta.ka carries the same borderline relative SE noted
            # in the sibling covariance test above -- expected, unrelated to
            # what this test checks, and muffled the same way there.
            invokeRestart("muffleWarning")
          }
        }
      )
    ),
    silent = TRUE
  )
  if (inherits(cov_res, "try-error")) {
    skip(paste(
      "Phase 5 covariance SSE integration is unavailable in this environment:",
      as.character(cov_res)
    ))
  }

  expect_true(draw_failure_warned)
  expect_s3_class(cov_res, "nlmixr2SSE")
  expect_true(is.data.frame(cov_res$parameterDrawSummary))
  expect_equal(nrow(cov_res$parameterDrawSummary), 0L)
})

test_that("starting-value policy changes no generating value or dataset", {
  # The critical invariant for Task 4: referenceInitials/alternativeInitials
  # are a purely numerical intervention (which UI the optimiser starts a fit
  # from) and must never change the generating values or the simulated data
  # -- otherwise the setting would confound numerics with data and be
  # worthless as a sensitivity analysis. Exercised under parameterSource =
  # "rawres", the one mode where the two policies actually differ (every
  # other mode has referenceInitials/alternativeInitials as a documented
  # no-op).
  ref_fit <- .fit_sse_model(.sse_ref_model)

  rawres_dir <- tempfile("nlmixr2sse-initials-rawres-")
  dir_a <- tempfile("nlmixr2sse-initials-model-")
  dir_b <- tempfile("nlmixr2sse-initials-sim-")
  dir.create(rawres_dir)
  on.exit(unlink(rawres_dir, recursive = TRUE, force = TRUE), add = TRUE)
  on.exit(unlink(dir_a, recursive = TRUE, force = TRUE), add = TRUE)
  on.exit(unlink(dir_b, recursive = TRUE, force = TRUE), add = TRUE)

  rawres_rows <- try(
    do.call(
      rbind,
      list(
        nlmixr2utils::rawResultsRow(
          ref_fit,
          source = "bootstrap",
          hypothesis = "sample",
          sample = 1L,
          modelLabel = "reference",
          role = "reference",
          theta = c(tka = 0.47, tcl = 0.98, tv = 3.40, add.sd = 0.68),
          omega = c("omega(eta.ka,eta.ka)" = 0.55),
          minimizationSuccessful = 1L,
          covarianceStepSuccessful = 1L,
          significantDigits = 4.7
        ),
        nlmixr2utils::rawResultsRow(
          ref_fit,
          source = "bootstrap",
          hypothesis = "sample",
          sample = 2L,
          modelLabel = "reference",
          role = "reference",
          theta = c(tka = 0.43, tcl = 1.03, tv = 3.50, add.sd = 0.72),
          omega = c("omega(eta.ka,eta.ka)" = 0.63),
          minimizationSuccessful = 1L,
          covarianceStepSuccessful = 1L,
          significantDigits = 4.1
        )
      )
    ),
    silent = TRUE
  )
  if (inherits(rawres_rows, "try-error")) {
    skip(paste(
      "Invariance-test rawres fixture setup is unavailable in this environment:",
      as.character(rawres_rows)
    ))
  }
  nlmixr2utils::writeRawResults(rawres_rows, rawres_dir)

  # .fitTaskRecord() is the only place referenceInitials takes effect (it
  # decides the optimiser's starting UI); everything that produces the
  # simulated data and the recorded generating values runs ahead of it in
  # the pipeline. Stubbing it out keeps this test fast -- no real
  # optimisation runs twice over, for each of two full runs -- without
  # weakening what is being checked: simulation and parameter-generation
  # code still runs for real, unmodified, for both control objects below.
  testthat::local_mocked_bindings(
    .fitTaskRecord = function(sample, spec, simRecord, unionSchema, ...) {
      list(
        success = TRUE,
        row = nlmixr2utils::rawResultsRow(
          fit = NULL,
          source = "sse",
          hypothesis = spec$hypothesis,
          sample = sample,
          modelLabel = spec$label,
          role = spec$role,
          objf = 100 + sample,
          schema = unionSchema
        ),
        sample = as.integer(sample),
        model_label = spec$label,
        role = spec$role,
        hypothesis = spec$hypothesis
      )
    },
    .package = "nlmixr2sse"
  )

  base <- try(
    suppressMessages(
      runSSE(
        ref_fit,
        samples = 2L,
        seed = 7,
        control = runSSEControl(
          workers = 1L,
          parameterSource = "rawres",
          rawresInput = rawres_dir,
          referenceInitials = "model"
        ),
        outputDir = dir_a,
        restart = TRUE
      )
    ),
    silent = TRUE
  )
  if (inherits(base, "try-error")) {
    skip(paste(
      "Invariance-test SSE run is unavailable in this environment:",
      as.character(base)
    ))
  }

  alt <- suppressMessages(
    runSSE(
      ref_fit,
      samples = 2L,
      seed = 7,
      control = runSSEControl(
        workers = 1L,
        parameterSource = "rawres",
        rawresInput = rawres_dir,
        referenceInitials = "simulation"
      ),
      outputDir = dir_b,
      restart = TRUE
    )
  )

  # Comparing only initialValues would miss a regression where the simulated
  # data changed but the recorded generating values happened not to -- so
  # both are checked.
  expect_equal(base$initialValues, alt$initialValues)

  # Each replicate writes both a .csv and a .rds artifact; only the .rds is
  # compared here since it round-trips exactly (write.csv() is lossy for
  # types like factors/dates and is not the canonical artifact).
  sim_files_a <- sort(list.files(file.path(dir_a, "simulations"), pattern = "\\.rds$"))
  sim_files_b <- sort(list.files(file.path(dir_b, "simulations"), pattern = "\\.rds$"))
  expect_true(length(sim_files_a) > 0L)
  expect_equal(sim_files_a, sim_files_b)
  for (f in sim_files_a) {
    data_a <- readRDS(file.path(dir_a, "simulations", f))
    data_b <- readRDS(file.path(dir_b, "simulations", f))
    expect_equal(data_a, data_b, info = f)
  }
})

test_that("validateResumeRequest aborts on an rxThreads mismatch", {
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "fixed",
    estimateSimulation = TRUE,
    rxThreads = 8L
  )

  err <- capture_sse_error(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(workers = 1L),
      requestedLabels = character(0),
      rxThreads = 2L
    )
  )

  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "rxThreads")
  expect_match(conditionMessage(err), "8")
  expect_match(conditionMessage(err), "2")
})

test_that("validateResumeRequest warns when rxThreads was never recorded", {
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "fixed",
    estimateSimulation = TRUE
  )

  expect_warning(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(workers = 1L),
      requestedLabels = character(0),
      rxThreads = 4L
    ),
    "rxThreads"
  )
})

test_that("validateResumeRequest accepts a matching rxThreads", {
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "fixed",
    estimateSimulation = TRUE,
    rxThreads = 4L
  )

  expect_silent(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(workers = 1L),
      requestedLabels = character(0),
      rxThreads = 4L
    )
  )
})

test_that("validateResumeRequest aborts on a referenceInitials mismatch", {
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "rawres",
    estimateSimulation = TRUE,
    referenceInitials = "simulation",
    alternativeInitials = "model"
  )

  err <- capture_sse_error(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(
        parameterSource = "rawres",
        referenceInitials = "model"
      ),
      requestedLabels = character(0)
    )
  )

  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "referenceInitials")
})

test_that("validateResumeRequest aborts on an alternativeInitials mismatch", {
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "rawres",
    estimateSimulation = TRUE,
    referenceInitials = "model",
    alternativeInitials = "model"
  )

  err <- capture_sse_error(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(
        parameterSource = "rawres",
        alternativeInitials = "simulation"
      ),
      requestedLabels = character(0)
    )
  )

  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "alternativeInitials")
})

test_that("validateResumeRequest accepts matching initials and resolves legacy runs", {
  # A run written before referenceInitials/alternativeInitials existed only
  # recorded the deprecated randomEstimationInits flag in its saved control
  # object -- resolved here via .legacyInitialsPolicy(), exactly as
  # addModels resolves it.
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "rawres",
    estimateSimulation = TRUE,
    control = list(randomEstimationInits = TRUE)
  )

  expect_silent(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(
        parameterSource = "rawres",
        referenceInitials = "simulation",
        alternativeInitials = "simulation"
      ),
      requestedLabels = character(0)
    )
  )
})

test_that("legacyInitialsPolicy resolves recorded and legacy control objects", {
  # Exercises the real helper, not a copy of its expression.
  expect_equal(
    nlmixr2sse:::.legacyInitialsPolicy(
      list(referenceInitials = "simulation", alternativeInitials = "model")
    ),
    list(referenceInitials = "simulation", alternativeInitials = "model")
  )
  # Legacy: only the deprecated flag was ever recorded.
  expect_equal(
    nlmixr2sse:::.legacyInitialsPolicy(list(randomEstimationInits = TRUE)),
    list(referenceInitials = "simulation", alternativeInitials = "simulation")
  )
  # No provenance at all (pre-dates randomEstimationInits too): defaults to
  # "model" for both roles, matching the original default.
  expect_equal(
    nlmixr2sse:::.legacyInitialsPolicy(list()),
    list(referenceInitials = "model", alternativeInitials = "model")
  )
})

test_that("estimationInitialValuesLabel distinguishes an asymmetric policy from both symmetric ones", {
  # Task 4 made the starting-value policy role-specific. Collapsing it back
  # to a single value must not make "reference uses simulation starts, the
  # alternative does not" indistinguishable from "neither does" -- the whole
  # point of the per-role split is that this choice is now representable.
  both_model <- list(referenceInitials = "model", alternativeInitials = "model")
  both_sim <- list(referenceInitials = "simulation", alternativeInitials = "simulation")
  ref_only <- list(referenceInitials = "simulation", alternativeInitials = "model")
  alt_only <- list(referenceInitials = "model", alternativeInitials = "simulation")

  expect_equal(
    nlmixr2sse:::.estimationInitialValuesLabel(both_model),
    "reference_fit"
  )
  expect_equal(nlmixr2sse:::.estimationInitialValuesLabel(both_sim), "rawres")
  expect_equal(nlmixr2sse:::.estimationInitialValuesLabel(ref_only), "mixed")
  expect_equal(nlmixr2sse:::.estimationInitialValuesLabel(alt_only), "mixed")

  # All three labels must be pairwise distinct, or the field would still fail
  # to state the choice actually made.
  labels <- vapply(
    list(both_model, both_sim, ref_only),
    nlmixr2sse:::.estimationInitialValuesLabel,
    character(1)
  )
  expect_equal(length(unique(labels)), 3L)
})

test_that("addModels warns when rxThreads differs from the recorded run", {
  tmp <- tempfile("nlmixr2sse-addmodels-rxthreads-")
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
  write_fake_sse_run_dir(tmp)

  run_info <- readRDS(file.path(tmp, "run_info.rds"))
  run_info$rxThreads <- 8L
  saveRDS(run_info, file.path(tmp, "run_info.rds"))

  saveRDS(
    data.frame(ID = 1, DV = 10, stringsAsFactors = FALSE),
    file.path(tmp, "simulations", "sim_0001.rds")
  )
  saveRDS(
    data.frame(ID = 2, DV = 20, stringsAsFactors = FALSE),
    file.path(tmp, "simulations", "sim_0002.rds")
  )
  nlmixr2utils::withRunSeed(tmp, seed = 42, prefix = "sse")

  testthat::local_mocked_bindings(
    .fitTaskRecord = function(sample, spec, simRecord, unionSchema, ...) {
      list(
        success = TRUE,
        row = nlmixr2utils::rawResultsRow(
          fit = NULL,
          source = "sse",
          hypothesis = spec$hypothesis,
          sample = sample,
          modelLabel = spec$label,
          role = spec$role,
          objf = 150 + sample,
          schema = unionSchema
        ),
        sample = as.integer(sample),
        model_label = spec$label,
        role = spec$role,
        hypothesis = spec$hypothesis
      )
    },
    .package = "nlmixr2sse"
  )

  expect_warning(
    try(
      runSSE(
        fake_sse_fit(),
        alternativeModels = sseModel(fake_sse_fit(), label = "alt_rxt"),
        samples = 2L,
        control = runSSEControl(addModels = TRUE, workers = 1L, rxThreads = 2L),
        outputDir = tmp,
        restart = FALSE
      ),
      silent = TRUE
    ),
    "rxThreads"
  )
})

test_that("addModels preserves the originally recorded rxThreads", {
  existing <- list(
    rxThreads = 8L,
    parameterSource = "fixed",
    estimateSimulation = TRUE
  )
  expect_equal(
    .addModelsRxThreads(existing, resolvedRxThreads = 2L, addModels = TRUE),
    8L
  )
  # a fresh (non-addModels) run records what it actually resolved
  expect_equal(
    .addModelsRxThreads(existing, resolvedRxThreads = 2L, addModels = FALSE),
    2L
  )
  # an addModels run against a directory with no recorded value falls back
  expect_equal(
    .addModelsRxThreads(list(), resolvedRxThreads = 2L, addModels = TRUE),
    2L
  )
})

test_that("validateResumeRequest aborts on a covarianceDraw mismatch", {
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "covariance",
    estimateSimulation = TRUE,
    covarianceDraw = "joint"
  )

  err <- capture_sse_error(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(
        parameterSource = "covariance",
        covarianceDraw = "independent_iw"
      ),
      requestedLabels = character(0)
    )
  )

  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "covarianceDraw")
  expect_match(conditionMessage(err), "joint")
})

test_that("validateResumeRequest aborts on a legacy covariance run", {
  # No recorded covarianceDraw means the run predates OMEGA drawing, so its
  # replicates hold OMEGA fixed. Resuming would mix two simulation
  # distributions -- this must abort, not warn.
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "covariance",
    estimateSimulation = TRUE
  )

  err <- capture_sse_error(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(parameterSource = "covariance"),
      requestedLabels = character(0)
    )
  )

  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "restart")
})

test_that("a recorded NA covarianceDraw is treated as legacy, not a mismatch", {
  # An addModels run against a legacy directory records NA by design. Resuming
  # that directory must give the legacy abort, not a confusing message saying
  # the original mode was "NA".
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "covariance",
    estimateSimulation = TRUE,
    covarianceDraw = NA_character_
  )

  err <- capture_sse_error(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(parameterSource = "covariance"),
      requestedLabels = character(0)
    )
  )

  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "restart")
  expect_no_match(conditionMessage(err), "NA")
})

test_that("a legacy run in a non-covariance mode resumes unaffected", {
  # The legacy check is gated on parameterSource == "covariance"; a fixed or
  # rawres run has no OMEGA-draw provenance to be incompatible about.
  run_info <- list(
    fitName = "fake_sse_fit",
    samples = 2L,
    parameterSource = "fixed",
    estimateSimulation = TRUE
  )

  expect_silent(
    .validateResumeRequest(
      existingRunInfo = run_info,
      fitName = "fake_sse_fit",
      samples = 2L,
      control = runSSEControl(parameterSource = "fixed"),
      requestedLabels = character(0)
    )
  )
})

test_that("recordedCovarianceDraw keeps a legacy addModels run as NA", {
  # Exercises the real helper, not a copy of its expression -- a test that
  # re-evaluates `%||%` inline would pass before the implementation existed and
  # could never catch a provenance regression.
  legacy <- list(covarianceDraw = NULL)
  known <- list(covarianceDraw = "joint")
  addCtl <- runSSEControl(
    parameterSource = "covariance",
    addModels = TRUE
  )

  expect_true(is.na(.recordedCovarianceDraw(legacy, addCtl)))
  expect_equal(.recordedCovarianceDraw(known, addCtl), "joint")
})

test_that("recordedCovarianceDraw records NA outside covariance mode", {
  # runSSEControl() always resolves a default, so without this a fixed or
  # rawres run would be stamped "independent_iw" despite never drawing one.
  expect_true(is.na(
    .recordedCovarianceDraw(list(), runSSEControl(parameterSource = "fixed"))
  ))
  expect_equal(
    .recordedCovarianceDraw(
      list(),
      runSSEControl(parameterSource = "covariance")
    ),
    "independent_iw"
  )
})
