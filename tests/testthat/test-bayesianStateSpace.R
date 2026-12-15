
# NOTE: the tests assume an English locale, otherwise things with dates fail
oldLocale <- Sys.getlocale("LC_TIME")
if (oldLocale != "en_US.UTF-8") {
  Sys.setlocale("LC_TIME", "en_US.UTF-8")
  on.exit(Sys.setlocale("LC_TIME", oldLocale))
}

# The two archived draw streams depend on the native Boom build. Some
# Windows builds reproduce the Linux draws. Identify the stream once from
# a direct bsts control fit, independently of every JASP result under test.
windowsDraws <- local({
  y <- read.csv(testthat::test_path("bstsTest.csv"))$contNormal
  state <- bsts::AddLocalLevel(list(), y)
  fit <- withr::with_seed(1, bsts::bsts(y, state.specification = state, niter = 10L, seed = 1L, ping = 0L))
  residualSD <- summary(fit)$residual.sd
  if (abs(residualSD - 1.081035970206212) < 1e-10) {
    TRUE
  } else if (abs(residualSD - 1.0980234443827273) < 1e-10) {
    FALSE
  } else {
    stop("Unknown bsts control fit. Review the native sampler before updating the references.")
  }
})


dateTimeVarNames <- c("dateYear", "dateWeek", "dateDay", "timeHour", "timeMinute", "timeSecond")
# Both SVG sets use explicit line caps for invisible strokes in the
# current renderer. Their visible geometry and labels are unchanged.
#### Original Windows draw stream ####


test_that("Model Summary table results match (AR - manual)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$localLevelComponent <- FALSE
  options$autoregressiveComponent <- TRUE
  options$samples <- 10

  set.seed(1)
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]][["data"]]
    jaspTools::expect_equal_tables(table,
                                   list(0.411857605442053, 1.05018027614687, 0.542967391044393, 0.811701682421661
                                   ))
  }

})

test_that("Model Summary table results match (AR - automatic)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$localLevelComponent <- FALSE
  options$autoregressiveComponent <- TRUE
  options$lagSelectionMethod <- "auto"
  options$maxLags <- 4
  options$samples <- 10

  set.seed(1)
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]][["data"]]
    jaspTools::expect_equal_tables(table,
                                   list(0.535488123460269, 1.05773803700731, 0.539404673068745, 0.72136258779103
                                   ))
  }

})


test_that("Model Summary table results match (local level)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$localLevelComponent <- TRUE
  options$samples <- 10

  set.seed(1)
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
    jaspTools::expect_snapshot_table(table, paste0("windows-local-level-summary-", tolower(dateTimeVarNames[i])))
  }

})


test_that("Model Summary table results match (local linear trend)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$localLevelComponent <- FALSE
  options$localLinearTrendComponent <- TRUE
  options$samples <- 10

  set.seed(1)
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]][["data"]]
    jaspTools::expect_equal_tables(table,
                                   list(-0.0777667265276332, 1.20104889746718, 0.423311739669594, 1.09879731436253
                                   ))
  }

})

test_that("Model Summary table results match (semi-local linear trend)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$localLevelComponent <- FALSE
  options$semiLocalLinearTrendComponent <- TRUE
  options$samples <- 10

  set.seed(1)
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
    jaspTools::expect_snapshot_table(table, paste0("windows-semi-local-linear-trend-summary-", tolower(dateTimeVarNames[i])))
  }

})

test_that("Model Summary table results match (seasonal)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$localLevelComponent <- TRUE
  options$seasonalities <- list(list(normalPriorMean = 0,
                                     numbers = 2,
                                     name = "season",
                                     inverseGammaPriorN = 0.01,
                                     duration = 1,
                                     normalPriorSd="",
                                     inverseGammaPriorSd=""
  ))
  options$samples <- 10

  set.seed(1)
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
    jaspTools::expect_snapshot_table(table, paste0("windows-seasonal-summary-", tolower(dateTimeVarNames[i])))
  }

})

test_that("Inclusion Bayes factor is the posterior inclusion odds divided by the prior inclusion odds", {
  # the prior inclusion probability is 2/3 (not 1/2) here, so the Bayes factor differs from the posterior odds
  optionsInclusion <- jaspTools::analysisOptions("bayesianStateSpace")
  optionsInclusion$dependent <- "contNormal"
  optionsInclusion$covariates <- c("contGamma", "contOutlier")
  optionsInclusion$time <- "dateYear"
  optionsInclusion$posteriorSummaryTable <- TRUE
  optionsInclusion$localLevelComponent <- TRUE
  optionsInclusion$samples <- 200
  optionsInclusion$expectedPredictors <- 2
  optionsInclusion$modelTerms <- list(list(components = "contGamma", isNuisance = FALSE), list(
    components = "contOutlier", isNuisance = FALSE))
  set.seed(1)
  results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", optionsInclusion)
  rows <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsCoefficientSummaryTable"]][["data"]]
  checked <- 0
  for (row in rows) {
    expect_equal(row[["priorIncP"]], 2 / 3)
    if (row[["postIncP"]] > 0 && row[["postIncP"]] < 1) {
      expect_equal(row[["BFinc"]], (row[["postIncP"]] / (1 - row[["postIncP"]])) / (row[["priorIncP"]] / (1 - row[["priorIncP"]])))
      checked <- checked + 1
    }
  }
  expect_gt(checked, 0)
})

test_that("Residual and forecast error plots run when the dependent variable has missing values", {
  optionsMissing <- jaspTools::analysisOptions("bayesianStateSpace")
  optionsMissing$dependent <- "debMiss30"
  optionsMissing$time <- "dateYear"
  optionsMissing$localLevelComponent <- TRUE
  optionsMissing$residualPlot <- TRUE
  optionsMissing$forecastErrorPlot <- TRUE
  optionsMissing$samples <- 20
  set.seed(1)
  results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", optionsMissing)
  expect_identical(results[["status"]], "complete")
  errorPlots <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsErrorPlots"]][["collection"]]
  expect_length(errorPlots, 2)
  for (plot in errorPlots) expect_false(isTRUE(plot[["error"]]))
})

test_that("Inclusion Bayes factor is empty when the prior inclusion probability is 1", {
  optionsInclusion <- jaspTools::analysisOptions("bayesianStateSpace")
  optionsInclusion$dependent <- "contNormal"
  optionsInclusion$covariates <- c("contGamma", "contOutlier")
  optionsInclusion$time <- "dateYear"
  optionsInclusion$posteriorSummaryTable <- TRUE
  optionsInclusion$localLevelComponent <- TRUE
  optionsInclusion$samples <- 20
  optionsInclusion$expectedPredictors <- 3
  optionsInclusion$modelTerms <- list(list(components = "contGamma", isNuisance = FALSE), list(
    components = "contOutlier", isNuisance = FALSE))
  set.seed(1)
  results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", optionsInclusion)
  rows <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsCoefficientSummaryTable"]][["data"]]
  for (row in rows) {
    expect_equal(row[["priorIncP"]], 1)
    expect_identical(row[["BFinc"]], "")
  }
})

options <- jaspTools::analysisOptions("bayesianStateSpace")
options$dependent <- "contNormal"
options$covariates <- c("contcor1", "contcor2")
options$time <- "dateYear"
options$posteriorSummaryTable <- TRUE
options$localLevelComponent <- TRUE
options$samples <- 10
options$expectedPredictors <- 3
options$modelTerms <- list(list(components = "contcor1", isNuisance = FALSE), list(
  components = "contcor2", isNuisance = FALSE))
set.seed(1)


test_that("Model Summary table results match (local level - covariates)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")

  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)

    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
    jaspTools::expect_snapshot_table(table, paste0("windows-local-level-covariates-summary-", tolower(dateTimeVarNames[i])))
  }

})

test_that("Posterior Summary of Coefficients table results match (local level - covariates)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsCoefficientSummaryTable"]]
    jaspTools::expect_snapshot_table(table, paste0("windows-local-level-covariates-coefficients-", tolower(dateTimeVarNames[i])))

  }

})


options <- jaspTools::analysisOptions("bayesianStateSpace")
options$dependent <- "contNormal"
options$fixedFactors <- c("facGender", "facExperim")
options$time <- "dateYear"
options$posteriorSummaryTable <- TRUE
options$localLevelComponent <- TRUE
options$samples <- 10
options$expectedPredictors <- 3
options$modelTerms <- list(list(components = "facGender", isNuisance = FALSE), list(
  components = "facExperim", isNuisance = FALSE))
set.seed(1)


test_that("Model Summary table results match (local level - fixedFactors)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)

    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
    jaspTools::expect_snapshot_table(table, paste0("windows-local-level-fixed-factors-summary-", tolower(dateTimeVarNames[i])))
  }

})

test_that("Posterior Summary of Coefficients table results match (local level - fixedFactors)", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  for (i in 1:6){
    options$time <- dateTimeVarNames[i]
    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsCoefficientSummaryTable"]]
    jaspTools::expect_snapshot_table(table, paste0("windows-local-level-fixed-factors-coefficients-", tolower(dateTimeVarNames[i])))

  }

})

options$aggregatedStatesPlot <- TRUE
options$componentStatesPlot <- TRUE
options$forecastErrorPlot<- TRUE
options$residualPlot <- TRUE
options$controlChartPlot <- TRUE
options$probalisticControlPlot <- TRUE
for (i in 1:6){
  options$time <- dateTimeVarNames[i]

  results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)

  test_that("State plots matches", {
    skip_if(!windowsDraws, "Alternate native bsts draw stream")
    plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsStatePlots"]][["collection"]][["bstsMainContainer_bstsStatePlots_bstsComponentStatePlot"]][["data"]]
    testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
    jaspTools::expect_equal_plots(testPlot, paste0("component-states-",i))

    plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsStatePlots"]][["collection"]][["bstsMainContainer_bstsStatePlots_bstsAggregatedStatePlot"]][["data"]]
    testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
    jaspTools::expect_equal_plots(testPlot, paste0("aggregated-state-",i))
  })
  test_that("Residual Plots match", {
    skip_if(!windowsDraws, "Alternate native bsts draw stream")
    plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsErrorPlots"]][["collection"]][["bstsMainContainer_bstsErrorPlots_bstsResidualPlot"]][["data"]]
    testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
    jaspTools::expect_equal_plots(testPlot, paste0("residual-plot-",i))

    plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsErrorPlots"]][["collection"]][["bstsMainContainer_bstsErrorPlots_bstsForecastErrorPlot"]][["data"]]
    testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
    jaspTools::expect_equal_plots(testPlot, paste0("forecast-error-plot-",i))
  })
  test_that("Control chart plots match", {
    skip_if(!windowsDraws, "Alternate native bsts draw stream")
    plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsControlPlots"]][["collection"]][["bstsMainContainer_bstsControlPlots_bstsControlPlotThreshold"]][["data"]]
    testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
    jaspTools::expect_equal_plots(testPlot, paste0("threshold-plot-",i))

    plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsControlPlots"]][["collection"]][["bstsMainContainer_bstsControlPlots_bstsControlPlotProbability"]][["data"]]
    testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
    jaspTools::expect_equal_plots(testPlot, paste0("probability-plot-",i))
  })
}

test_that("Prediction plot matches", {
  skip_if(!windowsDraws, "Alternate native bsts draw stream")
  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$samples <- 10
  options$localLevelComponent <- TRUE
  options$time <- "dateYear"
  options$predictionHorizon <- 12


  results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
  plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsPredictionPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "prediction-plot")
})








#### Original macOS/Linux draw stream ####

  test_that("Model Summary table results match (AR - manual)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    options <- jaspTools::analysisOptions("bayesianStateSpace")
    options$dependent <- "contNormal"
    options$localLevelComponent <- FALSE
    options$autoregressiveComponent <- TRUE
    options$samples <- 10

    set.seed(1)
    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
      table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]][["data"]]
      jaspTools::expect_equal_tables(table,
                                     list(0.314607509367699, 1.05068512793848, 0.543107992387219, 0.876243631114363
                                     ))
    }

  })

  test_that("Model Summary table results match (AR - automatic)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    options <- jaspTools::analysisOptions("bayesianStateSpace")
    options$dependent <- "contNormal"
    options$localLevelComponent <- FALSE
    options$autoregressiveComponent <- TRUE
    options$lagSelectionMethod <- "auto"
    options$maxLags <- 4
    options$samples <- 10

    set.seed(1)
    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
      table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]][["data"]]
      jaspTools::expect_equal_tables(table,
                                     list(0.549871515593311, 1.05769993725513, 0.539387282554917, 0.710106440387526
                                     ))
    }

  })


  test_that("Model Summary table results match (local level)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    options <- jaspTools::analysisOptions("bayesianStateSpace")
    options$dependent <- "contNormal"
    options$localLevelComponent <- TRUE
    options$samples <- 10

    set.seed(1)
    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
      snapshotTable <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
      if (Sys.info()[["sysname"]] != "Darwin") {
        jaspTools::expect_snapshot_table(snapshotTable, paste0("linux-local-level-summary-", tolower(dateTimeVarNames[i])))
      } else {
        table <- snapshotTable[["data"]]
        jaspTools::expect_equal_tables(table,
                                       list(-0.0762491443534843, 1.09400650414813, 0.519902709350384, 1.09802344438273
                                       ))
      }
    }

  })


  test_that("Model Summary table results match (local linear trend)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    options <- jaspTools::analysisOptions("bayesianStateSpace")
    options$dependent <- "contNormal"
    options$localLevelComponent <- FALSE
    options$localLinearTrendComponent <- TRUE
    options$samples <- 10

    set.seed(1)
    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
      table <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]][["data"]]
      jaspTools::expect_equal_tables(table,
                                     list(-0.110766726762034, 1.20050404586317, 0.423811661472609, 1.11549244792232
                                     ))
    }

  })

  test_that("Model Summary table results match (semi-local linear trend)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    options <- jaspTools::analysisOptions("bayesianStateSpace")
    options$dependent <- "contNormal"
    options$localLevelComponent <- FALSE
    options$semiLocalLinearTrendComponent <- TRUE
    options$samples <- 10

    set.seed(1)
    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
      snapshotTable <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
      if (Sys.info()[["sysname"]] != "Darwin") {
        jaspTools::expect_snapshot_table(snapshotTable, paste0("linux-semi-local-linear-trend-summary-", tolower(dateTimeVarNames[i])))
      } else {
        table <- snapshotTable[["data"]]
        jaspTools::expect_equal_tables(table,
                                       list(-0.0630820095985976, 1.16035825854475, 0.462875990485562, 1.09128601021732
                                       ))
      }
    }

  })

  test_that("Model Summary table results match (seasonal)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    options <- jaspTools::analysisOptions("bayesianStateSpace")
    options$dependent <- "contNormal"
    options$localLevelComponent <- TRUE
    options$seasonalities <- list(list(normalPriorMean = 0,
                                       numbers = 2,
                                       name = "season",
                                       inverseGammaPriorN = 0.01,
                                       duration = 1,
                                       normalPriorSd="",
                                       inverseGammaPriorSd=""
    ))
    options$samples <- 10

    set.seed(1)
    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
      snapshotTable <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
      if (Sys.info()[["sysname"]] != "Darwin") {
        jaspTools::expect_snapshot_table(snapshotTable, paste0("linux-seasonal-summary-", tolower(dateTimeVarNames[i])))
      } else {
        table <- snapshotTable[["data"]]
        jaspTools::expect_equal_tables(table,
                                       list(-0.0781263744430147, 1.12728326564074, 0.490397326469068, 1.09898063195421
                                       ))
      }
    }

  })

  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$covariates <- c("contcor1", "contcor2")
  options$time <- "dateYear"
  options$posteriorSummaryTable <- TRUE
  options$localLevelComponent <- TRUE
  options$samples <- 10
  options$expectedPredictors <- 3
  options$modelTerms <- list(list(components = "contcor1", isNuisance = FALSE), list(
    components = "contcor2", isNuisance = FALSE))
  set.seed(1)


  test_that("Model Summary table results match (local level - covariates)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")

    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)

      snapshotTable <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
      if (Sys.info()[["sysname"]] != "Darwin") {
        jaspTools::expect_snapshot_table(snapshotTable, paste0("linux-local-level-covariates-summary-", tolower(dateTimeVarNames[i])))
      } else {
        table <- snapshotTable[["data"]]
        jaspTools::expect_equal_tables(table,
                                       list(0.00213853172231659, 1.0755654786762, 0.53451984213854, 1.05728076187172
                                       ))
      }
    }

  })

  test_that("Posterior Summary of Coefficients table results match (local level - covariates)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
      snapshotTable <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsCoefficientSummaryTable"]]
      if (Sys.info()[["sysname"]] != "Darwin") {
        jaspTools::expect_snapshot_table(snapshotTable, paste0("linux-local-level-covariates-coefficients-", tolower(dateTimeVarNames[i])))
      } else {
        table <- snapshotTable[["data"]]
        jaspTools::expect_equal_tables(table,
                                       list("", "contcor1", 0.0437460818434989, 0.275790341778563,
                                            1, 1, 0.142009518230305, 0.434946375191193, "", "contcor2",
                                            -0.321932103241681, -0.173635046880455, 1, 1, 0.105996027757027,
                                            -0.0310099257617435, "", "(Intercept)", 0, 0, 0, 1, 0, 0))
      }

    }

  })


  options <- jaspTools::analysisOptions("bayesianStateSpace")
  options$dependent <- "contNormal"
  options$fixedFactors <- c("facGender", "facExperim")
  options$time <- "dateYear"
  options$posteriorSummaryTable <- TRUE
  options$localLevelComponent <- TRUE
  options$samples <- 10
  options$expectedPredictors <- 3
  options$modelTerms <- list(list(components = "facGender", isNuisance = FALSE), list(
    components = "facExperim", isNuisance = FALSE))
  set.seed(1)


  test_that("Model Summary table results match (local level - fixedFactors)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")

    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)

      snapshotTable <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsModelSummaryTable"]]
      if (Sys.info()[["sysname"]] != "Darwin") {
        jaspTools::expect_snapshot_table(snapshotTable, paste0("linux-local-level-fixed-factors-summary-", tolower(dateTimeVarNames[i])))
      } else {
        table <- snapshotTable[["data"]]
        jaspTools::expect_equal_tables(table,
                                       list(0.0153869242271224, 1.06857850992189, 0.542811453062196, 1.05023866481121
                                       ))
      }
    }

  })

  test_that("Posterior Summary of Coefficients table results match (local level - fixedFactors)", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    for (i in 1:6){
      options$time <- dateTimeVarNames[i]
      results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
      snapshotTable <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsCoefficientSummaryTable"]]
      if (Sys.info()[["sysname"]] != "Darwin") {
        jaspTools::expect_snapshot_table(snapshotTable, paste0("linux-local-level-fixed-factors-coefficients-", tolower(dateTimeVarNames[i])))
      } else {
        table <- snapshotTable[["data"]]
        jaspTools::expect_equal_tables(table,
                                       list("", "facGenderm", 0.136625688072959, 0.461928614855287,
                                            1, 1, 0.220891318762768, 0.742348181051067, "", "facExperimexperimental",
                                            -0.275546362761004, -0.0501265437197341, 1, 1, 0.163978897116324,
                                            0.172523964528349, "", "(Intercept)", 0, 0, 0, 1, 0, 0))
      }

    }

  })

  options$aggregatedStatesPlot <- TRUE
  options$componentStatesPlot <- TRUE
  options$forecastErrorPlot<- TRUE
  options$residualPlot <- TRUE
  options$controlChartPlot <- TRUE
  options$probalisticControlPlot <- TRUE
  # the 3rd value in dateTimeVarNames causes errors when unit test performed on Github (day)
  # possibly due to different region settings on operating systems, removed for now
  for (i in c(1:2,4:6)){
    options$time <- dateTimeVarNames[i]

    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)

    test_that("State plots matches", {
      skip_if(windowsDraws, "Alternate native bsts draw stream")
      plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsStatePlots"]][["collection"]][["bstsMainContainer_bstsStatePlots_bstsComponentStatePlot"]][["data"]]
      testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
      jaspTools::expect_equal_plots(testPlot, paste0("component-states-unix-",i))

      plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsStatePlots"]][["collection"]][["bstsMainContainer_bstsStatePlots_bstsAggregatedStatePlot"]][["data"]]
      testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
      jaspTools::expect_equal_plots(testPlot, paste0("aggregated-state-unix-",i))
    })
    test_that("Residual Plots match", {
      skip_if(windowsDraws, "Alternate native bsts draw stream")
      plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsErrorPlots"]][["collection"]][["bstsMainContainer_bstsErrorPlots_bstsResidualPlot"]][["data"]]
      testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
      jaspTools::expect_equal_plots(testPlot, paste0("residual-plot-unix-",i))

      plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsErrorPlots"]][["collection"]][["bstsMainContainer_bstsErrorPlots_bstsForecastErrorPlot"]][["data"]]
      testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
      jaspTools::expect_equal_plots(testPlot, paste0("forecast-error-plot-unix-",i))
    })
    test_that("Control chart plots match", {
      skip_if(windowsDraws, "Alternate native bsts draw stream")
      plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsControlPlots"]][["collection"]][["bstsMainContainer_bstsControlPlots_bstsControlPlotThreshold"]][["data"]]
      testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
      jaspTools::expect_equal_plots(testPlot, paste0("threshold-plot-unix-",i))

      plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsControlPlots"]][["collection"]][["bstsMainContainer_bstsControlPlots_bstsControlPlotProbability"]][["data"]]
      testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
      jaspTools::expect_equal_plots(testPlot, paste0("probability-plot-unix-",i))
    })
  }

  test_that("Prediction plot matches", {
    skip_if(windowsDraws, "Alternate native bsts draw stream")
    options <- jaspTools::analysisOptions("bayesianStateSpace")
    options$dependent <- "contNormal"
    options$samples <- 10
    options$localLevelComponent <- TRUE
    options$time <- "dateYear"
    options$predictionHorizon <- 12


    results <- jaspTools::runAnalysis("bayesianStateSpace", "bstsTest.csv", options)
    plotName <- results[["results"]][["bstsMainContainer"]][["collection"]][["bstsMainContainer_bstsPredictionPlot"]][["data"]]
    testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
    jaspTools::expect_equal_plots(testPlot, "prediction-plot-unix-")
  })






