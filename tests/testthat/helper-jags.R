old.coda.samples <- rjags::coda.samples
# The folder of the tests, resolved now: jaspTools::runAnalysisSyntax changes the working directory while the analysis runs
jagsTestDir <- normalizePath(testthat::test_path())
new.coda.samples <- function(...) {
  targetFile <- getOption("JASP_JAGS_UNITTEST_DATAFILE")
  if (is.null(targetFile))
    stop("JASP_JAGS_UNITTEST_DATAFILE is not set!", domain = NA)

  return(readRDS(file.path(jagsTestDir, targetFile)))
}

replaceJagsCodaSamples <- function(fn) {
  utils::assignInNamespace("coda.samples", fn, ns = "rjags")
}

testthat::local_mocked_bindings(coda.samples = new.coda.samples, .package = "rjags",
                                .env = testthat::teardown_env())
