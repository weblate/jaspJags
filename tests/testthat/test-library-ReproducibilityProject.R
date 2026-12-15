context("Library: ReproducibilityProject")

# This test file was auto-generated from a JASP example file.
# The JASP file is stored in the module's inst/examples/ folder.

test_that("JAGS (analysis 1) results match", {

  # Run the R syntax of analysis 1 of the JASP example file on the data of the file
  jaspFile <- testthat::test_path("..", "..", "inst", "examples", "ReproducibilityProject.jasp")
  # As the other tests of the module, the MCMC samples are read from a file instead of being drawn by JAGS
  options(JASP_JAGS_UNITTEST_DATAFILE = "jags-test-model-ReproducibilityProject.rds")
  set.seed(1)
  results <- jaspTools::runAnalysisSyntax(jaspFile = jaspFile, jaspJags::JAGS(
          data = NULL,
          version = "0.96.3",
          customInference = list(list(inferenceCustomHigh = "1", inferenceCustomLow = "0", name = "Plot 1", overlayGeomType = "histogram", plotCustomHigh = "1", plotCustomLow = "0", savageDickeyPoint = "0", savageDickeyPriorHeight = "0")),
          initialValues = list(list(levels = list("Row 1", "Row 2", "Row 3", "Row 4", "Row 5"), name = "Parameter", values = list("alpha", "clust", "phi", "mu", "tau")), list(levels = list("Row 1", "Row 2", "Row 3", "Row 4", "Row 5"), name = "R Code", values = list("...", "...", "...", "...", "..."))),
          model = list(columns = list("JASPColumn_D1_F1_6_Encoded", "JASPColumn_D1_F1_15_Encoded"), model = "model {

  
  alpha ~ dunif(0, 1) 
  tau ~ dgamma(0.001, 0.001) 
  phi ~ dbeta(1, 1) 

  
  for(i in 1:n) {
    JASPColumn_D1_F1_15_Encoded[i] ~ dnorm(mu[i] , tau) 

    clust[i] ~ dbern(phi)
    
    

    mu[i] <- alpha * JASPColumn_D1_F1_6_Encoded[i] * equals(clust[i], 1)
    
    
    }
}
", modelOriginal = "model {

  # Mixture Model Priors on the Model Parameters:
  alpha ~ dunif(0, 1) # flat prior on slope for predicted effect size under H1
  tau ~ dgamma(0.001, 0.001) # vague prior on study precision
  phi ~ dbeta(1, 1) # flat prior on the true effect rate

  # Mixture Model Likelihood:
  for(i in 1:n) {
    replication Effect[i] ~ dnorm(mu[i] , tau) # point prediction is mu[i]

    clust[i] ~ dbern(phi)
    # if clust[i] = 0 then H0 is true, if clust[i] = 1 then H1 is true, and
    # the replication effect is a function of the original effect:

    mu[i] <- alpha * original Effect[i] * equals(clust[i], 1)
    # when clust[i] = 0, then mu[i] = 0;
    # when clust[i] = 0, then mu[i] = alpha * orgEffect[i]
    }
}
", parameters = list("alpha", "mu", "tau", "clust", "phi")),
          monitoredParametersShown = list(types = list("unknown", "unknown", "unknown"), value = list("tau", "phi", "alpha")),
          userData = list(list(levels = list("Row 0"), name = "Parameter", values = list("n")),
                          list(levels = list("Row 0"), name = "R Code", values = list("94")))))

  snapshotTableNode <- results[["results"]][["mainContainer"]][["collection"]][["mainContainer_mainTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "analysis-1-main")

})

