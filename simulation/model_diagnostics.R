source("simulation/dgp.R")
source("simulation/dgp2.R")

population <- dgp2_params("B", 60L)
dispersion <- dgp2_constants(population, V_W = 5L)
centre <- dgp2_centre(population)$Psi
cat(sprintf("Scenario B, 60 blocks: model centre %.9f\n", centre))
cat(sprintf("Two split-pair folds: beta = %.5f\n", dispersion$beta_S))
cat(sprintf("Five whole-pair folds: beta = %.5f\n", dispersion$beta_W))
