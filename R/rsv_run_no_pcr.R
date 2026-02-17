library(devtools)
library(serojump)
library(tidyverse)
library(serojump)

run_rjmc <- function(model_info, save_info,  rj_settings, runmodel = TRUE) {

    if(runmodel) {
        model_summary <- runSeroJump(model_info, rj_settings, save_info = save_info)
    } else {
        model_summary <- readRDS(here::here("outputs", "fits", 
                save_info$file_name, save_info$model_name, paste0("model_summary.RDS")))
    }

    model_summary

    # Need to have save_info model_summary to run these
    plotMCMCDiagnosis(model_summary, save_info = save_info)
    plotPostFigs(model_summary, save_info = save_info)
}

obsLogLikelihood <- function(titre_val, titre_est, pars) {
    ll <- dnorm(titre_val, titre_est, pars[1], log = TRUE)
}

noInfSerumKinetics <- function(titre_est, timeSince, pars) {
    titre_est_log <- titre_est - (pars[1] * titre_est) * (timeSince)
    titre_est_log <- max(0, titre_est_log)
    titre_est_log
}


infTuenisPower2016 <- function(titre_est, timeSince, pars) {

    y1 <- pars[1]
    t1 <- pars[2]
    r <- pars[3]
    alpha <- 0

    v <- 0.001
    mu <- 1 / t1 * y1

    if (timeSince < t1) {
        titre_est_boost <- exp(mu * timeSince)
    } else {
        titre_est_boost <- exp(y1) * (1 + (r - 1) * exp(y1)^{r - 1} * v * (timeSince - t1)) ^ {-1 / (r - 1)}
    }

    titre_est_log <- titre_est + log(titre_est_boost) * max(0, 1 - titre_est * alpha)
    titre_est_log
}


inf_prior_noninform <- function(N, E, I, K) {
    N_adj <- N - K
    E_adj <- E - K 
    logPriorExpInf <- lfactorial(E_adj) + lfactorial(N_adj - E_adj) - lfactorial(N_adj ) 
    logPriorExpInf
}


transvir_sero_rsv <- readRDS(file = here::here("data", "transvir_sero_rsv.RData"))     

known_inf_rsv <- NULL
inf_prior <- readRDS(file = here::here("data","inf_prior.RData"))     


# Define the biomarkers and exposure types in the model
biomarkers <- c("A_preF")
exposureTypes <- c("none", "inf")
exposureFitted <- "inf"

# Define the observational model
observationalModel <- list(
    names = c("A_preF"),
    model = makeModel(
        addObservationalModel("A_preF", c("sigma_pF"), obsLogLikelihood) 
    ),
    prior = bind_rows(
        addPrior("sigma_pF", 0.0001, 2, "exp", 1, NA)
        ) # observational model,
)

# Define the antibody kinetics model
abkineticsModel <- list(
    model = makeModel(
            addAbkineticsModel("none_pF", "A_preF", "none",  c("wane_pF"), noInfSerumKinetics),
            addAbkineticsModel("inf_pF", "A_preF", "inf", c("y1_pF", "t1_pF", "r_pF", "s_pF"), infTuenisPower2016)
        ),
    prior = bind_rows(
        addPrior("y1_pF", 0, 6, "unif",  0, 6), # ab kinetics
        addPrior("t1_pF", 7, 28,  "unif",  7, 28), # ab kinetics
        addPrior("r_pF", 1, 5, "unif", 1, 5), # ab kinetics 
        addPrior("s_pF",  0, 1, "unif", 0, 1), # ab kinetics 
        addPrior("wane_pF", 0.0, 0.00001, "unif", 0.0, 0.00001) # observational 8
    )
)

model_base <- createSeroJumpModel(
    data_sero = transvir_sero_rsv, 
    data_known = known_inf_rsv,
    biomarkers = biomarkers,
    exposureTypes = exposureTypes,
    exposureFitted = exposureFitted,
    observationalModel = observationalModel,
    abkineticsModel = abkineticsModel,
    exposurePriorTime = inf_prior,
    exposurePriorTimeType = "empirical"
)

save_info_list <- list(
    list(file_name = "transvir_RSV", model_name = "rsv_base")
)

model_run_info <- 
    list(model = model_base, save = save_info_list)
saveRDS(model_run_info, file = here::here("fits", "transvir_RSV", "model_base_PreF.RDS"))


rj_settings <- list(
        numberChainRuns = 4,
        iterations = 200000,
        burninPosterior = 100000,
        thin = 100,
        runParallel = TRUE,
        onDebug = FALSE
    )


run_rjmc(model_run_info$model, model_run_info$save[[1]], rj_settings)