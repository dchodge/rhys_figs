library(here)
library(tidyverse)

## SARS-CoV-2 during the Delta wave

data_s2 <- readRDS(here::here("data", "wave2_export.RDS"))

# SARS-CoV-2Get PCR infections
N <- data_s2$sero_data %>% pull(pid) %>% unique %>% length
N_pcr <- data_s2$known_inf %>% filter(exposure_type == "delta") %>% nrow
 
# SARS-CoV-2, Get 4-fold increases in spike antibody levels
N_4fold <- data_s2$sero_data %>% group_by(pid) %>% mutate(spike_diff = spike - lag(spike)) %>% 
    filter(!is.na(spike_diff)) %>% filter(spike_diff > log(4) ) %>% pull(pid) %>% unique %>% length

# SARS-CoV-2. Get serojump inferred infections
no_inf <- readRDS(here::here("outputs", "fits", "transvir_SARSCOV2", "wave2_no_pcr", "figs", "post", "plt_data", "inf_recov.RDS"))
N_serojump <- c(no_inf[[1]] %>% pull(inf_ind_sum) %>% mean, no_inf[[1]] %>% pull(inf_ind_sum) %>% quantile(c(0.025, 0.975)))

# summary of incidence types 

N_pcr/ N
N_4fold / N
N_serojump / N


df_summary_flu <- data.frame(
    pathogen = "flu",
    method = c("PCR", "4-fold", "serojump", "N"),
    N = c(N_pcr, N_4fold, N_serojump[1], N),
    lower = c(NA, NA, N_serojump[2], NA),
    upper = c(NA, NA, N_serojump[3], NA)
)


## RSV during the during the 2022-2023 season

transvir_sero_rsv <- readRDS(file = here::here("data", "transvir_sero_rsv.RData")) 
rsv_pcr_only <- readRDS(here::here("data", "transvir_pcr_only.RDS"))

# RSV, Get PCR infections
N_pcr <- rsv_pcr_only %>% dplyr::select(pid, day_pcr_pos_1) %>% unique() %>% filter(!is.na(day_pcr_pos_1)) %>% nrow
N <- rsv_pcr_only %>% dplyr::select(pid, day_pcr_pos_1) %>% unique() %>% nrow

 

# RSV, Get 4-fold increases in spike antibody levels
N_4fold <- transvir_sero_rsv %>% group_by(pid) %>% mutate(preF_diff = A_preF - lag(A_preF)) %>% 
    filter(!is.na(preF_diff)) %>% filter(preF_diff > log(4) ) %>% pull(pid) %>% unique %>% length



# RSV. Get serojump inferred infections
model_summary <- readRDS(here::here("outputs", "fits", "transvir_RSV", "rsv_base", "model_summary.RDS"))

no_inf <- readRDS(here::here("outputs", "fits", "transvir_RSV", "rsv_base", "figs", "post", "plt_data", "inf_recov.RDS"))
N_serojump <- c(no_inf[[1]] %>% pull(inf_ind_sum) %>% mean, no_inf[[1]] %>% pull(inf_ind_sum) %>% quantile(c(0.025, 0.975)))


N_pcr / N
N_4fold / N
N_serojump / N


df_summary_rsv <- data.frame(
    pathogen = "RSV",
    method = c("PCR", "4-fold", "serojump", "N"),
    N = c(N_pcr, N_4fold, N_serojump[1], N),
    lower = c(NA, NA, N_serojump[2], NA),
    upper = c(NA, NA, N_serojump[3], NA)
)


df_summary <- rbind(df_summary_flu, df_summary_rsv)
saveRDS(df_summary, file = here::here("data", "summary_estimates.RDS"))

df_summary %>% 
    filter(method != "N") %>%
    ggplot(aes(x = method, y = N, fill = method)) + 
    geom_col() + 
    facet_wrap(~pathogen) + 
    theme_bw() + 
    theme(legend.position = "none") + 
    ylab("Number of infections") + 
    xlab("") +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, data = df_summary %>% filter(method == "serojump"))
ggsave(here::here("summary_estimates.png"), width = 6, height = 4)