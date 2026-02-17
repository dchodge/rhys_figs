rsv_pcr_only <- readRDS(here::here("data", "transvir_pcr_only.RDS"))
rsv_pcr_only %>% dplyr::select(pid, day_pcr_pos_1) %>% unique() %>% filter(!is.na(day_pcr_pos_1)) %>% nrow
rsv_pcr_only %>% dplyr::select(pid, day_pcr_pos_1) %>% unique() %>% nrow

 
transvir_sero_rsv <- rsv_pcr_only %>% filter(variant == "serum_IgG_A2_preF") %>% dplyr::select(pid, day_1, day_2, titre_1, titre_2) %>%  
    filter(day_1 < 180) %>% filter(!is.na(titre_2)) %>% 
    pivot_longer(
        cols = c(day_1, day_2, titre_1, titre_2),
        names_to = c(".value", "bleed"),
        names_sep = "_"
    ) %>%
    as.data.frame() %>% rename(A_preF = titre, time = day) %>%
    mutate(id = as.numeric(factor(pid, levels = unique(pid))) )
saveRDS(transvir_sero_rsv, file = here::here("data", "transvir_sero_rsv.RData"))