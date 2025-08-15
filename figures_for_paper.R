setwd("~/Dropbox/pmdvlab/xoi_g2f1/")

library(ggplot2)
library(tidyverse)

devtools::load_all("~/Dropbox/pmdvlab/mouser")
source("./mcmc_helpers.R")

ggplot2::theme_set( theme_minimal() )

funnels <- read_csv("old_data/funnels.csv") %>%
  select(funnel, order) %>%
  unique()
meioses <- readRDS("xos_inferred/meioses.rds")
xos <- readRDS("xos_inferred/xo_detail_all.rds")
xodist <- readRDS("xos_inferred/xos_to_ivls.rds")

## total number of G2 xos by sex
subset(xos, generation == "G2" & is_autosome(chr)) %>%
  group_by(sex) %>%
  summarise(n = n()) %>%
  mutate(cum_tot = cumsum(n))

## mean number of xos by sex
subset(xos, generation == "G2" & is_autosome(chr)) %>%
  group_by(funnel, meiosis, sex) %>%
  summarise(n = n()) %>%
  group_by(sex) %>%
  summarise(mean_cos = mean(n))

## count of chromosomes by number of recombinants
n_recs_per_meiosis <- subset(xodist, generation == "G2" & is_autosome(chr)) %>%
  group_by(iid, sex, chr) %>%
  summarise(n_rec = case_when(max(censor) == 3 ~ 0,
                              max(censor) < 3 ~ n() - 1,
                              TRUE ~ NA_integer_))
n_recs_per_meiosis %>%
  mutate(n_rec_bin = cut(n_rec, c(0,1,2,Inf), right = FALSE)) %>%
  group_by(n_rec_bin) %>%
  summarise(n = n()) %>%
  mutate(prop = round(n/sum(n),3))

## mean distance bewteen crossovers by sex
subset(xodist, generation == "G2" & is_autosome(chr)) %>%
  subset(censor == 0) %>%
  group_by(sex) %>%
  summarise(mu = mean(inter), sigma = sd(inter))

## chromosome groups defined for 'q3' model
# 1,2,3,4,5;6,7,8,9,10,11,12;13,14,15,16,17,18,19
CHUNKS <- list("group 1" = paste0("chr", 1:5),
               "group 2" = paste0("chr", 6:12),
               "group 3" = paste0("chr", 13:19)) %>%
  lapply(., enframe, "group", "chr") %>%
  bind_rows(.id = "chrom_group") %>%
  select(-group)
CHUNK_RENAMER <- c("chr1" = "long", "chr2" = "medium", "chr3" = "short")

## chromosome sizes
chrlen <- readRDS("xos_inferred/chrlen.rds")
chrlen_df <- lapply(chrlen, enframe, "chr", "len") %>% bind_rows(.id = "sex")

## helper functions
factor_chrom_group <- function(x) {
  factor(CHUNK_RENAMER[x], levels = unname(CHUNK_RENAMER))
}

rez <- process_mcmc_result("model_fits/G2_sex_chromwise_chunked_q3/out", covars = "sex", chromwise = TRUE,
                           thin_factor = 5, burnin = 5e3)
rez2 <- process_mcmc_result("model_fits/G2_sex_chromwise_2/out", covars = "sex", chromwise = TRUE,
                           thin_factor = 5, burnin = 10e3)
rez3 <- process_mcmc_result("model_fits/G2_sex_chromwise_no_escape/out", covars = "sex", chromwise = TRUE,
                           thin_factor = 5, burnin = 5e3)

rez_global <- process_mcmc_result("model_fits/G2_sex/out", covars = "sex", thin_factor = 5, burnin = 5e3)

#x <- process_mcmc_result("model_fits/G1_sex_ss/out", covars = c("sex","parents_ss"), thin_factor = 5, burnin = 5e3)

## -- 3-way cross analyses
# x <- process_mcmc_result("model_fits/3way_age_cross_full/out", covars = c("age","cross"), thin_factor = 5, burnin = 5e3)
# x$predicted %>%
#   group_by(cross) %>% 
#   pivot_wider(id_cols = c(.iter, .chain, cross),
#               values_from = p,
#               names_from = c(age)) %>%
#   mutate(delta = E-Y) %>%
#   #do(calc_hpdi_from_vector(.$delta))
#   ggplot() + 
#   tidybayes::stat_halfeye(aes(x = cross, y = exp(delta))) + 
#   geom_hline(yintercept = 1, lty = "dashed", colour = "grey70") +
#   scale_y_continuous(trans = "log2")
## ---

## plot chromosome-specific estimates in females only, to show chrX not special
x <- process_mcmc_result("model_fits/G2_female_chromwise_no_escape/out", covars = "sex", chromwise = TRUE,
                         burnin = 5e3, thin_factor = 5)
plot_stahl_model_estimates_by_chromosome(x$predicted)

nu_vs_cm_f <- x$predicted %>% 
  group_by(chr, sex) %>%
  do(calc_hpdis_for_model(., transform = TRUE)) %>%
  subset(term == "nu") %>%
  left_join(chrlen_df) %>%
  mutate(chrtype = factor_chromtype(chr))

ggplot(nu_vs_cm_f, aes(x = len, y = estimate, colour = chrtype,
                       ymin = conf_lo, ymax = conf_hi,
                       label = chrom_labeller(chr))) +
  geom_linerange(data = subset(nu_vs_cm_f, chrtype == "A")) +
  geom_label(data = subset(nu_vs_cm_f, chrtype == "A")) +
  geom_linerange(data = subset(nu_vs_cm_f, chrtype == "X")) +
  geom_label(data = subset(nu_vs_cm_f, chrtype == "X")) +
  scale_colour_manual(values = c("grey70","black"),
                      guide = "none") +
  scale_y_interference_nu() +
  scale_x_continuous("\nchromosome length (cM)")
ggsave("figures/nu_vs_cm_female.pdf", width = 4, height = 4)

## HPDIs for global interference parameters, by sex
rez_global$predicted %>%
  group_by(sex) %>%
  do(calc_hpdis_for_model(., transform = TRUE))

## plot estimates by chromosome
plot_stahl_model_estimates_by_chromosome(rez2$predicted, "nu")
plot_stahl_model_estimates_by_chromosome(rez2$predicted, "p")

## plot estimates by chromosome, showing chromosome groups
left_join(rez2$predicted, CHUNKS) %>%
  plot_stahl_model_estimates_by_chromosome(., "nu") +
  facet_grid(. ~ chrom_group, space = "free_x", scale = "free_x")

left_join(rez2$predicted, CHUNKS) %>%
  plot_stahl_model_estimates_by_chromosome(., "p") +
  facet_grid(. ~ chrom_group, space = "free_x", scale = "free_x")

## plot global estimates
p1 <- rez_global$predicted %>%
  ggplot() +
  tidybayes::stat_halfeye(aes(x = sex, y = exp(nu), colour = sex)) +
  scale_colour_sex(guide = "none") +
  scale_y_interference_nu(breaks = c(8,12,16,20,24),
                          limits = c(8,24))
print(p1)

## plot global estimates
p2 <- rez_global$predicted %>%
  ggplot() +
  tidybayes::stat_halfeye(aes(x = sex, y = inv_logit(p), colour = sex)) +
  scale_colour_sex(guide = "none") +
  scale_y_interference_p(breaks = c(1e-3,5e-3,1e-2,5e-2,1e-1),
                         limits = c(1e-3,1e-1))
print(p2)


## smoothed genetic map
smooth_map <- function(df, window = 2e6, step = 1e6, ...) {
  chrlen_gr <- mouser::chromsizes("mm9", as.seqinfo = TRUE)
  xos_gr <- mutate(df, chr = gsub("^chr","",chr)) %>%
    GenomicRanges::makeGRangesFromDataFrame(., seqinfo = chrlen_gr)
  w <- GenomicRanges::slidingWindows(as(chrlen_gr, "GRanges"), window, step)
  ol <- GenomicRanges::countOverlaps(unlist(w), xos_gr)
  w_df <- as_tibble(w)
  w_df$n_xo <- ol
  w_df$n_per_mb <- w_df$n_xo / (window/1e6)
  w_df$chr <- w_df$seqnames
  return(w_df)
}

smth <- group_by(xos, sex) %>%
  do(smooth_map(.))
smth <- mouser::linearize_genome(subset(smth, start > 3e6 & is_autosome(chr)),
                                  chromsizes("mm9", correct_offset = TRUE)[1:19])

cols <- c( rep( c(sex_colors()["F"], sex_colors_lighter()["F"]), 10 )[1:19],
           rep( c(sex_colors()["M"], sex_colors_lighter()["M"]), 10 )[1:19] )
cols <- unname(cols)

p0 <- ggplot(smth) +
  geom_line(aes(x = .start, y = (n_xo/(1659/2)*100), colour = factor(sex):chr)) +
  facet_grid(sex ~ .) +
  scale_y_continuous("cM / Mb\n") +
  scale_x_linearized_genome("\nchromosome", chrlen = chromsizes("mm9", correct_offset = TRUE)[1:19]) +
  scale_colour_manual(values = cols, guide = "none")
print(p0)

## make combo plot including image of G2:F1 funnel
x <- magick::image_read_pdf("figures/g2f1_funnel.pdf")
pp0 <- cowplot::plot_grid(p1 + theme(axis.title.x = element_blank()), p2, nrow = 2, labels = c("C","D"))
pp1 <- cowplot::plot_grid(cowplot::ggdraw() + cowplot::draw_image(x), p0, nrow = 2, labels = c("A","B"))
cowplot::plot_grid( pp1,
                    pp0, rel_widths = c(2,1))
ggsave("figures/funnel_global_estimate_combo.pdf", width = 8, height = 6)

## plot estimates by chromosome group
p1 <- rez$predicted %>%
  mutate(chrom_group = factor_chrom_group(chr)) %>%
  ggplot() +
  tidybayes::stat_halfeye(aes(x = chrom_group, y = exp(nu), colour = sex),
                          position = position_dodge(width = 0.5)) +
  scale_colour_sex() +
  scale_y_interference_nu() +
  scale_x_discrete("\nchromosome group")
print(p1)

p2 <- rez$predicted %>%
  mutate(chrom_group = factor_chrom_group(chr)) %>%
  ggplot() +
  tidybayes::stat_halfeye(aes(x = chrom_group, y = inv_logit(p), colour = sex),
                          position = position_dodge(width = 0.5)) +
  scale_colour_sex() +
  scale_y_interference_p() +
  scale_x_discrete("\nchromosome group")
print(p2)

# sex_legend <- cowplot::get_legend(p1)
# pp1 <- cowplot::plot_grid(p1 + theme(legend.position = "none",
#                                      axis.title.x = element_blank()),
#                           sex_legend,
#                           p2 + theme(legend.position = "none"),
#                           ncol = 2, align = "v",
#                           labels = c("A","","B"),
#                           rel_widths = c(1, 1/5))
pp1 <- cowplot::plot_grid(p1 + theme(legend.position = "none",
                                     axis.title.x = element_blank()),
                          p2 + theme(legend.position = "none"),
                          ncol = 1, align = "v",
                          labels = c("A","B"))

## calculate HPDIs for each model, for pairwise comparisons between models or sexes
h_chunked <- rez$predicted %>%
  mutate(chr = factor_chrom(chr)) %>%
  group_by(chr, sex) %>% 
  do(calc_hpdis_for_model(., transform = TRUE))
h_cw <- rez2$predicted %>%
  mutate(chr = factor_chrom(chr)) %>%
  group_by(chr, sex) %>% 
  do(calc_hpdis_for_model(., transform = TRUE))
h_cw_ne <- rez3$predicted %>%
  mutate(chr = factor_chrom(chr)) %>%
  group_by(chr, sex) %>% 
  do(calc_hpdis_for_model(., transform = TRUE))

## compare gamma to gamma-escape models, estimated per-chromosome
list( "with_escape" = subset(h_cw, term == "nu"),
      "no_escape" = subset(h_cw_ne, term == "nu") ) %>%
  bind_rows(.id = "model") %>%
  pivot_wider(id_cols = c(chr, sex),
              names_from = model,
              values_from = c(estimate, conf_lo, conf_hi)) %>%
  ggplot(., aes(colour = sex)) +
  geom_abline(intercept = 0, slope = 1, lty = "dashed", colour = "grey70") +
  geom_point(aes(x = estimate_with_escape, y = estimate_no_escape)) +
  geom_smooth(aes(x = estimate_with_escape, y = estimate_no_escape), method = "lm", fullrange = TRUE) +
  geom_segment(aes(x = conf_lo_with_escape, xend = conf_hi_with_escape, y = estimate_no_escape, yend = estimate_no_escape)) +
  geom_segment(aes(x = estimate_with_escape, xend = estimate_with_escape, y = conf_lo_no_escape, yend = conf_hi_no_escape)) +
  scale_colour_sex() +
  scale_x_continuous(trans = "log2") +
  scale_y_continuous(trans = "log2") +
  coord_equal()

## sex differnces per chromosome, for each model
list( "with_escape" = subset(h_cw, term == "nu"),
      "no_escape" = subset(h_cw_ne, term == "nu") ) %>%
  bind_rows(.id = "model") %>%
  pivot_wider(id_cols = c(chr, model),
              names_from = sex,
              values_from = c(estimate, conf_lo, conf_hi)) %>%
  ggplot() +
  geom_abline(intercept = 0, slope = 1, lty = "dashed", colour = "grey70") +
  geom_point(aes(x = estimate_F, y = estimate_M)) +
  geom_segment(aes(x = conf_lo_F, xend = conf_hi_F, y = estimate_M, yend = estimate_M)) +
  geom_segment(aes(x = estimate_F, xend = estimate_F, y = conf_lo_M, yend = conf_hi_M)) +
  scale_x_continuous(trans = "log2") +
  scale_y_continuous(trans = "log2") +
  coord_equal() +
  facet_grid(. ~ model)

px <- subset(h_cw_ne, term == "nu") %>%
  left_join(chrlen_df) %>%
  ggplot() +
  geom_pointrange(aes(x = len, y = estimate, ymin = conf_lo, ymax = conf_hi, colour = sex)) +
  scale_colour_sex() +
  scale_y_interference_nu() +
  scale_x_continuous("\nchromosome length (cM)")
print(px)

py <- subset(h_cw_ne, term == "nu") %>%
  pivot_wider(id_cols = c(chr),
              names_from = sex,
              values_from = c(estimate, conf_lo, conf_hi)) %>%
  ggplot() +
  geom_abline(intercept = 0, slope = 1, lty = "dashed", colour = "grey70") +
  geom_point(aes(x = estimate_F, y = estimate_M)) +
  geom_segment(aes(x = conf_lo_F, xend = conf_hi_F, y = estimate_M, yend = estimate_M)) +
  geom_segment(aes(x = estimate_F, xend = estimate_F, y = conf_lo_M, yend = conf_hi_M)) +
  scale_x_continuous(expression(nu["female"]), trans = "log2") +
  scale_y_continuous(expression(nu["male"]), trans = "log2") +
  coord_equal()
print(py)

cowplot::plot_grid(px, py, rel_widths = c(1,1),
                   labels = c("A","B"))
ggsave("figures/chromwise_no_escape_combo.pdf", width = 6, height = 4)

## for chunked model, calculate sex differences in each group
sex_diffs_by_group <- rez$predicted %>%
  mutate(chrom_group = factor_chrom_group(chr)) %>%
  pivot_wider(id_cols = c(.iter, .chain, chrom_group),
               names_from = sex,
               values_from = c(nu, p)) %>%
  mutate(delta_nu = nu_M-nu_F, delta_p = p_M-p_F)

p3 <- sex_diffs_by_group %>%
  ggplot() + 
  tidybayes::stat_halfeye(aes(x = chrom_group, y = exp(delta_nu))) +
  geom_hline(yintercept = 1, lty = "dashed", colour = "grey") +
  scale_x_discrete("\nchromosome group") +
  scale_y_continuous(expression(nu["male"]/nu["female"]), trans = "log2")
print(p3)

p4 <- sex_diffs_by_group %>%
  ggplot() + 
  tidybayes::stat_halfeye(aes(x = chrom_group, y = exp(delta_p))) +
  geom_hline(yintercept = 1, lty = "dashed", colour = "grey") +
  scale_x_discrete("\nchromosome group") +
  scale_y_continuous(expression(italic(p)["male"]/italic(p)["female"]), trans = "log2")
print(p4)

pp2 <- cowplot::plot_grid(p3 + theme(axis.title.x = element_blank()),
                          p4,
                          nrow = 2, align = "v",
                          labels = c("C","D"))

## for chunked model, calculate differences between long and short chromosomes within sex
group_diffs_by_sex <- rez$predicted %>%
  mutate(chrom_group = factor_chrom_group(chr)) %>%
  pivot_wider(id_cols = c(.iter, .chain, sex),
              names_from = chrom_group,
              values_from = c(nu, p)) %>%
  mutate(delta_nu = nu_short-nu_long, delta_p = p_short-p_long)

p5 <- group_diffs_by_sex %>%
  ggplot() + 
  tidybayes::stat_halfeye(aes(x = sex, y = exp(delta_nu), colour = sex)) +
  geom_hline(yintercept = 1, lty = "dashed", colour = "grey") +
  scale_colour_sex(guide = "none") +
  scale_x_discrete("\nsex") +
  scale_y_continuous(expression(nu["short"]/nu["long"]), trans = "log2")
print(p5)

p6 <- group_diffs_by_sex %>%
  ggplot() + 
  tidybayes::stat_halfeye(aes(x = sex, y = exp(delta_p), colour = sex)) +
  geom_hline(yintercept = 1, lty = "dashed", colour = "grey") +
  scale_colour_sex(guide = "none") +
  scale_x_discrete("\nsex") +
  scale_y_continuous(expression(italic(p)["shot"]/italic(p)["long"]), trans = "log2")
print(p6)

pp3 <- cowplot::plot_grid(p5 + theme(axis.title.x = element_blank()),
                          p6,
                          nrow = 2, align = "v",
                          labels = c("E","F"))

cowplot::plot_grid(pp1, pp2, pp3, ncol = 3,
                   rel_widths = c(3,3,2))
ggsave("figures/G2_sex_chunked_comparison_combo.pdf", width = 6, height = 6)


## other species

p1 <- ggplot(x, aes(x = cM, y = nu)) +
  geom_smooth(method = "lm", size = 0.5, colour = "black", fullrange = TRUE, fill = "gray80") +
  geom_text(aes(label = species, colour = sex), size = 2.5) + 
  scale_colour_sex() + 
  scale_y_interference_nu() +
  scale_x_continuous("\nlength of genetic map (cM) / fundamental number")
p2 <- ggplot(x, aes(x = cM, y = p)) +
  geom_smooth(method = "lm", size = 0.5, colour = "black", fullrange = TRUE, fill = "gray80") +
  geom_text(aes(label = species, colour = sex), size = 2.5) + 
  scale_colour_sex() + 
  scale_y_interference_p() +
  scale_x_continuous("\nlength of genetic map (cM) / fundamental number")
sex_legend <- cowplot::get_legend(p1)

pp1 <- cowplot::plot_grid(p1 + theme(legend.position = "none", axis.title.x = element_blank()), 
                          p2 + theme(legend.position = "none", axis.title.x = element_blank()),
                          sex_legend, align = "v", labels = c("A","B",""),
                          nrow = 1, rel_widths =  c(4,4,1))
cowplot::ggdraw( cowplot::add_sub(pp1, "length of genetic map (cM) / fundamental number", size = 11) )
ggsave("figures/other_species_interf_vs_fundamental_number.pdf", width = 7, height = 3.5)
