source(file.path(here::here(), "0-config.R"))
#Load R object
R21_sample_list_ant = readRDS(file = file.path(here::here(), "1-analysis/antibiotics/R21_sample_list_ant.rds"))
#
R21_sample_list_ant %>% filter(area == "rural") %>% select(antibiotics_cat2, tr, Age_group, ) %>% table()
R21_sample_list_ant %>% filter(area == "urban") %>% select(antibiotics_cat2, tr, Age_group, ) %>% table()

#
fisher_by_age2= R21_sample_list_ant %>%
  filter(!is.na(antibiotics_cat2), antibiotics_cat2 != "Don't know") %>%
  group_by(area, Age_group) %>%
  group_modify(~ {
    tab = table(droplevels(.x$antibiotics_cat2), .x$tr)
    tibble(n = sum(tab),
           fisher.p.value = fisher.test(tab)$p.value)
  }) %>%
  group_by(area) %>%
  mutate(fisher.p.adj = p.adjust(fisher.p.value, method = "BH")) %>%
  ungroup()

fisher_by_age2

# Odds ratio between household distance and treatment type on strain sharing and strain sharing between age groups
#Load data
load(file.path(here::here(), "data/all.ML.networks.RData"))
R21_sample_list.rural = readRDS(file.path(here::here(), "data/R21_sample_list.rural.rds"))
R21_sample_list.urban = readRDS(file.path(here::here(), "data/R21_sample_list.urban.rds"))
urban.all.pairs = readRDS(file.path(here::here(), "data/urban.all.pairs.rds"))
rural.all.pairs = readRDS(file.path(here::here(), "data/rural.all.pairs.rds"))

# Add Age_group information
urban.all.pairs[,"sample1_Age_group"] = R21_sample_list.urban[match(urban.all.pairs$sample1, R21_sample_list.urban$sample_id), c("Age_group")] 
urban.all.pairs[,"sample2_Age_group"] = R21_sample_list.urban[match(urban.all.pairs$sample2, R21_sample_list.urban$sample_id), "Age_group"]
rural.all.pairs[,"sample1_Age_group"] = R21_sample_list.rural[match(rural.all.pairs$sample1, R21_sample_list.rural$sample_id), c("Age_group")] 
rural.all.pairs[,"sample2_Age_group"] = R21_sample_list.rural[match(rural.all.pairs$sample2, R21_sample_list.rural$sample_id), "Age_group"]

# Add sorted Age group pair information
urban.all.pairs <- urban.all.pairs %>%
  rowwise() %>%
  mutate(Age_group_pair = paste(sort(c(sample1_Age_group, sample2_Age_group)), collapse = "—")) %>%
  ungroup()

rural.all.pairs <- rural.all.pairs %>%
  rowwise() %>%
  mutate(Age_group_pair = paste(sort(c(sample1_Age_group, sample2_Age_group)), collapse = "—")) %>%
  ungroup()

urban.all.pairs.tran = urban.all.pairs %>% filter(HH_type == "Between" & tr_type != "Different") %>% mutate(all.log = ifelse(All.share == "Yes", 1, 0), comm.log = ifelse(commensal.share == "Yes", 1, 0), noncomm.log = ifelse(non_commensal.share == "Yes", 1, 0))
rural.all.pairs.tran = rural.all.pairs %>% filter(HH_type == "Between" & tr_type != "Different") %>% mutate(all.log = ifelse(All.share == "Yes", 1, 0), comm.log = ifelse(commensal.share == "Yes", 1, 0), noncomm.log = ifelse(non_commensal.share == "Yes", 1, 0))
# scailing distances
urban.all.pairs.tran$dist_tran = urban.all.pairs.tran$distance %>% scale()
rural.all.pairs.tran$dist_tran = rural.all.pairs.tran$distance %>% scale()

# Add antibiotics use information
one_month_list = R21_sample_list_ant %>% filter(antibiotics_cat2 == "<= 1 months") %>% pull(sample_id)
urban.all.pairs.tran = urban.all.pairs.tran %>% mutate(antibiotics_use = ifelse(sample1 %in% one_month_list & sample2 %in% one_month_list, "Both <= 1 months", "Others")) 
rural.all.pairs.tran = rural.all.pairs.tran %>% mutate(antibiotics_use = ifelse(sample1 %in% one_month_list & sample2 %in% one_month_list, "Both <= 1 months", "Others")) 

urban.all.pairs.tran$antibiotics_use = factor(urban.all.pairs.tran$antibiotics_use, levels = c("Others", "Both <= 1 months"))
rural.all.pairs.tran$antibiotics_use = factor(rural.all.pairs.tran$antibiotics_use, levels = c("Others", "Both <= 1 months"))

# Urban
model1 <- glm(all.log ~  tr_type + antibiotics_use + dist_tran, data = urban.all.pairs.tran, family = binomial)
model2 <- glm(comm.log ~  tr_type + antibiotics_use + dist_tran, data = urban.all.pairs.tran, family = binomial)
model3 <- glm(noncomm.log ~  tr_type + antibiotics_use + dist_tran, data = urban.all.pairs.tran, family = binomial)

# Rural
model4 <- glm(all.log ~ tr_type + antibiotics_use + dist_tran, data = rural.all.pairs.tran, family = binomial)
model5 <- glm(comm.log ~ tr_type + antibiotics_use + dist_tran, data = rural.all.pairs.tran, family = binomial)
model6 <- glm(noncomm.log ~ tr_type + antibiotics_use + dist_tran, data = rural.all.pairs.tran, family = binomial)

get_Odds_ratio_conf = function(model, a1 = "urban", t1 = "All"){
  # Get confidence intervals
  confint_model <- confint(model)
  
  # Exponentiate the coefficients and confidence intervals
  odds_ratios <- exp(coef(model))
  conf_intervals <- exp(confint_model)
  
  # Combine the odds ratios and confidence intervals in a table
  results <- cbind(odds_ratios, conf_intervals)  %>% as.data.frame()
  colnames(results) <- c("Odds_Ratio", "Lower_CI", "Upper_CI")
  results$var = rownames(results)
  results = results[rownames(results) != "(Intercept)",]
  results$area = a1
  results$target= t1
  rownames(results) <- NULL # remove row names
  return(results)
}

# Get OR for all data
urban.all.OR = get_Odds_ratio_conf(model = model1, a1 = "urban", t1 = "All")
urban.comm.OR = get_Odds_ratio_conf(model = model2, a1 = "urban", t1 = "comm")
urban.noncomm.OR = get_Odds_ratio_conf(model = model3, a1 = "urban", t1 = "noncomm")

rural.all.OR = get_Odds_ratio_conf(model = model4, a1 = "rural", t1 = "All")
rural.comm.OR = get_Odds_ratio_conf(model = model5, a1 = "rural", t1 = "comm")
rural.noncomm.OR = get_Odds_ratio_conf(model = model6, a1 = "rural", t1 = "noncomm")
# Combine data
all.OR = rbind(urban.all.OR, urban.comm.OR, urban.noncomm.OR, rural.all.OR, rural.comm.OR, rural.noncomm.OR)

all.OR$var = factor(all.OR$var, levels = c("antibiotics_useBoth <= 1 months", "dist_tran" , "tr_typeWater"), labels = c("< 1 months antibiotic use", "Household distance", "Water treatment"))

all.OR$area = factor(all.OR$area, levels = c("rural", "urban"), labels = c("WASH B study","Nairobi study"))

all.OR.original = readRDS(file = file.path(here::here(), "1-analysis/antibiotics/all.OR.rds"))

all.OR.original$area = factor(all.OR.original$area, levels = c("rural", "urban"), labels = c("WASH B study","Nairobi study"))
all.OR.original$type = "Original"
all.OR$type = "Antibiotics_controlled"

all.OR.compare = rbind(all.OR.original, all.OR)

all.OR.fig = 
  ggplot(all.OR.compare %>% filter(var != "< 1 months antibiotic use"), aes(x = Odds_Ratio, y = var, color = type)) +
  geom_point(size = 3, position = position_dodge(width = 0.5, orientation = "y")) +  # Add points for odds ratios
  geom_errorbar(aes(xmin = Lower_CI, xmax = Upper_CI), width = 0.2, orientation = "y",
                position = position_dodge(width = 0.5, orientation = "y")) +  # Add error bars
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray") +  # Add vertical reference line
  facet_grid(target~area) +
  theme_bw() +
  labs(
    title = "Odds Ratios of strain-sharing between households",
    x = "Odds Ratio",
    y = ""
  ) +
  #theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

ggsave(file.path(here::here(),"1-analysis/antibiotics/all.OR.fig.pdf"), dpi = 300, scale = 0.3, width = 600, height = 400, units = "mm", plot = all.OR.fig)


