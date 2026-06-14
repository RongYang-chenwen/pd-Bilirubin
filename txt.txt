###############################################################################
# Title: Serum Total Bilirubin and All-Cause Mortality in Parkinson's Disease
#        NHANES 2005-2018 with IPW/PSM, Negative Control, Competing Risks
# Author: [Your Name]
# Date:   2026-06-14
# Description: Full analytical pipeline for the manuscript.
###############################################################################

# ===========================================================================
# 0. Environment setup
# ===========================================================================
required_packages <- c(
  "haven", "dplyr", "tidyr", "readr", "ggplot2", "survival", "survey",
  "WeightIt", "MatchIt", "cobalt", "mice", "rms", "survminer", "gtsummary",
  "patchwork", "EValue", "cmprsk", "gridExtra", "grid"
)

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
invisible(sapply(required_packages, install_if_missing))

library(haven)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(survival)
library(survey)
library(WeightIt)
library(MatchIt)
library(cobalt)
library(mice)
library(rms)
library(survminer)
library(gtsummary)
library(patchwork)
library(EValue)
library(cmprsk)
library(gridExtra)
library(grid)

# Set working directory to the folder containing all data files
setwd("D:/R/NHANES_PD")

# ===========================================================================
# 1. Read NHANES XPT files (cycles D through J)
# ===========================================================================
cycles <- c("D", "E", "F", "G", "H", "I", "J")

for (cyc in cycles) {
  assign(paste0("DEMO_", cyc), read_xpt(paste0("DEMO_", cyc, ".XPT")))
  assign(paste0("BIOPRO_", cyc), read_xpt(paste0("BIOPRO_", cyc, ".XPT")))
  assign(paste0("MCQ_", cyc), read_xpt(paste0("MCQ_", cyc, ".XPT")))
  assign(paste0("RXQ_RX_", cyc), read_xpt(paste0("RXQ_RX_", cyc, ".XPT")))
  assign(paste0("SMQ_", cyc), read_xpt(paste0("SMQ_", cyc, ".XPT")))
  assign(paste0("ALQ_", cyc), read_xpt(paste0("ALQ_", cyc, ".XPT")))
  assign(paste0("PAQ_", cyc), read_xpt(paste0("PAQ_", cyc, ".XPT")))
  assign(paste0("BMX_", cyc), read_xpt(paste0("BMX_", cyc, ".XPT")))
  assign(paste0("BPQ_", cyc), read_xpt(paste0("BPQ_", cyc, ".XPT")))
  assign(paste0("DIQ_", cyc), read_xpt(paste0("DIQ_", cyc, ".XPT")))
  assign(paste0("CDQ_", cyc), read_xpt(paste0("CDQ_", cyc, ".XPT")))
  assign(paste0("HSQ_", cyc), read_xpt(paste0("HSQ_", cyc, ".XPT")))
  assign(paste0("GLU_", cyc), read_xpt(paste0("GLU_", cyc, ".XPT")))
  assign(paste0("GHB_", cyc), read_xpt(paste0("GHB_", cyc, ".XPT")))
}

# ===========================================================================
# 2. Read mortality .dat files (fixed-width format)
# ===========================================================================
read_mort_nhanes <- function(file) {
  dsn <- read_fwf(
    file = file,
    col_types = "ciiiiiiiddii",
    fwf_cols(
      publicid     = c(1, 14),
      eligstat     = c(15, 15),
      mortstat     = c(16, 16),
      ucod_leading = c(17, 19),
      diabetes     = c(20, 20),
      hyperten     = c(21, 21),
      dodqtr       = c(22, 22),
      dodyear      = c(23, 26),
      wgt_new      = c(27, 34),
      sa_wgt_new   = c(35, 42),
      permth_int   = c(43, 45),
      permth_exm   = c(46, 48)
    ),
    na = "."
  )
  dsn$SEQN <- as.numeric(substr(dsn$publicid, 1, 5))
  dsn %>% select(SEQN, mortstat, ucod_leading, permth_int, permth_exm)
}

mort_files <- c(
  D = "NHANES_2005_2006_MORT_2019_PUBLIC.dat",
  E = "NHANES_2007_2008_MORT_2019_PUBLIC.dat",
  F = "NHANES_2009_2010_MORT_2019_PUBLIC.dat",
  G = "NHANES_2011_2012_MORT_2019_PUBLIC.dat",
  H = "NHANES_2013_2014_MORT_2019_PUBLIC.dat",
  I = "NHANES_2015_2016_MORT_2019_PUBLIC.dat",
  J = "NHANES_2017_2018_MORT_2019_PUBLIC.dat"
)
mort_all <- bind_rows(lapply(mort_files, function(f) read_mort_nhanes(f)))
mort_all <- mort_all %>%
  mutate(death     = ifelse(mortstat == 1, 1, 0),
         fu_months = permth_exm)

# ===========================================================================
# 3. Merge demographic and biochemistry, identify PD patients
# ===========================================================================
cohort_all <- bind_rows(lapply(cycles, function(cyc) {
  demo <- get(paste0("DEMO_", cyc))
  bio  <- get(paste0("BIOPRO_", cyc))
  left_join(
    demo %>% select(SEQN, any_of(c("SDDSRVYR", "RIDSTATR", "RIDAGEYR", 
                                   "RIAGENDR", "RIDRETH1", "DMDEDUC2", "DMDEDUC"))),
    bio  %>% select(SEQN, any_of(c("LBXSTB", "LBDSTBSI", "LBXALT", "LBDALT",
                                   "LBXAST", "LBDAST", "LBXSCR", "LBDSCR",
                                   "LBXALB", "LBDALB", "LBXCRP", "LBDCRP"))),
    by = "SEQN"
  ) %>% mutate(cycle = cyc)
}))

pd_keywords <- c("levodopa", "carbidopa", "sinemet", "stalevo", "madopar",
                 "ropinirole", "pramipexole", "rotigotine", "apomorphine",
                 "selegiline", "rasagiline", "entacapone", "tolcapone",
                 "safinamide", "istradefylline")
pd_ids <- unique(unlist(lapply(cycles, function(cyc) {
  rx <- get(paste0("RXQ_RX_", cyc))
  drug_col <- if ("RXD240B" %in% names(rx)) "RXD240B" else "RXDDRUG"
  if (drug_col %in% names(rx)) {
    rx %>% filter(grepl(paste(pd_keywords, collapse = "|"), 
                        !!sym(drug_col), ignore.case = TRUE)) %>% pull(SEQN)
  } else NULL
})))
cohort_all$pd_patient <- ifelse(cohort_all$SEQN %in% pd_ids, 1, 0)

# Link mortality
cohort_all <- left_join(cohort_all, mort_all, by = "SEQN")

# Final PD cohort (age ≥ 40, complete bilirubin and mortality)
pd_final_ext <- cohort_all %>%
  filter(pd_patient == 1, RIDAGEYR >= 40, !is.na(LBXSTB), !is.na(death))

# ===========================================================================
# 4. Covariate extraction from questionnaires
# ===========================================================================
extract_smq <- function(cyc) {
  smq <- get(paste0("SMQ_", cyc))
  if ("SMQ020" %in% names(smq)) smq %>% select(SEQN, SMQ020) %>% mutate(smoke_ever = ifelse(SMQ020 == 1, 1, 0))
  else if ("SMD030" %in% names(smq)) smq %>% select(SEQN, SMD030) %>% mutate(smoke_ever = ifelse(SMD030 > 0, 1, 0))
  else smq %>% select(SEQN) %>% mutate(smoke_ever = NA)
}
smq_all <- bind_rows(lapply(cycles, extract_smq)) %>% distinct(SEQN, .keep_all = TRUE)

extract_alq <- function(cyc) {
  alq <- get(paste0("ALQ_", cyc))
  if ("ALQ120Q" %in% names(alq)) alq %>% select(SEQN, ALQ120Q) %>% rename(alc_days = ALQ120Q)
  else if ("ALQ130" %in% names(alq)) alq %>% select(SEQN, ALQ130) %>% rename(alc_days = ALQ130)
  else alq %>% select(SEQN) %>% mutate(alc_days = NA)
}
alq_all <- bind_rows(lapply(cycles, extract_alq)) %>% distinct(SEQN, .keep_all = TRUE)

bmx_all <- bind_rows(lapply(cycles, function(cyc) {
  bmx <- get(paste0("BMX_", cyc))
  bmx %>% select(SEQN, any_of(c("BMXBMI", "BMXWAIST")))
})) %>% distinct(SEQN, .keep_all = TRUE)

bpq_all <- bind_rows(lapply(cycles, function(cyc) {
  bpq <- get(paste0("BPQ_", cyc))
  bpq %>% select(SEQN, any_of("BPQ020")) %>% mutate(htn = ifelse(BPQ020 == 1, 1, 0))
})) %>% distinct(SEQN, .keep_all = TRUE)

diq_all <- bind_rows(lapply(cycles, function(cyc) {
  diq <- get(paste0("DIQ_", cyc))
  diq %>% select(SEQN, any_of("DIQ010")) %>% mutate(dm = ifelse(DIQ010 == 1, 1, 0))
})) %>% distinct(SEQN, .keep_all = TRUE)

cdq_all <- bind_rows(lapply(cycles, function(cyc) {
  cdq <- get(paste0("CDQ_", cyc))
  cdq %>% select(SEQN, any_of(c("CDQ001", "CDQ010"))) %>% 
    mutate(chd = ifelse(CDQ001 == 1 | CDQ010 == 1, 1, 0))
})) %>% distinct(SEQN, .keep_all = TRUE)

pd_final_ext <- pd_final_ext %>%
  left_join(smq_all, by = "SEQN") %>%
  left_join(alq_all, by = "SEQN") %>%
  left_join(bmx_all, by = "SEQN") %>%
  left_join(bpq_all, by = "SEQN") %>%
  left_join(diq_all, by = "SEQN") %>%
  left_join(cdq_all, by = "SEQN")

# ===========================================================================
# 5. Multiple imputation
# ===========================================================================
pd_clean <- pd_final_ext %>%
  select(SEQN, RIDAGEYR, RIAGENDR, RIDRETH1, DMDEDUC2,
         LBXSTB, LBXSCR, smoke_ever, alc_days, BMXBMI, BMXWAIST,
         htn, dm, chd, death, fu_months)
imp_vars <- pd_clean %>% select(-SEQN, -death, -fu_months)
set.seed(2024)
imp <- mice(imp_vars, m = 5, maxit = 10, printFlag = FALSE)
pd_imp <- complete(imp, 1)
pd_imp$death     <- pd_clean$death
pd_imp$fu_months <- pd_clean$fu_months
pd_imp$SEQN      <- pd_clean$SEQN

pd_imp <- pd_imp %>%
  mutate(tbil_binary = factor(ifelse(LBXSTB >= 0.9, "High", "Low_Medium"),
                              levels = c("Low_Medium", "High")))

# ===========================================================================
# 6. IPW and doubly robust Cox
# ===========================================================================
w_out <- weightit(
  tbil_binary ~ RIDAGEYR + RIAGENDR + RIDRETH1 + DMDEDUC2 +
    LBXSCR + smoke_ever + alc_days + BMXBMI + htn + dm + chd,
  data = pd_imp, method = "ps", estimand = "ATT"
)
pd_imp$weights <- w_out$weights
design <- svydesign(ids = ~SEQN, weights = ~weights, data = pd_imp)
cox_wt <- svycoxph(Surv(fu_months, death) ~ tbil_binary + DMDEDUC2 + LBXSCR,
                   design = design)
(hr_ipw <- exp(coef(cox_wt)["tbil_binaryHigh"]))
(ci_ipw <- exp(confint(cox_wt)["tbil_binaryHigh", ]))

# ===========================================================================
# 7. PSM sensitivity analysis
# ===========================================================================
m_out <- matchit(
  tbil_binary ~ RIDAGEYR + RIAGENDR + RIDRETH1 + DMDEDUC2 +
    LBXSCR + smoke_ever + alc_days + BMXBMI + htn + dm + chd,
  data = pd_imp, method = "nearest", ratio = 1, caliper = 0.2, replace = FALSE
)
pd_match <- match.data(m_out, weights = "match_weights")
cox_match <- coxph(Surv(fu_months, death) ~ tbil_binary, data = pd_match)
(hr_psm <- exp(coef(cox_match)["tbil_binaryHigh"]))
(ci_psm <- exp(confint(cox_match)["tbil_binaryHigh", ]))

# ===========================================================================
# 8. Negative control (cancer mortality)
# ===========================================================================
pd_imp <- pd_imp %>%
  left_join(mort_all %>% select(SEQN, ucod_leading), by = "SEQN") %>%
  mutate(cancer_death = ifelse(ucod_leading == 2 & death == 1, 1, 0))
design_nc <- svydesign(ids = ~SEQN, weights = ~weights, data = pd_imp)
cox_nc <- svycoxph(Surv(fu_months, cancer_death) ~ tbil_binary + DMDEDUC2 + LBXSCR,
                   design = design_nc)
(hr_nc <- exp(coef(cox_nc)["tbil_binaryHigh"]))
(ci_nc <- exp(confint(cox_nc)["tbil_binaryHigh", ]))

# ===========================================================================
# 9. E-value
# ===========================================================================
e_result <- evalues.HR(est = hr_ipw, lo = ci_ipw[1], hi = ci_ipw[2])
cat("E-value point:", e_result[1, "point"], "\nE-value CI:", e_result[1, "lower"], "\n")

# ===========================================================================
# 10. Competing risks (cause-specific Cox for CV death)
# ===========================================================================
pd_imp <- pd_imp %>%
  mutate(cv_death = ifelse(ucod_leading == 1 & death == 1, 1, 0),
         event_type = case_when(cv_death == 1 ~ 1,
                                death == 1 & cv_death != 1 ~ 2,
                                TRUE ~ 0),
         event_type = factor(event_type, 0:2, labels = c("Alive", "CV death", "Non-CV death")))
cox_cv <- coxph(Surv(fu_months, event_type == "CV death") ~ tbil_binary + DMDEDUC2 + LBXSCR,
                data = pd_imp)
(hr_cv <- exp(coef(cox_cv)["tbil_binaryHigh"]))
(ci_cv <- exp(confint(cox_cv)["tbil_binaryHigh", ]))

# ===========================================================================
# 11. Post-hoc power analysis
# ===========================================================================
power_cox <- function(HR, p = 0.5, events = 91, alpha = 0.05) {
  za <- qnorm(1 - alpha/2)
  ncp <- sqrt(events * p * (1 - p)) * abs(log(HR))
  pnorm(ncp - za) + pnorm(-ncp - za)
}
hr_seq <- seq(0.3, 3, 0.01)
powers <- sapply(hr_seq, power_cox)
hr80 <- hr_seq[which.min(abs(powers - 0.80))]
cat(sprintf("80%% power to detect HR ≤ %.2f or HR ≥ %.2f\n", hr80, 1/hr80))

# ===========================================================================
# 12. Figures and tables
# ===========================================================================
# Figure 1: Flowchart
# ... (insert Figure 1 code here)
# Figure 2: IPW-KM
# ... (insert Figure 2 code)
# Figure 3: RCS dose-response
# ... (insert Figure 3 code)
# Figure 4: CDC WONDER trend
# ... (insert Figure 4 code)
# Figure 5: Combined forest plot
# ... (insert Figure 5 code)
# Supplementary figures
# ... (S1 love plot, S2 PS distribution, S3 power curve, S4 multivariable forest)
# Tables
# ... (Table 1, Table 2, Supplementary Tables S1, S2)

# ===========================================================================
# 13. Session info
# ===========================================================================
sessionInfo()