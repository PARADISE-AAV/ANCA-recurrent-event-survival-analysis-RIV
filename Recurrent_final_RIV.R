library(survival)
library(survminer)
install.packages('fuzzyjoin')
install.packages('textclean')
##import data

data<-read.csv("C:/Users/georgea1/OneDrive - Trinity College Dublin/Angel George/Chap1. ANCA question/ANCA 2026/June 2026/ANCA_recurrent_RIV_for_R_codes_01_8_2026.csv")
data
library(gtsummary)
d <- data %>% select(gender,ancaSpec,small_vessel_vas_anca,anca_status,ancaswitch,kidney_function_status,imputed_treatment_status,Induction_Treatment,Organ_Involvement,Age_at_encounter,Rituximab_on_off,Event)
d
tab_2<-tbl_summary(d,by='ancaswitch')%>% 
  add_p()
tab_2
gt::gtsave(as_gt(tab_2),file="Coxdemographic_table_04_10_2025.docx")

##Univariate analysis:

##Gender
gender=coxph(Surv(Time_GAP1,Time_stop_GAP,Event)~gender+cluster(RKD.ID)+strata(Strata),data = data)
summary(gender)

gender=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~gender+cluster(RKD.ID)+strata(Strata),data = data)
summary(gender)

#Age at diagnosis
age=coxph(Surv(Time_GAP1,Time_stop_GAP,Event)~ageAtDiagnosis+cluster(RKD.ID)+strata(Strata),data = data)
age

age=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~ageAtDiagnosis+cluster(RKD.ID)+strata(Strata),data = data)
age
#summary(age)
## Age at encounter
age1=coxph(Surv(Time_GAP1,Time_stop_GAP,Event)~Age_Encounters+cluster(RKD.ID)+strata(Strata),data = data)
summary(age1)

##ANCA subtype
data$small_vessel_vas_anca<- factor(data$small_vessel_vas_anca,levels = c('Microscopic polyangiitis (including renal limited vasculitis) - ORPHA:727','Granulomatosis with polyangiitis (Wegener) - Orpha:900'))
type=coxph(Surv(Time_GAP1,Time_stop_GAP,Event)~small_vessel_vas_anca+cluster(RKD.ID)+strata(Strata),data = data)
summary(type)

data$small_vessel_vas_anca<- factor(data$small_vessel_vas_anca,levels = c('Microscopic polyangiitis (including renal limited vasculitis) - ORPHA:727','Granulomatosis with polyangiitis (Wegener) - Orpha:900'))
type=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~small_vessel_vas_anca+cluster(RKD.ID)+strata(Strata),data = data)
summary(type)
## Age at encounter
age1=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~Age_Encounters+cluster(RKD.ID)+strata(Strata),data = data)
summary(age1)

##ANCA Specificity

data$ancaSpec<- factor(data$ancaSpec,levels = c('MPO','PR3'))
type=coxph(Surv(Time_GAP1,Time_stop_GAP,Event)~ancaSpec+cluster(RKD.ID)+strata(Strata),data = data)
summary(type)
data$ancaSpec<- factor(data$ancaSpec,levels = c('MPO','PR3'))
type1=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~ancaSpec+cluster(RKD.ID)+strata(Strata),data = data)
summary(type1)

## Treatment
data$imputed_treatment_status<- factor(data$imputed_treatment_status,levels = c('On Treatment','Off Treatment','Prednisolone<=10','Treatment Status Unknown'))
treat=coxph(Surv(Time_GAP1,Time_stop_GAP,Event)~imputed_treatment_status+cluster(RKD.ID)+strata(Strata),data = data)
summary(treat)

data$imputed_treatment_status<- factor(data$imputed_treatment_status,levels = c('On Treatment','Off Treatment','Prednisolone<=10','Treatment Status Unknown'))
treat=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~imputed_treatment_status+cluster(RKD.ID)+strata(Strata),data = data)
summary(treat)
## Induction
data$Induction_treatment<- factor(data$Induction_treatment, levels = c('Cyclophosphamide','Other','Rituximab'))
treat=coxph(Surv(Time_GAP1, Time_stop_GAP,Event)~Induction_treatment+cluster(RKD.ID)+strata(Strata),data = data)
summary(treat)


switch_TT1 <- coxph(
  Surv(Time_Start_TT, Time_stop_TT, Event) ~ Induction_Treatment + 
    cluster(RKD.ID) + strata(Strata),
  data = data
)

summary(switch_TT1)

#maintenance
data$Maintenance_treatment<- factor(data$Maintenance_treatment, levels = c('AZA','RTX','Other',''))
main=coxph(Surv(Time_Start_TT, Time_stop_TT,Event)~Maintenance_treatment+cluster(RKD.ID)+strata(Strata),data = data)
summary(main)

data$Maintenance_treatment<- factor(data$Maintenance_treatment, levels = c('AZA','RTX','Other',''))
main=coxph(Surv(Time_GAP1,Time_stop_GAP,Event)~Maintenance_treatment+cluster(RKD.ID)+strata(Strata),data = data)
summary(main)
##Organ Status
data$affectedOrgan_Renal<- factor(data$affectedOrgan_Renal, levels = c('Unchecked',"Checked"))
Organ=coxph(Surv(Time_GAP1,Time_stop_GAP,Event)~affectedOrgan_Renal+cluster(RKD.ID)+strata(Strata),data = data)
summary(Organ)

data$affectedOrgan_Renal<- factor(data$affectedOrgan_Renal, levels = c('Unchecked',"Checked"))
Organ=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~affectedOrgan_Renal+cluster(RKD.ID)+strata(Strata),data = data)
summary(Organ)
##ANCA_Switch
data$ancaswitch<- factor(data$ancaswitch, levels = c('Neg-Neg Switch','Pos-Pos Switch',"Pos-Neg Switch",'Neg-Pos Switch','Relapse','Switch Status Unknown'))
switch=coxph(Surv(Time_GAP1, Time_stop_GAP,Event)~ancaswitch+cluster(RKD.ID)+strata(Strata),data = data)
summary(switch)
data$ancaswitch<- factor(data$ancaswitch, levels = c('Neg-Neg Switch','Pos-Pos Switch',"Pos-Neg Switch",'Neg-Pos Switch','Relapse','Switch Status Unknown'))
switch=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~ancaswitch+cluster(RKD.ID)+strata(Strata),data = data)
summary(switch)
##cumulative ITIS
itis=coxph(Surv(Time_GAP1, Time_stop_GAP, Event) ~ 
             Cumulative_ISI_score_adjusted_round_2+ strata(Strata), 
      data = data, cluster = RKD.ID)

summary(itis)


switch_TT <- coxph(
  Surv(Time_Start_TT, Time_stop_TT, Event) ~ ancaswitch + 
    cluster(RKD.ID) + strata(Strata),
  data = data
)

summary(switch_TT)


## ANCA ELISA_1
level1_1=coxph(Surv(Time_stop_GAP2-Time_GAP1,Event)~ANCA_level_1+cluster(RKD.ID)+strata(Strata),data = data)
summary(level1_1)
drop1(level1_1)
##ANCA_ELISA
level1=coxph(Surv(Time_stop_GAP2-Time_GAP1,Event)~ANCA_level+cluster(RKD.ID)+strata(Strata),data = data)
summary(level1)
##ANCA IF_1
data$ANCAIF_nw<- factor(data$ANCAIF_nw, levels = c("Not tested","Atypical","C","P",'Negative'))
IF_1=coxph(Surv(Time_stop_GAP2-Time_GAP1,Event)~ANCAIF_nw+cluster(RKD.ID)+strata(Strata),data = data)
summary(IF_1)

##ANCA_IF
data$ANCAIF_nw<- factor(data$ANCAIF_nw, levels=c('Negative',"C","P",'Atypical'))
IF1=coxph(Surv(Time_stop_GAP2-Time_GAP1,Event)~ANCAIF_nw+cluster(RKD.ID)+strata(Strata),data = data)
summary(IF1)
##ANCA_Status_1

status_1=coxph(Surv(Time_gap,Event)~ANCA_Status_1+cluster(RKD.ID)+strata(Strata),data = data)
summary(status_1)
##ANCA_status
data$anca_status<- factor(data$anca_status, levels = c("ANCA Negative",'ANCA Positive','ANCA Status Unknown'))
status1=coxph(Surv(Time_GAP1, Time_stop_GAP,Event)~anca_status+cluster(RKD.ID)+strata(Strata),data = data)
summary(status1)
data$anca_status<- factor(data$anca_status, levels = c("ANCA Negative",'ANCA Positive','ANCA Status Unknown'))
status1=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~anca_status+cluster(RKD.ID)+strata(Strata),data = data)
summary(status1)
##Vasculitic Status
data$Vasculitic_status<- factor(data$Vasculitic_status, levels = c('Non Vasculitic',"Vasculitic"))
Vasculitic=coxph(Surv(Time_stop_GAP-Time_Start_GAP,Event)~Vasculitic_status+cluster(RKD.ID)+strata(Strata),data = data)
summary(Vasculitic)

##RTX_on_off
data$RTX_on_off<- factor(data$RTX_on_off, levels = c('On RTX',"Off RTX"))
RTX_on_off=coxph(Surv(Time_GAP1, Time_stop_GAP,Event)~RTX_on_off+cluster(RKD.ID)+strata(Strata),data = data)
summary(RTX_on_off)
data$RTX_on_off1<- factor(data$RTX_on_off, levels = c('On RTX',"Off RTX"))
RTX_on_off1=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~RTX_on_off+cluster(RKD.ID)+strata(Strata),data = data)
summary(RTX_on_off1)

##kidney function
data$kidney_function_status<- factor(data$kidney_function_status, levels = c('On dialysis or CKD5','Transplant','Functioning native kidneys'))
kidney_function_status=coxph(Surv(Time_GAP1,Time_stop_GAP2,Event)~kidney_function_status+cluster(RKD.ID)+strata(Strata),data = data)
summary(kidney_function_status)
data$kidney_function_status<- factor(data$kidney_function_status, levels = c('On dialysis or CKD5','Transplant','Functioning native kidneys'))
kidney_function_status=coxph(Surv(Time_Start_TT,Time_stop_TT,Event)~kidney_function_status+cluster(RKD.ID)+strata(Strata),data = data)
summary(kidney_function_status)

## ANCA Switch Strata wise result
data$kidney_involvment_diagnosisl<- factor(data$kidney_involvment_diagnosis, levels = c('Unchecked',"Checked"))
#data$Induction_treatment<- factor(data$Induction_treatment, levels = c('Cyclophosphamide','Other','Rituximab'))
data$Maintenance_treatment<- factor(data$Maintenance_treatment, levels = c('AZA','RTX','Other',''))
data$ancaSpec<- factor(data$ancaSpec,levels = c('MPO','PR3'))
data$ancaswitch<- factor(data$ancaswitch, levels = c('Neg-Neg Switch','Pos-Pos Switch',"Pos-Neg Switch",'Neg-Pos Switch','Relapse','Switch Status Unknown'))
data$imputed_treatment_status<- factor(data$imputed_treatment_status,levels = c('On Treatment','Off Treatment','Prednisolone<=10','Treatment Status Unknown'))
data$kidney_function_status<- factor(data$kidney_function_status, levels = c('On dialysis or CKD5','Functioning native kidneys','Transplant'))
data$Maintenance_treatment<- factor(data$Maintenance_treatment, levels = c('Rituximab','Azathioprine','Other'))
#data$Vasculitic_status<- factor(data$Vasculitic_status, levels = c('Non Vasculitic',"Vasculitic",))
data$small_vessel_vas_anca<- factor(data$small_vessel_vas_anca,levels = c('Microscopic polyangiitis (including renal limited vasculitis) - ORPHA:727','Granulomatosis with polyangiitis (Wegener) - Orpha:900'))
data$RTX_on_off<- factor(data$RTX_on_off, levels = c('On RTX',"Off RTX"))
data$affectedOrgan_Renal<- factor(data$affectedOrgan_Renal, levels = c('Unchecked',"Checked"))

data$Strata_grouped <- ifelse(data$Strata >= 3, "3+", as.character(data$Strata))
data$Strata_grouped <- factor(data$Strata_grouped, levels = c("1", "2", "3+"))

# Set reference categories
data$ancaSpec <- relevel(
  factor(data$ancaSpec),
  ref = "MPO"
)

data$ancaswitch <- relevel(
  factor(data$ancaswitch),
  ref = "Neg-Neg Switch"
)

data$imputed_treatment_status <- relevel(
  factor(data$imputed_treatment_status),
  ref = "On Treatment"
)

data$kidney_function_status <- relevel(
  factor(data$kidney_function_status),
  ref = "On dialysis or CKD5"
)


# ============================================================
# PWP model stratified by grouped relapse number
# Same covariates as final PWP-TT and PWP-GAP models
# ============================================================

switch1 <- coxph(
  Surv(Time_GAP1, Time_stop_GAP, Event) ~
    strata(Strata_grouped) / (
      Age_Encounters +
        ancaSpec +
        ancaswitch +
        imputed_treatment_status +
        kidney_function_status
    ) +
    cluster(RKD.ID),
  data = data
)

c <- summary(switch1)


print(c)
library(survival)
library(dplyr)
library(stringr)
library(openxlsx)


# ============================================================
# 1. FIT STRATUM-SPECIFIC PWP GAP-TIME MODEL
# ============================================================

switch1 <- coxph(
  Surv(
    Time_GAP1,
    Time_stop_GAP,
    Event
  ) ~
    strata(Strata_grouped) / (
      ancaSpec +
        imputed_treatment_status +
        ancaswitch +
        affectedOrgan_Renal +
        RTX_on_off +
        kidney_function_status
    ) +
    cluster(RKD.ID),
  data = data
)

model_summary <- summary(
  switch1
)

print(model_summary)

### Sensitivity analysis: without treatment

switch1 <- coxph(
  Surv(
    Time_GAP1,
    Time_stop_GAP,
    Event
  ) ~
    strata(Strata_grouped) / (
      ancaSpec +
        ancaswitch +
        affectedOrgan_Renal +
        RTX_on_off +
        kidney_function_status
    ) +
    cluster(RKD.ID),
  data = data
)

model_summary <- summary(
  switch1
)

print(model_summary)


# ============================================================
# 2. EXTRACT COEFFICIENTS AND CONFIDENCE INTERVALS
# ============================================================

coefficient_table <- as.data.frame(
  model_summary$coefficients
)

confidence_table <- as.data.frame(
  model_summary$conf.int
)

coefficient_table$term <- rownames(
  coefficient_table
)

confidence_table$term <- rownames(
  confidence_table
)


results <- coefficient_table %>%
  left_join(
    confidence_table %>%
      select(
        term,
        `exp(coef)`,
        `lower .95`,
        `upper .95`
      ),
    by = "term",
    suffix = c("", "_CI")
  )


# ============================================================
# 3. IDENTIFY STRATUM AND VARIABLE FROM MODEL TERM
# ============================================================

results <- results %>%
  mutate(
    Strata = str_extract(
      term,
      "(?<=strata\\(Strata_grouped\\)).*?(?=:)"
    ),
    
    Variable_raw = str_replace(
      term,
      "^strata\\(Strata_grouped\\).*?:",
      ""
    )
  )


# ============================================================
# 4. CREATE READABLE VARIABLE LABELS
# ============================================================

results <- results %>%
  mutate(
    Variable = case_when(
      
      Variable_raw == "ancaSpecPR3" ~
        "PR3",
      
      Variable_raw ==
        "imputed_treatment_statusOff Treatment" ~
        "Off treatment",
      
      Variable_raw ==
        "imputed_treatment_statusPrednisolone<=10" ~
        "Prednisolone ≤10 mg",
      
      Variable_raw ==
        "imputed_treatment_statusTreatment Status Unknown" ~
        "Treatment status unknown",
      
      Variable_raw ==
        "ancaswitchPos-Pos Switch" ~
        "Pos–Pos switch",
      
      Variable_raw ==
        "ancaswitchPos-Neg Switch" ~
        "Pos–Neg switch",
      
      Variable_raw ==
        "ancaswitchNeg-Pos Switch" ~
        "Neg–Pos switch",
      
      Variable_raw ==
        "ancaswitchRelapse" ~
        "Switch cannot be determined due to relapse",
      
      Variable_raw ==
        "ancaswitchSwitch Status Unknown" ~
        "Switch status unknown",
      
      Variable_raw ==
        "ancaswitchSwitch cannot be determined" ~
        "Switch cannot be determined",
      
      Variable_raw ==
        "affectedOrgan_RenalChecked" ~
        "Renal involvement",
      
      Variable_raw ==
        "RTX_on_offOff RTX" ~
        "Off rituximab",
      
      Variable_raw ==
        "kidney_function_statusFunctioning native kidneys" ~
        "Functioning native kidneys",
      
      Variable_raw ==
        "kidney_function_statusTransplant" ~
        "Kidney transplant",
      
      TRUE ~
        Variable_raw
    )
  )


# ============================================================
# 5. CREATE HR (P-VALUE, 95% CI)
# ============================================================

results <- results %>%
  mutate(
    HR = `exp(coef)`,
    
    lower_CI = `lower .95`,
    
    upper_CI = `upper .95`,
    
    p_value = `Pr(>|z|)`,
    
    p_text = case_when(
      is.na(p_value) ~
        "NA",
      
      p_value < 0.001 ~
        "<0.001",
      
      TRUE ~
        sprintf(
          "%.3f",
          p_value
        )
    ),
    
    HR_p_CI = case_when(
      is.na(HR) |
        is.na(lower_CI) |
        is.na(upper_CI) ~
        "Not estimable",
      
      !is.finite(HR) |
        !is.finite(lower_CI) |
        !is.finite(upper_CI) ~
        "Not estimable",
      
      TRUE ~
        paste0(
          sprintf("%.2f", HR),
          " (",
          p_text,
          ", ",
          sprintf("%.2f", lower_CI),
          "–",
          sprintf("%.2f", upper_CI),
          ")"
        )
    ),
    
    Significant = case_when(
      is.na(p_value) ~
        "Not estimable",
      
      p_value < 0.05 ~
        "Yes",
      
      TRUE ~
        "No"
    )
  )


# ============================================================
# 6. OPTIONAL: REMOVE RELAPSE-DERIVED SWITCH CATEGORY
#    FROM THE EXPORTED TABLES ONLY
#
# Comment out this section if you want it reported.
# ============================================================

results_for_export <- results %>%
  filter(
    Variable_raw != "ancaswitchRelapse"
  )


# ============================================================
# 7. SET VARIABLE DISPLAY ORDER
# ============================================================

variable_order <- c(
  "PR3",
  "Renal involvement",
  "Functioning native kidneys",
  "Kidney transplant",
  "Off treatment",
  "Prednisolone ≤10 mg",
  "Treatment status unknown",
  "Pos–Pos switch",
  "Pos–Neg switch",
  "Neg–Pos switch",
  "Switch status unknown",
  "Switch cannot be determined",
  "Off rituximab"
)


results_for_export <- results_for_export %>%
  mutate(
    Variable = factor(
      Variable,
      levels = variable_order
    )
  ) %>%
  arrange(
    Strata,
    Variable
  )


# ============================================================
# 8. CREATE ONE TABLE FOR EACH STRATUM
# ============================================================

strata_tables <- split(
  results_for_export,
  results_for_export$Strata
)


strata_tables <- lapply(
  strata_tables,
  function(df) {
    
    df %>%
      transmute(
        Variable = as.character(
          Variable
        ),
        
        `Adjusted HR (p-value, 95% CI)` =
          HR_p_CI,
        
        Significant =
          Significant,
        
        Beta = round(
          coef,
          4
        ),
        
        HR = round(
          HR,
          2
        ),
        
        `Lower 95% CI` = round(
          lower_CI,
          2
        ),
        
        `Upper 95% CI` = round(
          upper_CI,
          2
        ),
        
        `P-value` =
          p_text
      )
  }
)


# ============================================================
# 9. GIVE EACH WORKSHEET A READABLE NAME
# ============================================================

names(strata_tables) <- paste0(
  "Strata_",
  names(strata_tables)
)

# Excel worksheet names cannot contain certain characters
names(strata_tables) <- str_replace_all(
  names(strata_tables),
  "[\\\\/:*?\\[\\]]",
  "_"
)

# Excel worksheet names must be no longer than 31 characters
names(strata_tables) <- substr(
  names(strata_tables),
  1,
  31
)


# ============================================================
# 10. CREATE EXCEL WORKBOOK
# ============================================================

workbook <- createWorkbook()

header_style <- createStyle(
  textDecoration = "bold",
  halign = "center",
  valign = "center",
  border = "Bottom",
  wrapText = TRUE
)

significant_style <- createStyle(
  textDecoration = "bold"
)


for (
  sheet_name in names(strata_tables)
) {
  
  table_to_write <- strata_tables[
    [sheet_name]
  ]
  
  addWorksheet(
    workbook,
    sheetName = sheet_name
  )
  
  writeData(
    workbook,
    sheet = sheet_name,
    x = table_to_write,
    headerStyle = header_style,
    withFilter = TRUE
  )
  
  freezePane(
    workbook,
    sheet = sheet_name,
    firstRow = TRUE
  )
  
  setColWidths(
    workbook,
    sheet = sheet_name,
    cols = 1:ncol(table_to_write),
    widths = "auto"
  )
  
  setColWidths(
    workbook,
    sheet = sheet_name,
    cols = 1,
    widths = 35
  )
  
  setColWidths(
    workbook,
    sheet = sheet_name,
    cols = 2,
    widths = 30
  )
  
  # Bold rows with p < 0.05
  significant_rows <- which(
    table_to_write$Significant == "Yes"
  ) + 1
  
  if (
    length(significant_rows) > 0
  ) {
    
    addStyle(
      workbook,
      sheet = sheet_name,
      style = significant_style,
      rows = significant_rows,
      cols = 1:ncol(table_to_write),
      gridExpand = TRUE,
      stack = TRUE
    )
  }
}


# ============================================================
# 11. ADD A COMBINED RESULTS WORKSHEET
# ============================================================

combined_results <- results_for_export %>%
  transmute(
    Strata = Strata,
    
    Variable = as.character(
      Variable
    ),
    
    `Adjusted HR (p-value, 95% CI)` =
      HR_p_CI,
    
    Significant =
      Significant,
    
    Beta = round(
      coef,
      4
    ),
    
    HR = round(
      HR,
      2
    ),
    
    `Lower 95% CI` = round(
      lower_CI,
      2
    ),
    
    `Upper 95% CI` = round(
      upper_CI,
      2
    ),
    
    `P-value` =
      p_text
  )


addWorksheet(
  workbook,
  sheetName = "Combined_results"
)

writeData(
  workbook,
  sheet = "Combined_results",
  x = combined_results,
  headerStyle = header_style,
  withFilter = TRUE
)

freezePane(
  workbook,
  sheet = "Combined_results",
  firstRow = TRUE
)

setColWidths(
  workbook,
  sheet = "Combined_results",
  cols = 1:ncol(combined_results),
  widths = "auto"
)

setColWidths(
  workbook,
  sheet = "Combined_results",
  cols = 2,
  widths = 35
)

setColWidths(
  workbook,
  sheet = "Combined_results",
  cols = 3,
  widths = 30
)


# ============================================================
# 12. SAVE EXCEL FILE
# ============================================================

output_file <- (
  "PWP_GAP_strata_specific_HR_results.xlsx"
)

saveWorkbook(
  workbook,
  file = output_file,
  overwrite = TRUE
)

cat(
  "\nExcel file saved as:\n",
  output_file,
  "\n"
)


# ============================================================
# 13. DISPLAY TABLES IN R
# ============================================================

for (
  sheet_name in names(strata_tables)
) {
  
  cat(
    "\n====================================\n"
  )
  
  cat(
    sheet_name,
    "\n"
  )
  
  cat(
    "====================================\n"
  )
  
  print(
    strata_tables[[sheet_name]],
    row.names = FALSE
  )
}









##########################################
pwp_model <- coxph(
  Surv(
    Time_GAP1,
    Time_stop_GAP,
    Event
  ) ~
    ancaSpec +
    affectedOrgan_Renal +
    kidney_function_status +
    imputed_treatment_status +
    ancaswitch +
    RTX_on_off +
    strata(Strata),
  data = data,
  cluster = RKD.ID
)

print(
  summary(pwp_model)
)
library(survival)
library(dplyr)
library(ggplot2)
library(stringr)
library(scales)
# ============================================================
# MULTIVARIABLE PWP GAP-TIME MODEL
#
# Variables:
# Age at encounter
# ANCA specificity
# ANCA switch
# Treatment status
# Kidney function status
# ============================================================

library(survival)
library(dplyr)
library(ggplot2)
library(scales)


# ============================================================
# 1. SET REFERENCE CATEGORIES
# ============================================================

# ANCA specificity
# Reference = MPO
data$ancaSpec <- relevel(
  factor(data$ancaSpec),
  ref = "MPO"
)

# ANCA switch
# Reference = Neg-Neg
data$ancaswitch <- relevel(
  factor(data$ancaswitch),
  ref = "Neg-Neg Switch"
)

# Treatment status
# Reference = On treatment
data$imputed_treatment_status <- relevel(
  factor(data$imputed_treatment_status),
  ref = "On Treatment"
)

# Kidney function status
# Reference = On dialysis or CKD5
data$kidney_function_status <- relevel(
  factor(data$kidney_function_status),
  ref = "On dialysis or CKD5"
)


# ============================================================
# 2. CHECK REFERENCE LEVELS
# ============================================================

levels(data$ancaSpec)
levels(data$ancaswitch)
levels(data$imputed_treatment_status)
levels(data$kidney_function_status)


# ============================================================
# 3. FIT MULTIVARIABLE PWP GAP-TIME MODEL
# ============================================================

pwp_model <- coxph(
  Surv(
    Time_GAP1,
    Time_stop_GAP,
    Event
  ) ~
    Age_Encounters +
    ancaSpec +
    ancaswitch +
    imputed_treatment_status +
    kidney_function_status +
    strata(Strata),
  data = data,
  cluster = RKD.ID
)

print(
  summary(pwp_model)
)

## Sensitivity analysis(without treatment)
library(survival)

pwp_model <- coxph(
  Surv(Time_GAP1, Time_stop_GAP, Event) ~
    Age_Encounters +
    ancaSpec +
    ancaswitch +
    kidney_function_status +
    strata(Strata),
  data = data,
  cluster = RKD.ID,
  robust = TRUE
)

print(summary(pwp_model))


# ============================================================
# 4. EXTRACT HRs, ROBUST P-VALUES AND 95% CIs
# ============================================================

model_summary <- summary(
  pwp_model
)

forest_data <- data.frame(
  
  term = rownames(
    model_summary$coefficients
  ),
  
  HR = model_summary$conf.int[
    ,
    "exp(coef)"
  ],
  
  lower_CI = model_summary$conf.int[
    ,
    "lower .95"
  ],
  
  upper_CI = model_summary$conf.int[
    ,
    "upper .95"
  ],
  
  # cluster = RKD.ID gives robust standard errors
  p_value = model_summary$coefficients[
    ,
    "Pr(>|z|)"
  ],
  
  stringsAsFactors = FALSE
)


# ============================================================
# 5. CREATE DISPLAY LABELS
# Reference categories shown in brackets
# ============================================================

forest_data <- forest_data %>%
  mutate(
    label = case_when(
      
      # ------------------------------------------------------
      # Age at encounter
      # ------------------------------------------------------
      
      term == "Age_Encounters" ~
        "Age at encounter",
      
      
      # ------------------------------------------------------
      # ANCA specificity
      # Reference = MPO
      # ------------------------------------------------------
      
      term == "ancaSpecPR3" ~
        "PR3 (Ref: MPO)",
      
      
      # ------------------------------------------------------
      # ANCA switch
      # Reference = Neg-Neg
      # ------------------------------------------------------
      
      term ==
        "ancaswitchPos-Pos Switch" ~
        "Pos–Pos switch (Ref: Neg–Neg)",
      
      term ==
        "ancaswitchPos-Neg Switch" ~
        "Pos–Neg switch (Ref: Neg–Neg)",
      
      term ==
        "ancaswitchNeg-Pos Switch" ~
        "Neg–Pos switch (Ref: Neg–Neg)",
      
      term ==
        "ancaswitchSwitch Status Unknown" ~
        "Switch status unknown (Ref: Neg–Neg)",
      
      term ==
        "ancaswitchSwitch cannot be determined" ~
        "Switch cannot be determined (Ref: Neg–Neg)",
      
      # Remains in fitted model but is removed
      # from displayed results below
      term ==
        "ancaswitchRelapse" ~
        "Switch cannot be determined due to relapse (Ref: Neg–Neg)",
      
      
      # ------------------------------------------------------
      # Treatment status
      # Reference = On treatment
      # ------------------------------------------------------
      
      term ==
        "imputed_treatment_statusOff Treatment" ~
        "Off treatment (Ref: On treatment)",
      
      term ==
        "imputed_treatment_statusPrednisolone<=10" ~
        "Prednisolone ≤10 mg (Ref: On treatment)",
      
      term ==
        "imputed_treatment_statusTreatment Status Unknown" ~
        "Treatment status unknown (Ref: On treatment)",
      
      
      # ------------------------------------------------------
      # Kidney function status
      # Reference = On dialysis or CKD5
      # ------------------------------------------------------
      
      term ==
        "kidney_function_statusTransplant" ~
        "Transplant (Ref: On dialysis or CKD5)",
      
      term ==
        "kidney_function_statusFunctioning native kidneys" ~
        "Functioning native kidneys (Ref: On dialysis or CKD5)",
      
      
      # Keep original term if no match is found
      TRUE ~ term
    )
  )


# ============================================================
# 6. REMOVE RELAPSE-DERIVED SWITCH CATEGORY FROM PRESENTATION
#
# This category remains included in the fitted model.
# It is removed only from the forest plot/results table.
# ============================================================

forest_data <- forest_data %>%
  filter(
    term != "ancaswitchRelapse"
  )


# ============================================================
# 7. FORMAT P-VALUES AND RESULTS
# Format: HR (p-value, 95% CI)
# ============================================================

forest_data <- forest_data %>%
  mutate(
    
    p_text = case_when(
      
      is.na(p_value) ~
        "NA",
      
      p_value < 0.001 ~
        "<0.001",
      
      TRUE ~
        sprintf(
          "%.3f",
          p_value
        )
    ),
    
    result_text = case_when(
      
      is.na(HR) |
        is.na(lower_CI) |
        is.na(upper_CI) ~
        "Not estimable",
      
      TRUE ~
        paste0(
          sprintf("%.2f", HR),
          " (",
          p_text,
          ", ",
          sprintf("%.2f", lower_CI),
          "–",
          sprintf("%.2f", upper_CI),
          ")"
        )
    )
  )


# ============================================================
# 8. SET DISPLAY ORDER
# ============================================================

desired_order <- c(
  
  "PR3 (Ref: MPO)",
  
  "Pos–Pos switch (Ref: Neg–Neg)",
  "Pos–Neg switch (Ref: Neg–Neg)",
  "Neg–Pos switch (Ref: Neg–Neg)",
  "Switch status unknown (Ref: Neg–Neg)",
  "Switch cannot be determined (Ref: Neg–Neg)",
  
  "Off treatment (Ref: On treatment)",
  "Prednisolone ≤10 mg (Ref: On treatment)",
  "Treatment status unknown (Ref: On treatment)",
  
  "Transplant (Ref: On dialysis or CKD5)",
  "Functioning native kidneys (Ref: On dialysis or CKD5)",
  
  "Age at encounter"
)


# Keep only labels present in fitted model
present_labels <- desired_order[
  desired_order %in%
    forest_data$label
]

# Put unmatched terms at end
additional_labels <- setdiff(
  forest_data$label,
  present_labels
)

final_order <- c(
  present_labels,
  additional_labels
)

# Reverse because ggplot places first factor level at bottom
forest_data <- forest_data %>%
  mutate(
    label = factor(
      label,
      levels = rev(
        final_order
      )
    )
  ) %>%
  arrange(
    label
  )


# ============================================================
# 9. CHECK FINAL RESULTS
# ============================================================

print(
  forest_data %>%
    select(
      term,
      label,
      HR,
      lower_CI,
      upper_CI,
      p_value
    )
)


# ============================================================
# 10. CALCULATE PLOTTING LIMITS
# ============================================================

valid_lower_CI <- forest_data$lower_CI[
  is.finite(
    forest_data$lower_CI
  ) &
    forest_data$lower_CI > 0
]

valid_upper_CI <- forest_data$upper_CI[
  is.finite(
    forest_data$upper_CI
  ) &
    forest_data$upper_CI > 0
]


if (
  length(valid_lower_CI) == 0 ||
  length(valid_upper_CI) == 0
) {
  stop(
    "No valid positive confidence intervals are available."
  )
}


minimum_CI <- min(
  valid_lower_CI,
  na.rm = TRUE
)

maximum_CI <- max(
  valid_upper_CI,
  na.rm = TRUE
)


# Position of numerical results
text_position <- maximum_CI * 1.30

# Space on right for result text
right_limit <- maximum_CI * 5.50

# Positive lower boundary for log scale
left_limit <- max(
  minimum_CI * 0.70,
  0.05
)


# ============================================================
# 11. DEFINE LOG-SCALE BREAKS
# ============================================================

candidate_breaks <- c(
  0.1,
  0.25,
  0.5,
  1,
  2,
  4,
  8,
  16,
  32
)

plot_breaks <- candidate_breaks[
  candidate_breaks >= left_limit &
    candidate_breaks <= right_limit
]


# ============================================================
# 12. CREATE FOREST PLOT
# Font sizes increased
# ============================================================

forest_plot <- ggplot(
  forest_data,
  aes(
    y = label,
    x = HR
  )
) +
  
  # Null-effect line
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  
  # 95% confidence intervals
  geom_errorbarh(
    aes(
      xmin = lower_CI,
      xmax = upper_CI
    ),
    height = 0.18,
    linewidth = 0.7,
    na.rm = TRUE
  ) +
  
  # HR estimates
  geom_point(
    size = 3,
    na.rm = TRUE
  ) +
  
  # HR, p-value and 95% CI
  geom_text(
    aes(
      x = text_position,
      label = result_text
    ),
    hjust = 0,
    size = 4.5,
    na.rm = TRUE
  ) +
  
  # Results-column heading
  annotate(
    geom = "text",
    x = text_position,
    y = length(
      levels(
        forest_data$label
      )
    ) + 0.65,
    label = "Adjusted HR (p-value, 95% CI)",
    hjust = 0,
    fontface = "bold",
    size = 4.5
  ) +
  
  scale_x_log10(
    limits = c(
      left_limit,
      right_limit
    ),
    breaks = plot_breaks,
    labels = label_number(
      accuracy = 0.01
    )
  ) +
  
  labs(
    title = "Multivariable analysis: PWP GAP-Time model",
    x = "Adjusted hazard ratio (log scale)",
    y = NULL
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5,
      margin = margin(
        b = 18
      )
    ),
    
    # LEFT-SIDE FEATURE FONT SIZE
    axis.text.y = element_text(
      size = 13,
      hjust = 0
    ),
    
    axis.text.x = element_text(
      size = 11
    ),
    
    axis.title.x = element_text(
      size = 12,
      margin = margin(
        t = 10
      )
    ),
    
    axis.line.y = element_blank(),
    
    axis.ticks.y = element_blank(),
    
    plot.margin = margin(
      t = 30,
      r = 280,
      b = 20,
      l = 40
    )
  ) +
  
  coord_cartesian(
    clip = "off"
  )


# ============================================================
# 13. DISPLAY FOREST PLOT
# ============================================================

print(
  forest_plot
)


# ============================================================
# 14. CREATE RESULTS TABLE
# ============================================================

forest_results_table <- forest_data %>%
  transmute(
    
    Variable = as.character(
      label
    ),
    
    HR = round(
      HR,
      2
    ),
    
    `Lower 95% CI` = round(
      lower_CI,
      2
    ),
    
    `Upper 95% CI` = round(
      upper_CI,
      2
    ),
    
    `P-value` =
      p_text,
    
    `Adjusted HR (p-value, 95% CI)` =
      result_text
  )


print(
  forest_results_table,
  row.names = FALSE
)


# ============================================================
# 15. SAVE FOREST PLOT
# ============================================================

ggsave(
  filename =
    "PWP_GAP_multivariable_forest_plot.png",
  plot =
    forest_plot,
  width =
    14,
  height =
    8,
  units =
    "in",
  dpi =
    300,
  bg =
    "white"
)


ggsave(
  filename =
    "PWP_GAP_multivariable_forest_plot.pdf",
  plot =
    forest_plot,
  width =
    14,
  height =
    8,
  units =
    "in",
  bg =
    "white"
)


# ============================================================
# 16. SAVE RESULTS TABLE
# ============================================================

write.csv(
  forest_results_table,
  file =
    "PWP_GAP_multivariable_results.csv",
  row.names =
    FALSE
)


########################
## Total time
pwp_model <- coxph(
  Surv(
    Time_Start_TT,Time_stop_TT,
    Event
  ) ~
    ancaSpec +
    affectedOrgan_Renal +
    kidney_function_status +
    imputed_treatment_status +
    ancaswitch +
    RTX_on_off +
    strata(Strata),
  data = data,
  cluster = RKD.ID
)

print(
  summary(pwp_model)
)
##Forest plot
library(survival)
library(dplyr)
library(ggplot2)
library(stringr)
library(scales)


# ============================================================
# 1. FIT THE MULTIVARIABLE PWP TOTAL-TIME MODEL
# ============================================================

# ============================================================
# MULTIVARIABLE PWP TOTAL-TIME MODEL
# Variables:
# Age
# ANCA specificity
# ANCA switch
# Treatment status
# Kidney function status
# ============================================================

library(survival)
library(dplyr)
library(ggplot2)
library(scales)


# ============================================================
# 1. SET REFERENCE CATEGORIES
# ============================================================

# ANCA specificity
# Reference = MPO
data$ancaSpec <- relevel(
  factor(data$ancaSpec),
  ref = "MPO"
)

# ANCA switch
# Reference = Neg-Neg
data$ancaswitch <- relevel(
  factor(data$ancaswitch),
  ref = "Neg-Neg Switch"
)

# Treatment status
# Reference = On treatment
data$imputed_treatment_status <- relevel(
  factor(data$imputed_treatment_status),
  ref = "On Treatment"
)

# Kidney function status
# Reference = On Dialysis or CKD5
data$kidney_function_status <- relevel(
  factor(data$kidney_function_status),
  ref = "On dialysis or CKD5"
)


# ============================================================
# 2. CHECK REFERENCE LEVELS
# ============================================================

levels(data$ancaSpec)
levels(data$ancaswitch)
levels(data$imputed_treatment_status)
levels(data$kidney_function_status)


# ============================================================
# 3. FIT MULTIVARIABLE PWP TOTAL-TIME MODEL
# ============================================================

pwp_model <- coxph(
  Surv(
    Time_Start_TT,
    Time_stop_TT,
    Event
  ) ~
    Age_Encounters +
    ancaSpec +
    ancaswitch +
    imputed_treatment_status +
    kidney_function_status +
    strata(Strata),
  data = data,
  cluster = RKD.ID
)

print(
  summary(pwp_model)
)
## Sensitivity analysis (no treatment)
pwp_model <- coxph(
  Surv(
    Time_Start_TT,
    Time_stop_TT,
    Event
  ) ~
    Age_Encounters +
    ancaSpec +
    ancaswitch +
    kidney_function_status +
    strata(Strata),
  data = data,
  cluster = RKD.ID
)

print(
  summary(pwp_model)
)

# ============================================================
# 4. EXTRACT HRs, ROBUST P-VALUES AND 95% CIs
# ============================================================

model_summary <- summary(
  pwp_model
)

forest_data <- data.frame(
  
  term = rownames(
    model_summary$coefficients
  ),
  
  HR = model_summary$conf.int[
    ,
    "exp(coef)"
  ],
  
  lower_CI = model_summary$conf.int[
    ,
    "lower .95"
  ],
  
  upper_CI = model_summary$conf.int[
    ,
    "upper .95"
  ],
  
  # cluster = RKD.ID gives robust standard errors
  p_value = model_summary$coefficients[
    ,
    "Pr(>|z|)"
  ],
  
  stringsAsFactors = FALSE
)


# ============================================================
# 5. CREATE DISPLAY LABELS
# Reference categories shown in brackets
# ============================================================

forest_data <- forest_data %>%
  mutate(
    label = case_when(
      
      # ------------------------------------------------------
      # Age
      # ------------------------------------------------------
      
      term == "Age_Encounters" ~
        "Age at encounter",
      
      
      # ------------------------------------------------------
      # ANCA specificity
      # Reference = MPO
      # ------------------------------------------------------
      
      term == "ancaSpecPR3" ~
        "PR3 (Ref: MPO)",
      
      
      # ------------------------------------------------------
      # ANCA switch
      # Reference = Neg-Neg
      # ------------------------------------------------------
      
      term ==
        "ancaswitchPos-Pos Switch" ~
        "Pos–Pos switch (Ref: Neg–Neg)",
      
      term ==
        "ancaswitchPos-Neg Switch" ~
        "Pos–Neg switch (Ref: Neg–Neg)",
      
      term ==
        "ancaswitchNeg-Pos Switch" ~
        "Neg–Pos switch (Ref: Neg–Neg)",
      
      term ==
        "ancaswitchSwitch Status Unknown" ~
        "Switch status unknown (Ref: Neg–Neg)",
      
      term ==
        "ancaswitchSwitch cannot be determined" ~
        "Switch cannot be determined (Ref: Neg–Neg)",
      
      # Keep this category in the fitted model
      # but remove it from the displayed results below
      term ==
        "ancaswitchRelapse" ~
        "Switch cannot be determined due to relapse (Ref: Neg–Neg)",
      
      
      # ------------------------------------------------------
      # Treatment status
      # Reference = On treatment
      # ------------------------------------------------------
      
      term ==
        "imputed_treatment_statusOff Treatment" ~
        "Off treatment (Ref: On treatment)",
      
      term ==
        "imputed_treatment_statusPrednisolone<=10" ~
        "Prednisolone ≤10 mg (Ref: On treatment)",
      
      term ==
        "imputed_treatment_statusTreatment Status Unknown" ~
        "Treatment status unknown (Ref: On treatment)",
      
      
      # ------------------------------------------------------
      # Kidney function status
      # Reference = On Dialysis or CKD5
      # ------------------------------------------------------
      
      term ==
        "kidney_function_statusTransplant" ~
        "Transplant (Ref: On dialysis or CKD5)",
      
      term ==
        "kidney_function_statusFunctioning native kidneys" ~
        "Functioning native kidneys (Ref: On dialysis or CKD5)",
      
      
      # Keep original term if no match is found
      TRUE ~ term
    )
  )


# ============================================================
# 6. REMOVE RELAPSE-DERIVED SWITCH CATEGORY FROM PRESENTATION
#
# It remains in the fitted PWP model.
# It is removed only from the forest plot/results table.
# ============================================================

forest_data <- forest_data %>%
  filter(
    term != "ancaswitchRelapse"
  )


# ============================================================
# 7. FORMAT P-VALUES AND RESULTS
# Format: HR (p-value, 95% CI)
# ============================================================

forest_data <- forest_data %>%
  mutate(
    
    p_text = case_when(
      
      is.na(p_value) ~
        "NA",
      
      p_value < 0.001 ~
        "<0.001",
      
      TRUE ~
        sprintf(
          "%.3f",
          p_value
        )
    ),
    
    result_text = case_when(
      
      is.na(HR) |
        is.na(lower_CI) |
        is.na(upper_CI) ~
        "Not estimable",
      
      TRUE ~
        paste0(
          sprintf("%.2f", HR),
          " (",
          p_text,
          ", ",
          sprintf("%.2f", lower_CI),
          "–",
          sprintf("%.2f", upper_CI),
          ")"
        )
    )
  )


# ============================================================
# 8. SET DISPLAY ORDER
# ============================================================

desired_order <- c(
  
  "Age at diagnosis",
  
  "PR3 (Ref: MPO)",
  
  "Pos–Pos switch (Ref: Neg–Neg)",
  "Pos–Neg switch (Ref: Neg–Neg)",
  "Neg–Pos switch (Ref: Neg–Neg)",
  "Switch status unknown (Ref: Neg–Neg)",
  "Switch cannot be determined (Ref: Neg–Neg)",
  
  "Off treatment (Ref: On treatment)",
  "Prednisolone ≤10 mg (Ref: On treatment)",
  "Treatment status unknown (Ref: On treatment)",
  
  "Transplant (Ref: On dialysis or CKD5)",
  "Functioning native kidneys (Ref: On dialysis or CKD5)"
)


# Keep only labels present in model
present_labels <- desired_order[
  desired_order %in%
    forest_data$label
]

# Put any unmatched terms at end
additional_labels <- setdiff(
  forest_data$label,
  present_labels
)

final_order <- c(
  present_labels,
  additional_labels
)

# Reverse because ggplot places first factor level at bottom
forest_data <- forest_data %>%
  mutate(
    label = factor(
      label,
      levels = rev(
        final_order
      )
    )
  ) %>%
  arrange(
    label
  )


# ============================================================
# 9. CHECK FINAL RESULTS
# ============================================================

print(
  forest_data %>%
    select(
      term,
      label,
      HR,
      lower_CI,
      upper_CI,
      p_value
    )
)


# ============================================================
# 10. CALCULATE PLOTTING LIMITS
# ============================================================

valid_lower_CI <- forest_data$lower_CI[
  is.finite(
    forest_data$lower_CI
  ) &
    forest_data$lower_CI > 0
]

valid_upper_CI <- forest_data$upper_CI[
  is.finite(
    forest_data$upper_CI
  ) &
    forest_data$upper_CI > 0
]


if (
  length(valid_lower_CI) == 0 ||
  length(valid_upper_CI) == 0
) {
  stop(
    "No valid positive confidence intervals are available."
  )
}


minimum_CI <- min(
  valid_lower_CI,
  na.rm = TRUE
)

maximum_CI <- max(
  valid_upper_CI,
  na.rm = TRUE
)


# Position for numerical results
text_position <- maximum_CI * 1.30

# Right-hand space
right_limit <- maximum_CI * 5.50

# Positive lower limit required for log scale
left_limit <- max(
  minimum_CI * 0.70,
  0.05
)


# ============================================================
# 11. DEFINE LOG-SCALE BREAKS
# ============================================================

candidate_breaks <- c(
  0.1,
  0.25,
  0.5,
  1,
  2,
  4,
  8,
  16,
  32
)

plot_breaks <- candidate_breaks[
  candidate_breaks >= left_limit &
    candidate_breaks <= right_limit
]


# ============================================================
# 12. CREATE FOREST PLOT
# ============================================================

forest_plot <- ggplot(
  forest_data,
  aes(
    y = label,
    x = HR
  )
) +
  
  # Null-effect line
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  
  # 95% confidence intervals
  geom_errorbarh(
    aes(
      xmin = lower_CI,
      xmax = upper_CI
    ),
    height = 0.18,
    linewidth = 0.7,
    na.rm = TRUE
  ) +
  
  # HR estimates
  geom_point(
    size = 3,
    na.rm = TRUE
  ) +
  
  # Numerical results
  geom_text(
    aes(
      x = text_position,
      label = result_text
    ),
    hjust = 0,
    size = 4.5,
    na.rm = TRUE
  ) +
  
  # Results-column heading
  annotate(
    geom = "text",
    x = text_position,
    y = length(
      levels(
        forest_data$label
      )
    ) + 0.65,
    label = "Adjusted HR (p-value, 95% CI)",
    hjust = 0,
    fontface = "bold",
    size = 3.7
  ) +
  
  scale_x_log10(
    limits = c(
      left_limit,
      right_limit
    ),
    breaks = plot_breaks,
    labels = label_number(
      accuracy = 0.01
    )
  ) +
  
  labs(
    title = "Multivariable analysis: PWP Total-Time model",
    x = "Adjusted hazard ratio (log scale)",
    y = NULL
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    
    plot.title = element_text(
      size = 15,
      face = "bold",
      hjust = 0.5,
      margin = margin(
        b = 18
      )
    ),
    
    axis.text.y = element_text(
      size = 13,
      hjust = 0
    ),
    
    axis.text.x = element_text(
      size = 10
    ),
    
    axis.title.x = element_text(
      size = 11,
      margin = margin(
        t = 10
      )
    ),
    
    axis.line.y = element_blank(),
    
    axis.ticks.y = element_blank(),
    
    plot.margin = margin(
      t = 30,
      r = 240,
      b = 20,
      l = 25
    )
  ) +
  
  coord_cartesian(
    clip = "off"
  )


# ============================================================
# 13. DISPLAY FOREST PLOT
# ============================================================

print(
  forest_plot
)


# ============================================================
# 14. CREATE RESULTS TABLE
# ============================================================

forest_results_table <- forest_data %>%
  transmute(
    
    Variable = as.character(
      label
    ),
    
    HR = round(
      HR,
      2
    ),
    
    `Lower 95% CI` = round(
      lower_CI,
      2
    ),
    
    `Upper 95% CI` = round(
      upper_CI,
      2
    ),
    
    `P-value` =
      p_text,
    
    `Adjusted HR (p-value, 95% CI)` =
      result_text
  )


print(
  forest_results_table,
  row.names = FALSE
)


# ============================================================
# 15. SAVE FOREST PLOT
# ============================================================

ggsave(
  filename =
    "PWP_TT_multivariable_forest_plot.png",
  plot =
    forest_plot,
  width =
    12,
  height =
    8,
  units =
    "in",
  dpi =
    300,
  bg =
    "white"
)


ggsave(
  filename =
    "PWP_TT_multivariable_forest_plot.pdf",
  plot =
    forest_plot,
  width =
    12,
  height =
    8,
  units =
    "in",
  bg =
    "white"
)


# ============================================================
# 16. SAVE RESULTS TABLE
# ============================================================

write.csv(
  forest_results_table,
  file =
    "PWP_TT_multivariable_results.csv",
  row.names =
    FALSE
)

