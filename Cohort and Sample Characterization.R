# OBJECTIVE;
# Characterization of Beat AML Waves 1-4 cohort, 
# Clinical information and specimen-level data. 
library(readxl)
getwd()
clinical_file<-"beataml_wv1to4_clinical.xlsx"
sample_mapping_file<-"beataml_waves1to4_sample_mapping.xlsx"
file.exists(clinical_file)
file.exists(sample_mapping_file)
excel_sheets(clinical_file)
excel_sheets(sample_mapping_file)
clinical_preview<-read_excel(
  path = clinical_file,
  sheet = 1,
  n_max = 6
)
print(clinical_preview)
colnames(clinical_preview)
str(clinical_preview)
sample_preview<-read_excel(
  path = sample_mapping_file,
  sheet = 1,
  n_max = 6
)
print(sample_preview)
colnames(sample_preview)
str(sample_preview)
clinical_data<-read_excel(
  path = clinical_file,
  sheet = 1
)
sample_mapping<-read_excel(
  path=sample_mapping_file,
  sheet = 1
)
dim(clinical_data)
dim(sample_mapping)
str(clinical_data)
str(sample_mapping)
head(clinical_data,10)
head(sample_mapping,10)
library(dplyr)
clinical_summary<-clinical_data %>%
  summarise(
    total_records = n(),
    unique_patients = n_distinct(dbgap_subject_id),
    unique_DNA_samples = n_distinct(dbgap_dnaseq_sample),
    unique_RNA_samples = n_distinct(dbgap_rnaseq_sample),
    missing_patient_ID = sum(is.na(dbgap_subject_id)),
    missing_DNA_ID = sum(is.na(dbgap_dnaseq_sample)),
    missing_RNA_ID = sum(is.na(dbgap_rnaseq_sample))
  )
print(clinical_summary)

mapping_summary<-sample_mapping %>%
  summarise(
    total_records = n(),
    unique_patients = n_distinct(dbgap_subject_id),
    unique_patient_IDs = n_distinct(patientId),
    unique_RNA_samples = n_distinct(dbgap_rnaseq_sample),
    unique_DNA_samples = n_distinct(dbgap_dnaseq_sample),
    mising_subject_ID = sum(is.na(dbgap_subject_id)),
    missing_RNA_ID= sum(is.na(dbgap_rnaseq_sample)),
    missing_DNA_ID = sum(is.na(dbgap_dnaseq_sample))
  )
print(mapping_summary)

# Distribution of patient ID 
table(sample_mapping$patientId, useNA = "ifany")

# Distribution of RNA control categories 
table(sample_mapping$rna_control, useNA = "ifany")

# RNA inclusion status
table(sample_mapping$rna_include_in_analysis, useNA = "ifany")

# DNA inclusion status 
table(sample_mapping$dna_include_in_analysis, useNA = "ifany")

# Patient ID examination according with control status
sample_mapping %>%
  group_by(rna_control) %>%
  summarise(
    total_records = n(),
    unique_subjects = n_distinct (dbgap_subject_id),
    unique_patient_IDs = n_distinct(patientId),
    .groups = "drop"
  )

# Sample counts according to analysis inclusion status 
sample_mapping %>%
  summarise(
    RNA_included = sum(rna_include_in_analysis == "yes", na.rm = TRUE),
    RNA_excluded = sum(rna_include_in_analysis == "no", na.rm = TRUE),
    DNA_included = sum(dna_include_in_analysis == "yes", na.rm = TRUE),
    DNA_excluded = sum(dna_include_in_analysis == "no", na.rm = TRUE),
    unique_DNA_samples = n_distinct(dbgap_dnaseq_sample, na.rm = TRUE),
    unique_RNA_samples = n_distinct(dbgap_rnaseq_sample, na.rm = TRUE)
  )

# Cohort distribution in the clinical dataset 
table(clinical_data$cohort, useNA = "ifany")

#Unique subject IDs in each dataset 
clinical_patients<- clinical_data %>%
  distinct(dbgap_subject_id) %>%
  filter(!is.na(dbgap_subject_id))
mapping_patients<- sample_mapping %>%
  distinct(dbgap_subject_id) %>%
  filter(!is.na(dbgap_subject_id))

#Comparing the patient identifiers 
clinical_patient_ids <- unique(clinical_data$dbgap_subject_id)
mapping_patient_ids <- unique(sample_mapping$dbgap_subject_id)

clinical_patient_ids <- clinical_patient_ids[!is.na(clinical_patient_ids)]
mapping_patient_ids <- mapping_patient_ids[!is.na(mapping_patient_ids)]

patient_overlap <- tibble(
  clinical_patients = length(clinical_patient_ids),
  mapping_patients = length(mapping_patient_ids),
  
  common_patients = sum(
    clinical_patient_ids %in% mapping_patient_ids
  ),
  
  clinical_only = sum(
    !clinical_patient_ids %in% mapping_patient_ids
  ),
  
  mapping_only = sum(
    !mapping_patient_ids %in% clinical_patient_ids
  )
)

print(patient_overlap)

mapping_only_ids <- setdiff(
  mapping_patient_ids,
  clinical_patient_ids
)

length(mapping_only_ids)

Mapping_only_records <- sample_mapping %>%
  filter(dbgap_subject_id %in% mapping_only_ids) %>%
  select(
    dbgap_subject_id,
    patientId,
    labId,
    dbgap_rnaseq_sample,
    rna_control,
    rna_include_in_analysis
  ) %>%
  arrange(dbgap_subject_id)
print(Mapping_only_records, n = 30)

Mapping_only_records %>%
  count(rna_control, rna_include_in_analysis)

# Clinical Variable completeness
clinical_variables <- c(
  "ageAtDiagnosis",
  "ageAtSpecimenAcquisition",
  "ELN2017",
  "FLT3-ITD",
  "NPM1",
  "overallSurvival",
  "vitalStatus",
  "%.Blasts.in.BM",
  "%.Blasts.in.PB"
)

clinical_data %>%
  summarise(
    across(
      all_of(clinical_variables),
      list(
        available = ~sum(!is.na(.)),
        missing = ~sum(is.na(.))
      )
    )
  )

clinical_completeness <- clinical_data %>%
  summarise(
    across(
      all_of(clinical_variables),
      list(
        available = ~sum(!is.na(.)),
        missing = ~sum(is.na(.))
      )
    )
  )

print(clinical_completeness, width = Inf)

clinical_completeness_percentage <- clinical_data %>%
  summarise(
    across(
      all_of(clinical_variables),
      ~round(mean(!is.na(.)) *100,2)
    )
  )
print(clinical_completeness_percentage, width = Inf)

# Examine ELN 2017 classification 
table(clinical_data$ELN2017, useNA = "ifany")

# Examine FLT3-ITD status 
table(clinical_data$`FLT3-ITD`, useNA = "ifany")

#Examine NPM1 status 
table(clinical_data$NPM1, useNA = "ifany")

#Examine vital status 
table(clinical_data$vitalStatus, useNA = "ifany")

summary(clinical_data$overallSurvival)

#Examine bone marrow blast percentage 
table(clinical_data$`%.Blasts.in.BM`, useNA = "ifany")

#Examine peripheral blood blast percentage 
table(clinical_data$`%.Blasts.in.PB`, useNA = "ifany")

head(sort(table(clinical_data$`%.Blasts.in.BM`, useNA = "ifany"),
          decreasing = TRUE),25)
head(sort(table(clinical_data$`%.Blasts.in.PB`, useNA = "ifany"),
          decreasing = TRUE),25)

# Count different types of observations in bone marrow blasts 
BM_blast_categories <- clinical_data %>%
  mutate(
    BM_category = case_when(
      is.na(`%.Blasts.in.BM`) ~ "Actual missing",
      trimws(`%.Blasts.in.BM`) == "N/A" ~ "Textual missing",
      grepl("^[<>]", trimws(`%.Blasts.in.BM`)) ~ "Threshold value",
      grepl("^[0-9]+\\.?[0-9]*$", trimws(`%.Blasts.in.BM`)) ~ "Numeric value",
      TRUE ~ "Other textual value"
    )
  ) %>%
  count(BM_category)
BM_blast_categories

PB_blast_categories <- clinical_data %>%
  mutate(
    PB_category = case_when(
      is.na(`%.Blasts.in.PB`) ~ "Actual missing",
      trimws(`%.Blasts.in.PB`) == "N/A" ~ "Textual missing",
      grepl("^[<>]", trimws(`%.Blasts.in.PB`)) ~ "Threshold value",
      grepl("^[0-9]+\\.?[0-9]*$", trimws(`%.Blasts.in.PB`)) ~ "Numeric value",
      TRUE ~ "Other textual value"
    )
  ) %>%
  count(PB_category)
PB_blast_categories

# Examine diagnosis at specimen acquisition 
table(clinical_data$specificDxAtAcquisition, useNA = "ifany")

# Examine diagnosis at inclusion 
table(clinical_data$specificDxAtInclusion, useNA = "ifany")

# Examine specimen type 
table(clinical_data$specimenType, useNA = "ifany")

# Examine disease stage at specimen collection 
table(clinical_data$diseaseStageAtSpecimenCollection, useNA = "ifany")

# Number of specimens contributed by each patient 
specimens_per_patient <- clinical_data %>%
  count(dbgap_subject_id, name = "number_of_specimens") %>%
  arrange(desc(number_of_specimens))

# Examine the distribution 
table(specimens_per_patient$number_of_specimens)

# Summary statistics 
summary(specimens_per_patient$number_of_specimens)

# Number of patients contributing multiple specimens 
sum(specimens_per_patient$number_of_specimens > 1)

# Maximum number of specimens contributed by one patient
max(specimens_per_patient$number_of_specimens)

# Examine the distribution of data availability variables 
table(clinical_data$rnaSeq, useNA = "ifany")
table(clinical_data$exomeSeq, useNA = "ifany")
table(clinical_data$totalDrug, useNA = "ifany")

# Examine analysis eligibility variables 
table(clinical_data$analysisRnaSeq, useNA = "ifany")
table(clinical_data$analysisExomeSeq, useNA = "ifany")
table(clinical_data$analysisDrug, useNA = "ifany")

# RNA-seq availability versus eligibility 
table(
  Available = clinical_data$rnaSeq,
  Eligible = clinical_data$analysisRnaSeq
)

# Exome-seq availability versus eligibility 
table(
  Available = clinical_data$exomeSeq,
  Eligible = clinical_data$analysisExomeSeq
)

# Drug-screening availablity versus eligibiliy 
table(
  Available = clinical_data$totalDrug,
  Eligible = clinical_data$analysisDrug
)

# Extract unique RNA sample identifiers 
clinical_rna_ids <- unique(
  na.omit(clinical_data$dbgap_rnaseq_sample)
)
 mapping_rna_ids <- unique(
   na.omit(sample_mapping$dbgap_rnaseq_sample)
 )

 # Compare RNA sample identifiers 
 rna_overlap <- tibble(
   clinical_RNA_samples = length(clinical_rna_ids), 
   mapping_RNA_samples = length(mapping_rna_ids),
   common_RNA_samples = sum(clinical_rna_ids %in% mapping_rna_ids),
   clinical_only = sum(!clinical_rna_ids %in% mapping_rna_ids),
   mapping_only = sum(!mapping_rna_ids %in% clinical_rna_ids)
 )
 rna_overlap

# Extract unique DNA sample identifiers 
 clincial_dna_ids <- unique(
   na.omit(clinical_data$dbgap_dnaseq_sample)
 )
mapping_dna_ids <- unique(
  na.omit(sample_mapping$dbgap_dnaseq_sample)
) 

# Extract unique DNA sample identifiers 
clinical_dna_ids <- unique(
  na.omit(clinical_data$dbgap_dnaseq_sample)
)

mapping_dna_ids <- unique(
  na.omit(sample_mapping$dbgap_dnaseq_sample)
)

# Compare DNA sample identifiers
dna_overlap <- tibble(
  clinical_DNA_samples = length(clinical_dna_ids),
  mapping_DNA_samples = length(mapping_dna_ids),
  common_DNA_samples = sum(clinical_dna_ids %in% mapping_dna_ids),
  clinical_only = sum(!clinical_dna_ids %in% mapping_dna_ids),
  mapping_only = sum(!mapping_dna_ids %in% clinical_dna_ids)
)

dna_overlap

rna_mapping_only_ids <- setdiff(
  mapping_rna_ids,
  clinical_rna_ids
)

rna_mapping_only_records <- sample_mapping %>%
  filter(dbgap_rnaseq_sample %in% rna_mapping_only_ids) %>%
  select(
    dbgap_subject_id,
    patientId,
    labId,
    dbgap_rnaseq_sample,
    rna_control,
    rna_include_in_analysis
  )

rna_mapping_only_records %>%
  count(rna_control, rna_include_in_analysis)

clinical_rna_eligibility <- clinical_data %>%
  filter(!is.na(dbgap_rnaseq_sample)) %>%
  count(analysisRnaSeq)
clinical_rna_eligibility

rna_eligibility_by_cohort <- clinical_data %>%
  filter(!is.na(dbgap_rnaseq_sample)) %>%
  count(cohort, analysisRnaSeq) %>%
  tidyr::pivot_wider(
    names_from = analysisRnaSeq,
    values_from = n,
    values_fill = 0
  )
rna_eligibility_by_cohort

rna_excluded_samples <- clinical_data %>%
  filter(
    !is.na(dbgap_rnaseq_sample),
    analysisRnaSeq == "n"
  ) %>%
  select(
    dbgap_subject_id,
    dbgap_rnaseq_sample,
    cohort,
    specificDxAtAcquisition,
    specimenType,
    diseaseStageAtSpecimenCollection,
    rnaSeq,
    analysisRnaSeq
  )
rna_excluded_samples

rna_excluded_samples %>%
  count(specificDxAtAcquisition, sort = TRUE)

rna_excluded_samples %>%
  count(specimenType, sort = TRUE)

rna_excluded_samples %>%
  count(diseaseStageAtSpecimenCollection, sort = TRUE)

rna_excluded_samples %>%
  count(rnaSeq, analysisRnaSeq)

specimen_eligibility <- clinical_data %>%
  filter(!is.na(dbgap_rnaseq_sample)) %>%
  count(specimenType, analysisRnaSeq) %>%
  tidyr::pivot_wider(
    names_from = analysisRnaSeq,
    values_from = n,
    values_fill = 0
  ) %>%
  mutate(
    total = y + n,
    exclusion_percentage = round((n / total) * 100, 2)
  )

specimen_eligibility

specimen_contingency <- table(
  clinical_data$specimenType[
    !is.na(clinical_data$dbgap_rnaseq_sample)
  ],
  clinical_data$analysisRnaSeq[
    !is.na(clinical_data$dbgap_rnaseq_sample)
  ]
)
specimen_contingency
fisher.test(specimen_contingency)

diagnosis_eligibility <- clinical_data %>%
  filter(!is.na(dbgap_rnaseq_sample)) %>%
  count(specificDxAtAcquisition, analysisRnaSeq) %>%
  group_by(specificDxAtAcquisition) %>%
  mutate(
    total = sum(n),
    percentage = round(n/total *100,2)
  ) %>%
  ungroup() %>%
  arrange(desc(total))
diagnosis_eligibility

clinical_data %>%
  filter(!is.na(dbgap_rnaseq_sample)) %>%
  count(dxAtSpecimenAcquisition, analysisRnaSeq) %>%
  group_by(dxAtSpecimenAcquisition) %>%
  mutate(
    total = sum(n),
    percentage = round(n/total *100,2)
  ) %>%
  ungroup() %>%
  arrange(desc(total))

aml_eligibility <- clinical_data %>%
  filter(!is.na(dbgap_rnaseq_sample)) %>%
  mutate(
    diagnosis_group = if_else(
      dxAtSpecimenAcquisition == "ACUTE MYELOID LEUKEMIA",
      "AML",
      "Non-AML"
    )
  ) %>%
  count(diagnosis_group, analysisRnaSeq) %>%
  tidyr::pivot_wider(
    names_from = analysisRnaSeq,
    values_from = n,
    values_fill = 0
  )
aml_eligibility

aml_contingency <- table(
  clinical_data$dxAtSpecimenAcquisition[
    !is.na(clinical_data$dbgap_rnaseq_sample)
  ] == "ACUTE MYELOID LEUKEMIA",
  clinical_data$analysisRnaSeq[
    !is.na(clinical_data$dbgap_rnaseq_sample)
  ]
)
fisher.test(aml_contingency)

unique(clinical_data$dxAtSpecimenAcquisition)

aml_eligibility <- clinical_data %>%
  filter(!is.na(dbgap_rnaseq_sample)) %>%
  mutate(
    diagnosis_group = if_else(
      dxAtSpecimenAcquisition ==
        "ACUTE MYELOID LEUKAEMIA (AML) AND RELATED PRECURSOR NEOPLASMS",
      "AML",
      "Non-AML"
    )
  ) %>%
  count(diagnosis_group, analysisRnaSeq) %>%
  tidyr::pivot_wider(
    names_from = analysisRnaSeq,
    values_from = n,
    values_fill = 0
  )

aml_eligibility

aml_contingency <- table(
  clinical_data$dxAtSpecimenAcquisition[
    !is.na(clinical_data$dbgap_rnaseq_sample)
  ] ==
    "ACUTE MYELOID LEUKAEMIA (AML) AND RELATED PRECURSOR NEOPLASMS",
  clinical_data$analysisRnaSeq[
    !is.na(clinical_data$dbgap_rnaseq_sample)
  ]
)

aml_contingency

fisher.test(aml_contingency) 

library(dplyr)

# Exome sequencing availability 
clinical_data %>%
  count(exomeSeq, sort = TRUE)

# Exome sequencing analysis eligibility 
clinical_data %>%
  count(analysisExomeSeq, sort = TRUE)

exome_eligibility <- table(
  clinical_data$exomeSeq,
  clinical_data$analysisExomeSeq,
  useNA = "ifany"
)
exome_eligibility

exome_eligibility_by_cohort <- clinical_data %>%
  count(cohort, analysisExomeSeq) %>%
  tidyr::pivot_wider(
    names_from = analysisExomeSeq,
    values_from = n,
    values_fill = 0
  )
exome_eligibility_by_cohort

exome_excluded_record <- clinical_data %>%
  filter(
    exomeSeq == "y",
    analysisExomeSeq == "n"
  ) %>%
  select(
    dbgap_subject_id,
    dbgap_dnaseq_sample,
    cohort,
    dxAtSpecimenAcquisition,
    specificDxAtAcquisition,
    specimenType,
    diseaseStageAtSpecimenCollection,
    exomeSeq,
    analysisExomeSeq
  )
exome_excluded_record
print(exome_excluded_record, width = Inf)

# 1 RNA control categories 
sample_mapping %>%
  count(rna_control, sort = TRUE)

# 2 RNA inclusion flags 
sample_mapping %>%
  count(rna_include_in_analysis, sort = TRUE)

# 3 DNA inclusion flags 
sample_mapping %>%
  count(dna_include_in_analysis, sort = TRUE)

# 4 Drug inclusion flags
sample_mapping %>%
  count(analysisDrug, sort = TRUE)

# 5 Duplication RNA sample identifiers 
sample_mapping %>%
  filter(!is.na(rna_seq_id)) %>%
  count(rna_seq_id) %>%
  filter(n > 1)

library(tidyr)

# 6 Duplicate DNA sample identifiers 
sample_mapping %>%
  filter(!is.na(dna_seq_id)) %>%
  count(dna_seq_id) %>%
  filter(n > 1)

clinical_missingness <- clinical_data %>%
  summarise(
    across(
      everything(),
      ~sum(is.na(.))
    )
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Variable",
    values_to = "Missing_Count"
  ) %>%
  mutate(
    Total_Records = nrow(clinical_data),
    Available_Count = Total_Records - Missing_Count,
    Missing_Percentage = round(
      Missing_Count / Total_Records * 100, 2
    )
  ) %>%
  arrange(desc(Missing_Percentage))

clinical_missingness

# Survival time summary
summary(clinical_data$overallSurvival)

# Count unusual negative survivial values 
clinical_data %>%
  filter(overallSurvival < 0) %>%
  select(
    dbgap_subject_id,
    overallSurvival,
    vitalStatus,
    causeOfDeath
  )

# Survival summary excluding negative values 
clinical_data %>%
  filter(
    !is.na(overallSurvival),
    overallSurvival >=0
  ) %>%
  summarise(
    Records = n(),
    Minimum = min(overallSurvival),
    median = median(overallSurvival),
    Mean = mean(overallSurvival),
    Maximum = max(overallSurvival)
  )

# Important categorical variables
clinical_data %>%
  summarise(
    across(
      c(
        cohort,
        vitalStatus,
        specimenType,
        diseaseStageAtSpecimenCollection,
        ELN2017,
        FLT3.ITD = `FLT3-ITD`,
        NPM1
      ),
      ~n_distinct(., na.rm = TRUE)
    )
  )

cohort_summary <- clinical_data %>%
  summarise(
    Total_Specimen_Records = n(),
    Unique_Patients = n_distinct(dbgap_subject_id),
    Unique_DNA_Samples = n_distinct(
      dbgap_dnaseq_sample, na.rm = TRUE
    ),
    Unique_RNA_Samples = n_distinct(
      dbgap_rnaseq_sample, na.rm = TRUE
    ),
    RNA_Eligible = sum(analysisRnaSeq == "y", na.rm = TRUE),
    Exome_Eligible = sum(analysisExomeSeq == "y", na.rm = TRUE),
    Drug_Eligible = sum(analysisDrug == "y", na.rm = TRUE)
  )

cohort_summary

# Create results directory
dir.create(
  "03_Results/Tables",
  recursive = TRUE,
  showWarnings = FALSE
)

# Export summary tables
write.csv(
  cohort_summary,
  "03_Results/Tables/Cohort_Summary.csv",
  row.names = FALSE
)

write.csv(
  clinical_missingness,
  "03_Results/Tables/Clinical_Missingness.csv",
  row.names = FALSE
)

write.csv(
  exome_excluded_record,
  "03_Results/Tables/Exome_Excluded_Record.csv",
  row.names = FALSE
)

write.csv(
  clinical_rna_eligibility,
  "03_Results/Tables/RNA_Eligibility.csv",
  row.names = FALSE
)

library(ggplot2)
library(dplyr)
library(tidyr)

cohort_distribution <- clinical_data %>%
  count(cohort, name = "Specimen_Records")

cohort_distribution

figure_1 <- ggplot(
  cohort_distribution,
  aes(
    x = cohort,
    y = Specimen_Records,
    fill = cohort
  )
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = Specimen_Records),
    vjust = -0.5,
    size = 4
  ) +
  labs(
    title = "Cohort Distribution Across Beat AML Waves",
    x = "Cohort",
    y = "Number of Specimen Records",
    fill = "Cohort"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    legend.position = "none"
  )

figure_1
ggsave(
  "03_Results/Figure_1_Cohort_Distribution.png",
  figure_1,
  width = 8,
  height = 5,
  dpi = 600
)

data_availability <- data.frame(
  Data_Type = rep(
    c("RNA-seq", "Exome-seq", "Drug screening"),
    each = 2
  ),
  Status = rep(
    c("Available", "Not available"),
    3
  ),
  Count = c(
    698, 244,
    903, 39,
    631, 311
  )
)

data_availability

figure_2 <- ggplot(
  data_availability,
  aes(
    x = Data_Type,
    y = Count,
    fill = Status
  )
) +
  geom_col(
    position = "dodge",
    width = 0.7
  ) +
  geom_text(
    aes(label = Count),
    position = position_dodge(width = 0.7),
    vjust = -0.4,
    size = 4
  ) +
  labs(
    title = "Availability of Molecular and Drug-Screening Data",
    x = "Data Type",
    y = "Number of Specimen Records",
    fill = "Availability"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

figure_2

figure_2
ggsave(
  "03_Results/Figure_2_Availability_of_Molecular_and_Drug-Screening_Data.png",
  figure_2,
  width = 8,
  height = 5,
  dpi = 1500
)

eligibility_data <- data.frame(
  Data_Type = rep(
    c("RNA-seq", "Exome-seq", "Drug screening"),
    each = 2
  ),
  Status = rep(
    c("Available", "Eligible"),
    3
  ),
  Count = c(
    698, 671,
    903, 902,
    631, 631
  )
)

figure_3 <- ggplot(
  eligibility_data,
  aes(
    x = Data_Type,
    y = Count,
    fill = Status
  )
) +
  geom_col(
    position = "dodge",
    width = 0.7
  ) +
  geom_text(
    aes(label = Count),
    position = position_dodge(width = 0.7),
    vjust = -0.4,
    size = 4
  ) +
  labs(
    title = "Molecular Data Availability and Analysis Eligibility",
    x = "Data Type",
    y = "Number of Specimen Records",
    fill = "Data Status"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

figure_3

figure_3
ggsave(
  "03_Results/Figure_3_Molecular_Data_Availability_and_Analysis_Eligibility.png",
  figure_3,
  width = 8,
  height = 5,
  dpi = 1500
)

specimen_distribution <- clinical_data %>%
  count(specimenType, name = "Records") %>%
  mutate(
    Percentage = round(
      Records / sum(Records) * 100, 2
    )
  )

specimen_distribution

figure_4 <- ggplot(
  specimen_distribution,
  aes(
    x = reorder(specimenType, Records),
    y = Records,
    fill = specimenType
  )
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(
      label = paste0(
        Records, " (", Percentage, "%)"
      )
    ),
    hjust = -0.1,
    size = 4
  ) +
  coord_flip() +
  labs(
    title = "Distribution of Specimen Types",
    x = "Specimen Type",
    y = "Number of Specimen Records"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    legend.position = "none"
  ) +
  expand_limits(
    y = max(specimen_distribution$Records) * 1.2
  )

figure_4

figure_4
ggsave(
  "03_Results/Figure_4_Distribution_of_Specimen_Types.png",
  figure_4,
  width = 8,
  height = 5,
  dpi = 1500
)

disease_stage_distribution <- clinical_data %>%
  mutate(
    Disease_Stage = ifelse(
      is.na(diseaseStageAtSpecimenCollection),
      "Missing",
      diseaseStageAtSpecimenCollection
    )
  ) %>%
  count(Disease_Stage, name = "Records") %>%
  mutate(
    Percentage = round(
      Records / sum(Records) * 100, 2
    )
  ) %>%
  arrange(desc(Records))

disease_stage_distribution

figure_5 <- ggplot(
  disease_stage_distribution,
  aes(
    x = reorder(Disease_Stage, Records),
    y = Records,
    fill = Disease_Stage
  )
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(
      label = paste0(
        Records, " (", Percentage, "%)"
      )
    ),
    hjust = -0.1,
    size = 3.8
  ) +
  coord_flip() +
  labs(
    title = "Distribution of Disease Stages at Specimen Collection",
    x = "Disease Stage",
    y = "Number of Specimen Records"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    legend.position = "none"
  ) +
  expand_limits(
    y = max(disease_stage_distribution$Records) * 1.2
  )

figure_5

ggsave(
  "03_Results/Figure_5_Disease_Stage_Distribution.png",
  figure_5,
  width = 9,
  height = 6,
  dpi = 1500
)

clinical_missingness_top20 <- clinical_missingness %>%
  slice_max(
    order_by = Missing_Percentage,
    n = 20,
    with_ties = FALSE
  )

clinical_missingness_top20

figure_6 <- ggplot(
  clinical_missingness_top20,
  aes(
    x = reorder(Variable, Missing_Percentage),
    y = Missing_Percentage
  )
) +
  geom_col(
    fill = "steelblue",
    width = 0.7
  ) +
  geom_text(
    aes(
      label = paste0(Missing_Percentage, "%")
    ),
    hjust = -0.15,
    size = 3.5
  ) +
  coord_flip() +
  labs(
    title = "Clinical Data Missingness Across the Beat AML Cohort",
    subtitle = "Top 20 variables with the highest missing-data percentages",
    x = "Clinical Variables",
    y = "Missing Data (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    )
  ) +
  expand_limits(
    y = max(clinical_missingness_top20$Missing_Percentage) * 1.2
  )

figure_6

ggsave(
  "03_Results/Figure_6_Clinical_Data_Missingness.png",
  figure_6,
  width = 10,
  height = 7,
  dpi = 1500
)

rna_exclusion_summary <- clinical_data %>%
  filter(rnaSeq == "y") %>%
  group_by(specimenType) %>%
  summarise(
    Total = n(),
    Eligible = sum(analysisRnaSeq == "y", na.rm = TRUE),
    Excluded = sum(analysisRnaSeq == "n", na.rm = TRUE),
    Exclusion_Percentage = round(
      Excluded / Total * 100, 2
    ),
    .groups = "drop"
  )

rna_exclusion_summary

figure_7 <- ggplot(
  rna_exclusion_summary,
  aes(
    x = reorder(specimenType, Exclusion_Percentage),
    y = Exclusion_Percentage
  )
) +
  geom_col(
    fill = "steelblue",
    width = 0.65
  ) +
  geom_text(
    aes(
      label = paste0(
        Excluded, "/", Total,
        " (", Exclusion_Percentage, "%)"
      )
    ),
    hjust = -0.1,
    size = 4
  ) +
  coord_flip() +
  labs(
    title = "RNA-seq Analysis Exclusion Across Specimen Types",
    x = "Specimen Type",
    y = "Excluded Records (%)"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  ) +
  expand_limits(
    y = max(rna_exclusion_summary$Exclusion_Percentage) * 1.3
  )

figure_7

ggsave(
  "03_Results/Figure_7_RNAseq_Exclusion.png",
  figure_7,
  width = 9,
  height = 5,
  dpi = 1500
)































































