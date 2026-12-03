packages<-c("data.table", "readxl", "dplyr", "ggplot2", "tidyr", "stringer")
for (p in packages){
  if (!requireNamespace(p, quietly = TRUE)){
    install.packages(p)
  }
}
library(data.table)
library(readxl)
library(dplyr)
library(ggplot2)
library(tidyr)
library(stringr)

getwd()

files <- c(
  "beataml_wv1to4_clinical.xlsx",
  "beataml_waves1to4_sample_mapping.xlsx",
  "beataml_wes_wv1to4_mutations_dbgap.txt",
  "beataml_waves1to4_norm_exp_dbgap.txt",
  "beataml_probit_curve_fits_v4_dbgap.txt",
  "beataml_wv1to4_raw_inhibitor_v4_dbgap.txt",
  "beataml2_manuscript_vg_cts.xlsx",
  "merged_older_wgcna_kme.RData",
  "beataml_waves1to4_counts_dbgap.txt"
)

#File inventory 
inventory <-data.frame(
  File=files,
  Exists=file.exists(files),
  Size_MB=round(
    file.info(files)$size/(1024^2), 2
  )
)
print(inventory, row.names = FALSE)

text_files <- c(
  "beataml_wes_wv1to4_mutations_dbgap.txt",
  "beataml_waves1to4_norm_exp_dbgap.txt",
  "beataml_probit_curve_fits_v4_dbgap.txt",
  "beataml_wv1to4_raw_inhibitor_v4_dbgap.txt"
)

for (f in text_files) {
  
  cat("\n====================================\n")
  cat("FILE:", f, "\n")
  cat("====================================\n")
  
  if (file.exists(f)) {
#Reading header and avoiding loading full dataset 
header<-fread(
  f,
  nrows = 0,
  data.table = FALSE, 
  showProgress = FALSE
)

cat("Number of columns:", ncol(header), "\n")    
cat("column names:\n")
print(names(header))
  } else {
    cat("FILE NOT FOUND\n")
  }
}

excel_files <- c(
  "beataml_wv1to4_clinical.xlsx",
  "beataml_waves1to4_sample_mapping.xlsx",
  "beataml2_manuscript_vg_cts.xlsx",
  "beataml_drug_families.xlsx"
)

for (f in excel_files) {
  
  cat("\n====================================\n")
  cat("FILE:", f, "\n")
  cat("====================================\n")
  
  if (file.exists(f)) {
    
    sheets <- excel_sheets(f)
    
    cat("Available sheets:\n")
    print(sheets)
print(sheets)

first_sheet <- read_excel(
  f,
  sheet = sheets[1],
  n_max = 0
)

cat("Column names:\n")
print(names(first_sheet))
  }
}


wgcna_env <- new.env()
load("merged_older_wgcna_kme.RData",
     envir = wgcna_env)
?load
args(load)
ls(envir = wgcna_env)

list.files()

list.files(pattern ="merged_older")
load("merged_older_wgcna_kme.RData",
     envir = wgcna_env)

loaded_objects <- load(
  "merged_older_wgcna_kme.RData",
  envir = wgcna_env
)

print(loaded_objects)
ls(envir = wgcna_env)
?load
args(load)

class(wgcna_env$cur.map)
class(wgcna_env$mod.map)
str(wgcna_env$cur.map)
str(wgcna_env$mod.map)
head(wgcna_env$cur.map)
head(wgcna_env$mod.map)

table(wgcna_env$cur.map$cur_labels)
summary(wgcna_env$cur.map$kme)
head(wgcna_env$cur.map[order(-kme)])
head(wgcna_env$cur.map[order(kme)])

hist(wgcna_env$cur.map$kme)

hist(
  wgcna_env$cur.map$kme,
  breaks = 30,
  main = "Distribution of Module Membership",
  xlab = "Module Eigengene-based connectivity (kme)",
  ylab = "Number of Genes"
)

summary(wgcna_env$cur.map[cur_labels=="M6"]$kme)
summary(wgcna_env$cur.map[cur_labels=="M14"]$kme)

M6_genes<-wgcna_env$cur.map[cur_labels=="M6"]
head(M6_genes)
nrow(M6_genes)
M6_gene_symbols<-M6_genes$display_label
print(M6_gene_symbols)
head(M6_genes[order(-kme)],15)
sum(M6_genes$kme>0.8)
mean(M6_genes$kme>0.8)*100

M6_high_kme<-M6_genes[kme>0.8]
nrow(M6_high_kme)
head(M6_high_kme[order(-kme)],10)

length(M6_gene_symbols)
length(unique(M6_gene_symbols))
M6_high_kme_symbols<-M6_high_kme$display_label
head(M6_high_kme_symbols)

head(M6_high_kme_symbols,20)
grep("^AC|^RP11|^AL", M6_gene_symbols, value = TRUE)

"org.Hs.eg.db"%in%rownames(installed.packages())
"AnnotationDbi"%in%rownames(installed.packages())

if(!requireNamespace("BiocManager", quietly = TRUE)){
  install.packages("BiocManager")
}

BiocManager::install("org.Hs.eg.db", ask = FALSE, update = FALSE)
"BiocManager" %in% rownames(installed.packages())
BiocManager::install("org.Hs.eg.db",
                     ask = FALSE,
                     update = FALSE)
options(repos = BiocManager::repositories())
BiocManager::repositories()
install.packages(
  "blob",
  repos = "https://cloud.r-project.org",
  type = "binary"
)
BiocManager::install(
  c("RSQLite", "AnnotationDbi", "org.Hs.eg.db"),
  ask = FALSE,
  update = FALSE,
  type = "binary"
)

library(AnnotationDbi)

options(repos = BiocManager::repositories())
BiocManager::install(
  "org.Hs.eg.db",
  ask = FALSE,
  update = FALSE
)
library(org.Hs.eg.db)
keytypes(org.Hs.eg.db)
columns(org.Hs.eg.db)

test_genes <- c("NCF2", "CD14", "FGR", "CYBB", "BCL2A1")
AnnotationDbi::select(
  org.Hs.eg.db,
  keys = test_genes,
  keytype = "SYMBOL",
  columns = c("ENTREZID", "GENENAME")
)

M6_annotation<-AnnotationDbi::select(
  org.Hs.eg.db,
  keys = M6_gene_symbols,
  keytype = "SYMBOL",
  columns = c("ENTREZID",("GENENAME"))
)
dim(M6_annotation)
head(M6_annotation,10)
sum(!is.na(M6_annotation$ENTREZID))
sum(is.na(M6_annotation$ENTREZID))
M6_unmapped<-M6_annotation$SYMBOL[
  is.na(M6_annotation$ENTREZID)
]
M6_unmapped

M6_entrez<-na.omit(M6_annotation$ENTREZID)
length(M6_entrez)
anyDuplicated(M6_entrez)

AnnotationDbi::select(
  org.Hs.eg.db,
  keys = M6_unmapped,
  keytype = "ALIAS",
  columns = c("SYMBOL","ENTREZID",'GENENAME')
)

M6_alias_annotation<-AnnotationDbi::select(
  org.Hs.eg.db,
  keys = M6_unmapped,
  keytype = "ALIAS",
  columns = c("SYMBOL","ENTREZID","GENENAME")
)

M6_alias_mapped<-M6_alias_annotation[
  !is.na(M6_alias_annotation$ENTREZID),
]
dim(M6_alias_mapped)
M6_alias_mapped

M6_entrez_updated<-unique(c(
  as.character(M6_entrez),
  as.character(M6_alias_mapped$ENTREZID)
))
length(M6_entrez_updated)
anyDuplicated(M6_entrez_updated)

list.files()
readLines("beataml_waves1to4_norm_exp_dbgap.txt",n=5)
library(data.table)
norm_exp<-fread(
  "beataml_waves1to4_norm_exp_dbgap.txt",
  select = c("stable_id","display_label","description","biotype"),
  nrows = 10
)
dim(norm_exp)
norm_exp
norm_metadata<-fread(
  "beataml_waves1to4_norm_exp_dbgap.txt",
  select = c("stable_id","display_label","description","biotype")
)
dim(norm_metadata)
table(norm_metadata$biotype)
sum(duplicated(norm_metadata$display_label))
length(unique(wgcna_env$cur.map$display_label))
sum(wgcna_env$cur.map$display_label%in% norm_metadata$display_label)
sum(!(wgcna_env$cur.map$display_label %in% norm_metadata$display_label))

cur_gene_metadata<-merge(
  wgcna_env$cur.map,
  norm_metadata,
  by.x="display_label",
  by.y="display_label"
)
table(cur_gene_metadata$biotype)
dim(cur_gene_metadata)
M6_metadata<-cur_gene_metadata[
  cur_gene_metadata$cur_labels=="M6"
]
dim(M6_metadata)
table(M6_metadata$biotype)
M6_pc_symbols<-M6_metadata$display_label[
  M6_metadata$biotype=="protein_coding"
]
length(M6_pc_symbols)
wgcna_pc_symbols<-cur_gene_metadata$display_label[
  cur_gene_metadata$biotype=="protein_coding"
]
length(wgcna_pc_symbols)
length(unique(wgcna_pc_symbols))

WGCNA_pc_annotation<-AnnotationDbi::select(
  org.Hs.eg.db,
  keys = wgcna_pc_symbols,
  keytype = "SYMBOL",
  columns = c("ENTREZID","GENENAME")
)
dim(WGCNA_pc_annotation)
sum(!is.na(WGCNA_pc_annotation$ENTREZID))
sum(duplicated(WGCNA_pc_annotation$SYMBOL))
WGCNA_pc_annotation[
  duplicated(WGCNA_pc_annotation$SYMBOL)|
  duplicated(WGCNA_pc_annotation$SYMBOL, fromLast=TRUE),
]
WGCNA_pc_entrez<-na.omit(
  WGCNA_pc_annotation$ENTREZID
)
length(WGCNA_pc_entrez)
length(unique(WGCNA_pc_entrez))
WGCNA_pc_annotation_clean<-WGCNA_pc_annotation[
  !(WGCNA_pc_annotation$SYMBOL=="HBD"&
      WGCNA_pc_annotation$ENTREZID=="100187828"),
]
WGCNA_pc_annotation_clean<-unique(
  na.omit(WGCNA_pc_annotation_clean$ENTREZID)
)
length(WGCNA_pc_annotation_clean)
anyDuplicated(WGCNA_pc_annotation_clean)

M6_pc_annotation<-AnnotationDbi::select(
  org.Hs.eg.db,
  keys = M6_pc_symbols,
  keytype = "SYMBOL",
  columns = c("ENTREZID","GENENAME")
)

WGCNA_pc_entrez_clean<-unique(
  na.omit(WGCNA_pc_annotation_clean$ENTREZID)
)

class(WGCNA_pc_annotation_clean)
str(WGCNA_pc_annotation_clean)
class(WGCNA_pc_entrez)
class(WGCNA_pc_annotation)

sum(M6_pc_entrez %in% WGCNA_pc_annotation_clean)
length(M6_pc_entrez)
setdiff(M6_pc_entrez, WGCNA_pc_annotation_clean)

"clusterProfiler" %in% rownames(installed.packages())
BiocManager::install("clusterProfiler", ask=FALSE, update = FALSE)
library(clusterProfiler)
install.packages(
  "ggiraph",
  repos = "https://cloud.r-project.org",
  type = "binary"
)
install.packages(
  "fontBitstreamVera",
  repos = "https://cloud.r-project.org",
  type = "binary"
)
library(ggiraph)
packageVersion("ggiraph")
packageVersion("clusterProfiler")

M6_GO_BP<- enrichGO(
  gene = M6_pc_entrez,
  universe = WGCNA_pc_annotation_clean,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)
library(org.Hs.eg.db)
M6_GO_BP_results<-as.data.frame(M6_GO_BP)
dim(M6_GO_BP_results)
head(M6_GO_BP_results, 10)

M6_GO_BP_sorted<-M6_GO_BP_results[
  order(M6_GO_BP_results$p.adjust),
]

head(M6_GO_BP_sorted[,c(
  "Description",
  "GeneRatio",
  "BgRatio",
  "FoldEnrichment",
  "p.adjust",
  "Count",
  "geneID"
)],20)

colnames(M6_GO_BP_sorted)

top20_gene_lists<-strsplit(
  M6_GO_BP_sorted$geneID[1:20],
  "/"
)
top20_gene_frequency<-sort(
  table(unlist(top20_gene_lists)),
  decreasing=TRUE
)
head(top20_gene_frequency,20)
top20_recurring_symbols<-names(
  head(top20_gene_frequency, 20)
)

M6_recurring_gene_info<-M6_genes[
  M6_genes$display_label %in% top20_recurring_symbols,
]
M6_recurring_gene_info<-M6_recurring_gene_info[
  order(-M6_recurring_gene_info$kme),
]
M6_recurring_gene_info[,c("display_label","kme")]

M6_recurring_gene_info$GO_term_frequency<-as.integer(
  top20_gene_frequency[
    M6_recurring_gene_info$display_label
  ]
)
M6_recurring_gene_info<-M6_recurring_gene_info[
  order(
    -M6_recurring_gene_info$GO_term_frequency,
    -M6_recurring_gene_info$kme
  ),
]
M6_recurring_gene_info[
  ,
  c("display_label","GO_term_frequency","kme")
]





