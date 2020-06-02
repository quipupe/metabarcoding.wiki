## Setup
```
library(vegan)
library(phyloseq)
#library(Biostrings)
library(ggplot2)
library(DESeq2)
library(dendextend)
#Instalr DESeq2
BiocManager::install("DESeq2")
BiocManager::install("S4Vectors")
remove.packages("S4Vectors")
setwd("/Users/pipor/Desktop/agua/")
library("plyr")
```

Read the ASV .tsv file
```
tax_tab <- as.matrix(read.table("ASVs_taxonomy_final.tsv", header=T,
                                row.names=1, check.names=F, sep="\t"))
head(tax_tab)
      Kingdom    Phylum             Class                
ASV_1 "Bacteria" "Campilobacterota" "Campylobacteria"    
ASV_2 "Bacteria" "Fusobacteriota"   "Fusobacteriia"      
ASV_3 "Bacteria" "Bacteroidota"     "Bacteroidia"        
ASV_4 "Bacteria" "Proteobacteria"   "Gammaproteobacteria"
ASV_5 "Bacteria" "Proteobacteria"   "Gammaproteobacteria"
ASV_6 "Bacteria" "Bacteroidota"     "Bacteroidia"        
      Order               Family              Genus           
ASV_1 "Campylobacterales" "Arcobacteraceae"   "Arcobacter"    
ASV_2 "Fusobacteriales"   "Leptotrichiaceae"  "Hypnocyclicus" 
ASV_3 "Flavobacteriales"  "Flavobacteriaceae" "Flavobacterium"
ASV_4 "Alteromonadales"   "Alteromonadaceae"  "Alteromonas"   
ASV_5 "Aeromonadales"     "Aeromonadaceae"    "Aeromonas"     
ASV_6 "Bacteroidales"     "Paludibacteraceae" "Paludibacter"


tax_tab_sp <- as.matrix(read.table("ASVs_taxonomy_final_sp.tsv", header=T,
                                row.names=1, check.names=F, sep="\t"))
head(tax_tab_sp)
      Genus            Species        
ASV_1 "Arcobacter"     "cryaerophilus"
ASV_2 NA               NA             
ASV_3 "Flavobacterium" "succinicans"  
ASV_4 "Alteromonas"    NA             
ASV_5 "Aeromonas"      NA             
ASV_6 NA               NA
```
Bind the main table with the species table
```
tax_tab_ok <- cbind(tax_tab, tax_tab_sp)
tax_tab_ok <- tax_tab_ok[,-7]
head(tax_tab_ok)
```

Metadata
```
metadata<-read.csv("metadata.csv", header=T, row.names=1,
          check.names=F, sep=",")
metadata
metadata$color_Lima <- as.character(metadata$color_Lima)
metadata$color_type <- as.character(metadata$color_type)
```
#Previo este paso cambie los nombres largos de las muestras 0102_R1_etc
#por los nombres de las localidades como estan en la metadata primera columna
count_tab <- read.csv("ASVs_counts_final.csv", header=T, row.names=1,
                        check.names=F)
ncol(count_tab)
head(count_tab)
#tiene 18 columnas pero no usaremos 0107
#count_tab2<-count_tab[,-6]
#ncol(count_tab2)
#count_tab2

## DESeq2
```
deseq_counts <- DESeqDataSetFromMatrix(count_tab, colData = metadata, design = ~type)
?DESeqDataSetFromMatrix

deseq_counts <- estimateSizeFactors(deseq_counts, type = "poscounts")
deseq_counts_vst <- varianceStabilizingTransformation(deseq_counts)

# and here is pulling out our transformed table

vst_trans_count_tab <- assay(deseq_counts_vst)
vst_trans_count_tab
```
Calculating our Euclidean distance matrix
```
euc_dist <- dist(t(vst_trans_count_tab))
euc_clust <- hclust(euc_dist, method="ward.D2")
plot(euc_clust)
```
I like to change them to dendrograms for two reasons:
1) it's easier to color the dendrogram plot by groups
2) if wanted you can rotate clusters with the rotate() 
function of the dendextend package
```
euc_dend <- as.dendrogram(euc_clust, hang=0.1)
dend_cols <- as.character(metadata$color_type[order.dendrogram(euc_dend)])
labels_colors(euc_dend) <- dend_cols
plot(euc_dend, ylab="VST Euc. dist.")
```
<img src="" width="1000">
<img src="" width="1000">
<img src="" width="1000">
<img src="" width="1000">