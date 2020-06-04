## Setup
```
library(vegan)
library(phyloseq)
library(ggplot2)
library(DESeq2)
library(dendextend)
library("plyr")

#Install other packages
BiocManager::install("phyloseq")
BiocManager::install("DESeq2")
devtools::install_github("gmteunisse/Fantaxtic")

setwd("/Users/pipor/Desktop/agua/")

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
      Species        
ASV_1 "cryaerophilus"
ASV_2 NA             
ASV_3 "succinicans"  
ASV_4 NA             
ASV_5 NA             
ASV_6 NA
```

## Metadata
```
metadata<-read.csv("metadata.csv", header=T, row.names=1,
          check.names=F, sep=",")
metadata
metadata$color_Lima <- as.character(metadata$color_Lima)
metadata$color_type <- as.character(metadata$color_type)

#Previo este paso cambie los nombres largos de las muestras 0102_R1_etc
#por los nombres de las localidades como estan en la metadata primera columna
count_tab <- read.csv("ASVs_counts_final.csv", header=T, row.names=1,
                        check.names=F)
ncol(count_tab)
head(count_tab)
      San_Mateo_1 San_Mateo_2 Tamboraque Hidroelectrica Santa_Eulalia
ASV_1          72          50       1929            355          1950
ASV_2       19732       21826      10115          25841           614
ASV_3          17         215         21             78             9
ASV_4           0           0          0              0             0
ASV_5          22          17        163             45            42
ASV_6        8441        6763       1921           5972            84
      Chacahuaro Chaclacayo Huachipa Pte_Libertadores Pte_Nuevo
ASV_1        441       5853     1788            37277     26474
ASV_2       1166       1231      240             2517      2324
ASV_3      22124       6959     2309             1025      1005
ASV_4          0          0        0                0         0
ASV_5         60        513      254            10025      2386
ASV_6        411        107       47               10        11
      Pte_Universitaria Pte_Faucett Pte_Gambeta Playa_Chucuito Playa_LaPunta
ASV_1             27517       25264       25288             47             0
ASV_2              7129        6485        7697              0             0
ASV_3              4915        5626        5771              0             0
ASV_4                 0           0           0             15          1203
ASV_5              3203        4569        4179              0             1
ASV_6                19          21          30              0             0
      Humedal_Arenilla Playa_Herradura
ASV_1                3               5
ASV_2                0               0
ASV_3                0               0
ASV_4            31040             458
ASV_5                0               0
ASV_6                0               0
```

## DESeq2
```
deseq_counts <- DESeqDataSetFromMatrix(count_tab, colData = metadata, design = ~type)
?DESeqDataSetFromMatrix

deseq_counts <- estimateSizeFactors(deseq_counts, type = "poscounts")
deseq_counts_vst <- varianceStabilizingTransformation(deseq_counts)

#and here is pulling out our transformed table

vst_trans_count_tab <- assay(deseq_counts_vst)
vst_trans_count_tab
```
Calculating our Euclidean distance matrix
```
euc_dist <- dist(t(vst_trans_count_tab))
euc_clust <- hclust(euc_dist, method="ward.D2")
plot(euc_clust)
```
Change them to dendrograms
```
euc_dend <- as.dendrogram(euc_clust, hang=0.1)
dend_cols <- as.character(metadata$color_type[order.dendrogram(euc_dend)])
labels_colors(euc_dend) <- dend_cols
plot(euc_dend, ylab="VST Euc. dist.")
```
Colored by type (in Metadata:River or Sea)
<img src="https://user-images.githubusercontent.com/65085733/83544591-c641cb00-a4c3-11ea-9892-ec1ec7963fbc.png" width="800">

Location
```
dend_cols <- as.character(metadata$color_Lima[order.dendrogram(euc_dend)])
labels_colors(euc_dend) <- dend_cols
plot(euc_dend, ylab="VST Euc. dist.")
```
Colored by location (in Metadata: Regional, Metropolitan, Coastal, Wetland)
<img src="https://user-images.githubusercontent.com/65085733/83544837-1e78cd00-a4c4-11ea-9453-40d3770b7de5.png" width="800">

## Phyloseq
Making our phyloseq object with transformed table
```
vst_count_phy <- otu_table(vst_trans_count_tab, taxa_are_rows=T)
sample_info_tab_phy <- sample_data(metadata)
vst_physeq <- phyloseq(vst_count_phy, sample_info_tab_phy)
```
Generating and visualizing the PCoA with phyloseq
```
vst_pcoa <- ordinate(vst_physeq, method="MDS", distance="euclidean")
eigen_vals <- vst_pcoa$values$Eigenvalues 
```
Allows us to scale the axes according to their magnitude of separating apart the samples
```
write.table(vst_pcoa$vectors, "MDS.tab")
write.table(vst_pcoa$values, "MDS_values.tab")
#with locality labels
plot_ordination(vst_physeq, vst_pcoa, color="position") + 
  geom_point(size=1) + labs(col="Location") + 
  geom_text(aes(label=rownames(metadata), hjust=0.3, vjust=-0.4)) + 
  coord_fixed(sqrt(eigen_vals[2]/eigen_vals[1])) + ggtitle("MDS") + 
  scale_color_manual(values=unique(metadata$color_Lima[order(metadata$position)])) + 
  theme(legend.position="none")
#no labels
plot_ordination(vst_physeq, vst_pcoa, color="position") + 
  geom_point(size=6) + labs(col="Location") + 
    coord_fixed(sqrt(eigen_vals[2]/eigen_vals[1])) + ggtitle("MDS") + 
  scale_color_manual(values=unique(metadata$color_Lima[order(metadata$position)])) + 
  theme(legend.position="none")
```
No labels
<img src="https://user-images.githubusercontent.com/65085733/83588627-6e34b400-a517-11ea-912f-c8c1c42ad306.png" width="800">

## Counting taxa
First we need to create a phyloseq object using our un-transformed count table
```
count_tab_phy <- otu_table(count_tab, taxa_are_rows=T)
tax_tab_phy <- tax_table(tax_tab_ok)
ASV_physeq <- phyloseq(count_tab_phy, tax_tab_phy, sample_info_tab_phy)

sample_names(sample_info_tab_phy)
sample_names(tax_tab_phy)
sample_names(count_tab_phy)

#coun ASVs per locality
sum(count_tab$LOCALITY)
San_Mateo_1	104297
San_Mateo_2	109637
Tamboraque	92763
Hidroelectrica	123025
Santa_Eulalia	82149
Chacahuaro	106421
Chaclacayo	79992
Huachipa	76224
Pte_Libertadores	116494
Pte_Nuevo	92923
Pte_Universitaria	101995
Pte_Faucett	104639
Pte_Gambeta	108690
Playa_Chucuito	70321
Playa_LaPunta	63099
Humedal_Arenilla	115228
Playa_Herradura	83048
```

Now we can call the `plot_richness()` function on our phyloseq object
```
#Usign Chao1 and Shannon
#River and sea
plot_richness(ASV_physeq, color="type", measures=c("Chao1", "Shannon")) + 
  scale_color_manual(values=unique(metadata$color_type[order(metadata$type)])) +
  theme(legend.title = element_blank())

#4 localities (out of Lima, within Lima, coastal and wetland)
plot_richness(ASV_physeq, color="position", measures=c("Chao1", "Shannon")) + 
  scale_color_manual(values=unique(metadata$color_Lima[order(metadata$position)])) +
  theme(legend.title = element_blank())
```
plot by grouping sample types while still coloring by the characteristics column
```
plot_richness(ASV_physeq, x="type", color="position", measures=c("Chao1", "Shannon")) + 
  scale_color_manual(values=unique(metadata$color_Lima[order(metadata$color_Lima)])) +
  theme(legend.title = element_blank())
```
Another way to plot Shannon and Simpson diversity indexes
```
plot_richness(ASV_physeq, x="type", color="position", measures=c("Shannon", "Simpson")) + 
  scale_color_manual(values=unique(metadata$color_Lima[order(metadata$position)])) +
  theme_bw() + geom_point(size = 6) + theme(strip.text.x = element_text(size=15)) +
  theme(axis.title.x = element_text(size = 13), 
        axis.title.y = element_text(size = 13)) +
  theme(axis.text.x = element_text(size = 15), 
        axis.text.y = element_text(size = 15)) + 
  theme(legend.title = element_text(size=15, face="bold")) +
  theme(legend.text = element_text(size=15))
```
<img src="https://user-images.githubusercontent.com/65085733/83588387-e8b10400-a516-11ea-8796-3bf5e5dadd00.png" width="800">

```
estimate_richness(ASV_physeq, measures=c("Shannon", "Simpson"))
                   Shannon   Simpson
San_Mateo_1       5.490584 0.9546541
San_Mateo_2       5.510139 0.9532328
Tamboraque        5.968867 0.9813317
Hidroelectrica    5.745525 0.9502112
Santa_Eulalia     6.802681 0.9944766
Chacahuaro        6.087399 0.9506682
Chaclacayo        6.125281 0.9832655
Huachipa          6.509270 0.9931446
Pte_Libertadores  4.282142 0.8863411
Pte_Nuevo         4.732768 0.9119424
Pte_Universitaria 4.641927 0.9167310
Pte_Faucett       4.772254 0.9307823
Pte_Gambeta       4.868543 0.9344456
Playa_Chucuito    3.539561 0.9216833
Playa_LaPunta     5.054006 0.9836690
Humedal_Arenilla  4.407355 0.9187506
Playa_Herradura   4.506901 0.9733228
```