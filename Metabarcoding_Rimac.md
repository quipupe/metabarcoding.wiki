## Setup
Set working directory
```
setwd("/Users/pipor/Desktop/agua/")
```
Create a variable `samples`
samples <- scan("samples", what="character")

Create two variables `forward_reads` and `reverse_reads` adding _R1 or _R2 files to the `samples` variable 
```
forward_reads <- paste0(samples, "_R1_001.fastq.gz")
reverse_reads <- paste0(samples, "_R2_001.fastq.gz")
```
I am using 17 samples
```
0102_S23_L001_R1_filtered2.fq.gz
0103_S24_L001_R1_filtered2.fq.gz
0104_S25_L001_R1_filtered2.fq.gz
0105_S26_L001_R1_filtered2.fq.gz
0106_S27_L001_R1_filtered2.fq.gz

0108b_S30_L001_R1_filtered2.fq.gz
0109_S31_L001_R1_filtered2.fq.gz
0110_S36_L001_R1_filtered2.fq.gz
0201_S17_L001_R1_filtered2.fq.gz
0202_S18_L001_R1_filtered2.fq.gz

0203_S19_L001_R1_filtered2.fq.gz
0204_S20_L001_R1_filtered2.fq.gz
0205_S21_L001_R1_filtered2.fq.gz
0301_S7_L001_R1_filtered2.fq.gz
0302_S8_L001_R1_filtered2.fq.gz

0303_S9_L001_R1_filtered2.fq.gz
0310_S16_L001_R1_filtered2.fq.gz
```
Link to the [medata](https://docs.google.com/spreadsheets/d/1Ds3vE0g5erQRhI0-PdhGmc8-_NkZX7_hJm1P5Uw_eds/edit?usp=sharing)

## Quality plots
Make the quality plot
```
plotQualityProfile(forward_reads)
plotQualityProfile(reverse_reads)
```
Create two variables for the filtered files
```
filtered_forward_reads2 <- paste0(samples, "_R1_filtered2.fq.gz")
filtered_reverse_reads2 <- paste0(samples, "_R2_filtered2.fq.gz")
```
Check again the quality plot. Reads length is 250 nt.
Forward is OK so I wont trim it (250). Reverse should be trim in the last 25 nt.
```
filtered_out <- filterAndTrim(forward_reads, filtered_forward_reads, reverse_reads, filtered_reverse_reads, maxEE=c(2,2), rm.phix=TRUE, truncLen=c(250,225))
filtered_out
```
In Linux, I checked for Illumina adapter contamination, first. 
Check this contamination before, if possible.
```
Forward (17 nt)
CCTACGGGTGGCAGCAG
Reverse (21 nt)
GACTACHVGGGTATCTAATCC
filtered_outF<-filterAndTrim(filtered_forward_reads, filtered_forward_reads2, trimLeft = 17)
filtered_outR<-filterAndTrim(filtered_reverse_reads, filtered_reverse_reads2, trimLeft = 21)
```
More help: https://rdrr.io/bioc/dada2/man/filterAndTrim.html

Makte the quality plot for the filtered reads
```
plotQualityProfile(filtered_forward_reads2)
plotQualityProfile(filtered_reverse_reads2)
```
Forward
<img src="https://user-images.githubusercontent.com/65085733/83513490-7d741d00-a497-11ea-93f9-e1c5273d919d.png" width="1000">

Numbers should be the same for Forward and Reverse
```
Reads: 186801
Reads: 198011
Reads: 188588
Reads: 204425
Reads: 179235

Reads: 193779
Reads: 153272
Reads: 153694
Reads: 215074
Reads: 182842

Reads: 194925
Reads: 200107
Reads: 180990
Reads: 152652
Reads: 165475

Reads: 181058
Reads: 180935
```
The filtered forward length should be around `250-17=233` and the reverse, `225-21=204`

## Error learning
```
err_forward_reads <- learnErrors(filtered_forward_reads2, multithread = T, verbose = T)
err_reverse_reads <- learnErrors(filtered_reverse_reads2, multithread = T, verbose = T)
```
## Dereplication
```
derep_forward <- derepFastq(filtered_forward_reads2, verbose=TRUE)
names(derep_forward) <- samples
derep_reverse <- derepFastq(filtered_reverse_reads2, verbose=TRUE)
names(derep_reverse) <- samples
```

## DADA, inferring ASVs
Multithread option works only in Linux
```
dada_forward <- dada(derep_forward, err=err_forward_reads, pool="pseudo", multithread = T, verbose =T)
dada_reverse <- dada(derep_reverse, err=err_reverse_reads, pool="pseudo", multithread = T, verbose =T)
```

Merge forward and reverse, overlapping = 10 
```
merged_amplicons_ov10 <- mergePairs(dada_forward, derep_forward, dada_reverse, derep_reverse, trimOverhang=TRUE, minOverlap = 10)
seqtab_ov10 <- makeSequenceTable(merged_amplicons_ov10)
table(nchar(getSequences(seqtab_ov10)))
dim(seqtab_ov10) #17 154548
```
The contig length should be around 450 - 460 nt. But, as we trimmed 17 + 21 bases, we got 40 nt less.
The V3-V4 region is variable so we could find some length differences.
```
hist(nchar(getSequences(seqtab_ov10)), main="Distribution of sequence lengths")
```
<img src="https://user-images.githubusercontent.com/65085733/83516150-34729780-a49c-11ea-9ecd-20dc085a0ae4.png" width="800">

Create a new variable using this csv
filtered_out_final <- read.csv("filtered_out_final.csv", header =T, row.names=1)

## Summary
```
getN <- function(x) sum(getUniques(x))
summary_tab_pre <- data.frame(row.names=samples, dada2_input=filtered_out_final[,1],
                          filtered=filtered_out_final[,2], dada_f=sapply(dada_forward, getN),
                          dada_r=sapply(dada_reverse, getN), merged=sapply(merged_amplicons_ov10, getN))
summary_tab_pre
```
How to save and load the environment (1.5 Gb)
```
save.image("C:/Users/pipor/Desktop/agua/environment.RData")
load('environment.RData')
```

Use R in Ubuntu, when you find problems  to install packages use 
```
Sys.setenv(R_INSTALL_STAGED = FALSE)
```

## Chimera removal
```
seqtab.nochim <- removeBimeraDenovo(seqtab_ov10, verbose=T, multithread = T)
sum(seqtab.nochim)/sum(seqtab_ov10) #[1] 0.7055016 
hist(nchar(getSequences(seqtab.nochim)), main="Distribution of sequence lengths")
table(nchar(getSequences(seqtab.nochim)))
dim(seqtab.nochim) #17 18156
```
<img src="https://user-images.githubusercontent.com/65085733/83517098-eb234780-a49d-11ea-8ede-d3906246286b.png" width="1000">

There are two modes ~400/427 nt. I will use reads from 396 to 427 nt because of length variation in the V3-V4 marker.
```
seqtab.nochim_cut <- seqtab.nochim[,nchar(colnames(seqtab.nochim)) %in% 396:427]
hist(nchar(getSequences(seqtab.nochim_cut)), main="Distribution of sequence lengths")
dim(seqtab.nochim_cut) #17 18087

summary_tab_post <- data.frame(row.names=samples, dada2_input=filtered_out_final[,1],
                          filtered=filtered_out_final[,2], dada_f=sapply(dada_forward, getN),
                          dada_r=sapply(dada_reverse, getN), merged=sapply(merged_amplicons_ov10, getN),
                          nonchim=rowSums(seqtab.nochim), nonchim_cut=rowSums(seqtab.nochim_cut),
                          final_perc_reads_retained=round(rowSums(seqtab.nochim_cut)/filtered_out_final[,1]*100, 1))
summary_tab_post
```
write.table(summary_tab_post, "summary_final", sep="\t")

#taxonomia 18 de abril
#se hace la taxonomia comparando contra la base de datos silva
taxa <- assignTaxonomy(seqtab.nochim_cut, "silva_nr_v138_train_set.fa.gz", tryRC=T, multithread = T, verbose = T)

#el parametro inicial de identificacion es bootstrap 50
#hare un nuevo elemento con bootstrap 70
taxa70 <- assignTaxonomy(seqtab.nochim_cut, "silva_nr_v138_train_set.fa.gz", minBoot = 70, tryRC=T, multithread = T, verbose = T)

#check las asignaciones
head(unname(taxa))
tail(unname(taxa))
head(unname(taxa70))
tail(unname(taxa70))

#cuantos NA o no asignaciones hay
sum(is.na(taxa[,5])) #4040 Familia
sum(is.na(taxa[,6])) #8295 Genero
sum(is.na(taxa[,5])) #5367 Familia
sum(is.na(taxa[,6])) #9921 Genero
dim(taxa) #18087 6
#La diferencia entre taxa y taxa70 son mil datos menos, no me parece tanto
#c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
#asignar especies
taxa70_sp <- assignSpecies(seqtab.nochim_cut, "silva_species_assignment_v138.fa.gz", n=1000, tryRC=T, verbose = T)
#658 out of 18087 were assigned to the species level.
taxa70_sp <- assignSpecies(seqtab.nochim_cut, "silva_species_assignment_v138.fa.gz", n=1000, tryRC=T, verbose = T)

#Asignar multi especies
taxa70_sp_multi <- assignSpecies(seqtab.nochim_cut, "silva_species_assignment_v138.fa.gz", allowMulti = T, n=1000, tryRC=T, verbose = T)
#1079 out of 18087 were assigned to the species level.




<img src="" width="1000">
<img src="" width="1000">
<img src="" width="1000">
<img src="" width="1000">