## Setup
In RStudio, set working directory
```
setwd("/Users/pipor/Desktop/agua/")

#If you are in Linux the command is 
#setwd('/mnt/c/Users/pipor/Desktop/agua/river')
```
Create a file called `names.txt` with the sample name information (30)
```
cat names.txt
01.Chicla
02.San_Mateo
03.Tamboraque
04.Huanchor
05.Chacahuaro
06.Santa_Eulalia
07.Chaclacayo
08.Huachipa
09.Libertadores
10.Nuevo
11.Universitaria
12.Faucett
13.Gambetta
14.Chicla
15.San_Mateo
16.Tamboraque
17.Huanchor
18.Santa_Eulalia
19.Chaclacayo
20.Huachipa
21.Libertadores
22.Nuevo
23.Universitaria
24.Faucett
25.Gambetta
26.0306.B1
27.0308.B2
28.0309.B3
29.105.B4
30.10B.B5
```
Create a variable `samples`
```
samples <- scan("names.txt", what="character")
```
Create two variables `forward_reads` and `reverse_reads` adding _R1 or _R2 labels to the `samples` variable so it agrees with the file names.
```
forward_reads <- paste0(samples, ".R1.fastq.gz")
reverse_reads <- paste0(samples, ".R2.fastq.gz")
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

#A matrix with no blanks included
trimmed_forward_reads[1:25] -> trimmed_forward_reads_noblanks
trimmed_reverse_reads[1:25] -> trimmed_reverse_reads_noblanks
```
Link to the [medata](https://docs.google.com/spreadsheets/d/1Ds3vE0g5erQRhI0-PdhGmc8-_NkZX7_hJm1P5Uw_eds/edit?usp=sharing)

## Quality plots
Make the quality plot
```
plotQualityProfile(forward_reads)
plotQualityProfile(reverse_reads)

#Quality plots for the trimmed reads
plotQualityProfile(trimmed_forward_reads) #-17 nt 233
plotQualityProfile(trimmed_reverse_reads) #-21 nt 229

plotQualityProfile(trimmed_forward_reads_noblanks) #-17 nt 233
plotQualityProfile(trimmed_reverse_reads_noblanks) #-21 nt 229
```
Create two variables for the filtered files
```
filtered_forward_reads <- paste0(samples, ".R1_filtered.fq.gz")
filtered_reverse_reads <- paste0(samples, ".R2_filtered.fq.gz")
```
Check again the quality plot. Reads length is 250 nt. 

In general, forwards reads are ok but reverse should be trimmed that's why the truncLen is 250 (F) ann 225 (R). This step must be done in Linux
```
filtered_out <- filterAndTrim(forward_reads, filtered_forward_reads,
                              reverse_reads, filtered_reverse_reads,
                              maxEE=c(2,2), rm.phix=TRUE,
                              truncLen=c(250,225), multithread = T)
filtered_out
```
In Linux, I checked for Illumina adapter contamination, first. 
Check this contamination before, if possible.
```
#Now, we create a new set of sample for the trimmed reads
trimmed_reverse_reads <- paste0(samples, ".R2_trimmed.fastq.gz")
trimmed_forward_reads <- paste0(samples, ".R1_trimmed.fastq.gz")

#We get rid of the first 17 letters 'CCTACGGGTGGCAGCAG'corresponding to the 16S rRNA adapter
trimmed_outF<-filterAndTrim(filtered_forward_reads, 
                            trimmed_forward_reads, trimLeft = 17, 
                            multithread= T)
#We get rid of the first 21 letter 'GACTACHVGGGTATCTAATCC'corresponding to the 16S rRNA adapter
trimmed_outR<-filterAndTrim(filtered_reverse_reads, 
                            trimmed_reverse_reads, trimLeft = 21, 
                            multithread= T)
```
More help: https://rdrr.io/bioc/dada2/man/filterAndTrim.html

Make the quality plot for the filtered reads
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
err_forward_reads <- learnErrors(trimmed_forward_reads, multithread = T, verbose = T)
err_reverse_reads <- learnErrors(trimmed_reverse_reads, multithread = T, verbose = T)

#No blanks
err_forward_reads <- learnErrors(trimmed_forward_reads_noblanks, multithread = T, verbose = T)
err_reverse_reads <- learnErrors(trimmed_reverse_reads_noblanks, multithread = T, verbose = T)

#Plot errors, ideally the black dots should follow the black line
plotErrors(err_forward_reads, nominalQ=TRUE)
plotErrors(err_reverse_reads, nominalQ=TRUE)

#PLEASE STOP HERE AND SAVE THE DATA
save.image("./noviembre.RData")
```
## Dereplication
```
derep_forward <- derepFastq(trimmed_forward_reads, verbose=TRUE)
names(derep_forward) <- samples
derep_reverse <- derepFastq(trimmed_reverse_reads, verbose=TRUE)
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

#It is possible to make a table and histogram of the data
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

There are two modes ~400/427 nt. I will use reads from 402 to 427 nt because of length variation in the V3-V4 marker.
```
seqtab.nochim_cut <- seqtab.nochim[,nchar(colnames(seqtab.nochim)) %in% 402:427]
hist(nchar(getSequences(seqtab.nochim_cut)), main="Distribution of sequence lengths")
dim(seqtab.nochim_cut) #17 18087

summary_tab_post <- data.frame(row.names=samples, dada2_input=filtered_out_final[,1],
                          filtered=filtered_out_final[,2], dada_f=sapply(dada_forward, getN),
                          dada_r=sapply(dada_reverse, getN), merged=sapply(merged_amplicons_ov10, getN),
                          nonchim=rowSums(seqtab.nochim), nonchim_cut=rowSums(seqtab.nochim_cut),
                          final_perc_reads_retained=round(rowSums(seqtab.nochim_cut)/filtered_out_final[,1]*100, 1))
summary_tab_post

write.table(summary_tab_post, "summary_final", sep="\t")
```
![image](https://user-images.githubusercontent.com/65085733/83769857-fd3fea00-a645-11ea-9e9f-95ddd9fcbe4f.png)