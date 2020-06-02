## Setup
Set directory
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


<img src="" width="1000">
<img src="" width="1000">
