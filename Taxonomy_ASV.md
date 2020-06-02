April 18th, 2020
## Assign taxonomy
I used the 16S rRNA SILVA database
```
taxa <- assignTaxonomy(seqtab.nochim_cut, "silva_nr_v138_train_set.fa.gz", tryRC=T, multithread = T, verbose = T)
```
The initial parameter is `bootstrap=50` but I will use 70.
```
taxa70 <- assignTaxonomy(seqtab.nochim_cut, "silva_nr_v138_train_set.fa.gz", minBoot = 70, tryRC=T, multithread = T, verbose = T)
```

Check numbers
```
head(unname(taxa))
tail(unname(taxa))
head(unname(taxa70))
tail(unname(taxa70))

sum(is.na(taxa[,5])) #4040 Familia
sum(is.na(taxa[,6])) #8295 Genero
sum(is.na(taxa70[,5])) #5367 Familia
sum(is.na(taxa70[,6])) #9921 Genero
dim(taxa) #18087 6
```
The difference within taxa and taxa70 is ~1000 less assignations. I think is okay to use taxa70.
c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")

Assign species level
```
taxa70_sp <- assignSpecies(seqtab.nochim_cut, "silva_species_assignment_v138.fa.gz", n=1000, tryRC=T, verbose = T)
#658 out of 18087 were assigned to the species level.
taxa70_sp <- assignSpecies(seqtab.nochim_cut, "silva_species_assignment_v138.fa.gz", n=1000, tryRC=T, verbose = T)

Multi especies
taxa70_sp_multi <- assignSpecies(seqtab.nochim_cut, "silva_species_assignment_v138.fa.gz", allowMulti = T, n=1000, tryRC=T, verbose = T)
#1079 out of 18087 were assigned to the species level.
```

## Create files
Giving our seq headers more manageable names (ASV_1, ASV_2...)
```asv_seqs <- colnames(seqtab.nochim_cut)
asv_headers <- vector(dim(seqtab.nochim_cut)[2], mode="character")
```
Making and writing out a fasta of our final ASV seqs:
```
for (i in 1:dim(seqtab.nochim_cut)[2]) {
  asv_headers[i] <- paste(">ASV", i, sep="_")
}

asv_fasta <- c(rbind(asv_headers, asv_seqs))
write(asv_fasta, "ASVs_final.fa")
#son 18087 secuencias ASV
```

Count table
```
asv_tab <- t(seqtab.nochim_cut)
row.names(asv_tab) <- sub(">", "", asv_headers)
write.table(asv_tab, "ASVs_counts_final.tsv", sep="\t", quote=F, col.names=NA)
```

Tax table
```
asv_tax <- taxa70
row.names(asv_tax) <- sub(">", "", asv_headers)
write.table(asv_tax, "ASVs_taxonomy_final.tsv", sep="\t", quote=F, col.names=NA)

tax table especies
asv_tax_sp <- taxa70_sp
row.names(asv_tax_sp) <- sub(">", "", asv_headers)
write.table(asv_tax_sp, "ASVs_taxonomy_final_sp.tsv", sep="\t", quote=F, col.names=NA)

tax table multi especies
asv_tax_sp_multi <- taxa70_sp_multi
row.names(asv_tax_sp_multi) <- sub(">", "", asv_headers)
write.table(asv_tax_sp_multi, "ASVs_taxonomy_final_sp_multi.tsv", sep="\t", quote=F, col.names=NA)
```

#mas de 1000 ASVs hasta ASV_207
#mas de 10000 ASVs hasta ASV_11
#mas de 5000 ASVs hasta ASV_34


<img src="" width="1000">
<img src="" width="1000">
<img src="" width="1000">
<img src="" width="1000">