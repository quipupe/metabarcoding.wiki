Download database 16S rRNA [SILVA] (https://zenodo.org/record/3731176#.YJa8K-hKg2w). 

Taxa assignation uses a bootstrap value over 70. Sequences are partitioned in chunks to facilitate processing. You may change the `chunk.size` value.
```
#25.nov.2020
taxa70 <- assignTaxonomy(seqtab.nochim_cut, "../silva_nr_v138_train_set.fa.gz", minBoot = 70, tryRC=T, multithread = T, verbose = T)
save(taxa70, file='taxa70.RData')
chunk.size <- 1000
taxa_sp_nov<- do.call(rbind,
                      lapply(split(c(1:ncol(seqtab.nochim_cut)),
                                   sort(c(1:ncol(seqtab.nochim_cut))%%ceiling(ncol(seqtab.nochim_cut)/chunk.size))),
                             function(x){
                               return(assignSpecies(getSequences(seqtab.nochim_cut)[x],
                                                    "../silva_species_assignment_v138.fa.gz", tryRC = T))
                             }))
save(taxa_sp_nov, file='taxa_sp_nov.RData')
```

### Table with taxa information, tax table
```
#tax table
#asv_tax_multisp <- taxa_multi_sp
#row.names(asv_tax_multisp) <- sub(">", "", asv_headers)
#write.table(asv_tax_multisp, "ASVs_taxonomy_multisp.tsv", sep="\t", quote=F, col.names=NA)

#Each ASV sequence wil serve as a header
asv_seqs <- colnames(seqtab.nochim_cut)
head(asv_seqs)
#Then, we will transform the ASV header to the proper name, p.e. ASV_1
asv_headers <- vector(dim(seqtab.nochim_cut)[2], mode="character")
for (i in 1:dim(seqtab.nochim_cut)[2]) {
  asv_headers[i] <- paste(">ASV", i, sep="_")
}
head(asv_headers)


asv_tax <- taxa70
row.names(asv_tax) <- sub(">", "", asv_headers)
write.table(asv_tax, "ASVs_taxonomy.nov.tsv", sep="\t", quote=F, col.names=NA)


asv_tax_sp <- taxa_sp_nov
row.names(asv_tax_sp) <- sub(">", "", asv_headers)
write.table(asv_tax_sp, "ASVs_taxonomy_sp.nov.tsv", sep="\t", quote=F, col.names=NA)

# making and writing out a fasta of our final ASV seqs:
asv_fasta <- c(rbind(asv_headers, asv_seqs))
write(asv_fasta, "ASVs.nov.fa")

#Check in Linux the humber of ASVs
#grep -c ">" ASVs.nov.fa
#23684

#count table
asv_tab <- t(seqtab.nochim_cut)
row.names(asv_tab) <- sub(">", "", asv_headers)
write.table(asv_tab, "ASVs_counts.nov.tsv", sep="\t", quote=F, col.names=NA)

# tax table
# creating table of taxonomy and setting any that are unclassified as "NA"
#ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")
#asv_tax <- t(sapply(tax_info, function(x) {
#  m <- match(ranks, x$rank)
#  taxa <- x$taxon[m]
#  taxa[startsWith(taxa, "unclassified_")] <- NA
#  taxa
#}))
#colnames(asv_tax) <- ranks
#rownames(asv_tax) <- gsub(pattern=">", replacement="", x=asv_headers)

#write.table(asv_tax, "ASVs_taxonomy.tsv", sep = "\t", quote=F, col.names=NA)

save(seqtab.nochim_cut, file = 'seqtab.nochim_cut.RData')
colnames(asv_tab)
#Decontamination
#vector_for_decontam <- c(rep(TRUE, 4), rep(FALSE, 16))
vector_for_decontam <- c(rep(FALSE, 25), rep(TRUE, 5))
contam_df <- isContaminant(t(asv_tab), neg=vector_for_decontam, method='prevalence')
table(contam_df$contaminant)
contam_asvs <- row.names(contam_df[contam_df$contaminant == TRUE, ])
asv_tax[row.names(asv_tax) %in% contam_asvs, ]

# making new fasta file
contam_indices <- which(asv_fasta %in% paste0(">", contam_asvs))
dont_want <- sort(c(contam_indices, contam_indices + 1))
asv_fasta_no_contam <- asv_fasta[- dont_want]

# making new count table
asv_tab_no_contam <- asv_tab[!row.names(asv_tab) %in% contam_asvs, ]

  # making new taxonomy table
asv_tax_no_contam <- asv_tax[!row.names(asv_tax) %in% contam_asvs, ]
asv_tax_no_contam_sp <- asv_tax_sp[!row.names(asv_tax_sp) %in% contam_asvs, ]
  ## and now writing them out to files
write(asv_fasta_no_contam, "ASVs-no-contam.fa")
write.table(asv_tab_no_contam, "ASVs_counts-no-contam.tsv",
            sep="\t", quote=F, col.names=NA)
write.table(asv_tax_no_contam, "ASVs_taxonomy-no-contam.tsv",
            sep="\t", quote=F, col.names=NA)
write.table(asv_tax_no_contam_sp, "ASVs_taxonomy-no-contam_sp.tsv",
            sep="\t", quote=F, col.names=NA)
count_tab <- read.table("ASVs_counts-no-contam.tsv", header=T, row.names=1,
             check.names=F, sep="\t")[ , -c(1:4)]