Welcome to the microbial metabarcoding wiki!

## Step 1. [Use DADA2](https://github.com/quipupe/metabarcoding/wiki/Step-1.-DADA2)
Perform quality control.

Checkout for adapter contamination.

Infer ASVs.

Remove chimeras.
## Step 2. [Taxonomy assignation](https://github.com/quipupe/metabarcoding/wiki/Step-2.-Taxonomy-assignation)

## Step 3. [Diversity indexes](https://github.com/quipupe/metabarcoding/wiki/Step-3.-Diversity)
Join the ASV table with the metadata.

Use DESeq2 to construct a similarity dendrogram.

Use PhyloSeq to plot a PCoA (MDS).

Calculate the Shannon and Simpson diversity indexes.
## Step 4. [Assign taxonomy to ASVs](https://github.com/quipupe/metabarcoding/wiki/Step-4.-Taxonomy_ASV)
To add the information of taxa to ASVs use the SILVA 16S rRNA database.

The taxonomy order is as follows: c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus").

## Step 5. [Plot a stack figure for Classes](https://github.com/quipupe/metabarcoding/wiki/Step-5.-Stack-plot-for-classes)
## Step 6. [ampvis2](https://github.com/quipupe/metabarcoding/wiki/Step-6.-ampvis2-and-heatmaps)
Use ampvis2 to produce heatmaps of ocurrences for Classes or Genera