Install ampvis2
```
remotes::install_github("MadsAlbertsen/ampvis2")
library(ampvis2)
```
Construct a ASV_phyloseq object.
You will need a [count_tab.csv](https://drive.google.com/open?id=1zDFZNOgkNh5nia_Z4KJ-bich9lNAj-7h) file, a [tax_tab.csv](https://drive.google.com/open?id=1aWpL0wZ6j6gUhCQB4Q7rbpX_xXfIEiTX) file and the [metadata](https://drive.google.com/open?id=1ai5jCg21taxMhv3SXspAqec0AzJTP2iG) file.
```
#count_tab
count_tab<-read.csv("count_tab.csv", header=T, row.names = 1, check.names = F)
count_tab_phy <- otu_table(count_tab, taxa_are_rows=T)
#tax_tab ASV identification
tax_tab_ok<-read.csv("tax_tab.csv", header=T, row.names = 1)
tax_tab_phy <- tax_table(tax_tab_ok)
#metadata
metadata_junio<-read.csv("../OneDrive/Articles/rimac_microbiota/Copy_metadata_junio.csv", header = T, row.names = 1)
sample_info_tab_phy <- sample_data(metadata_junio)

ASV_physeq <- phyloseq(count_tab_phy, tax_tab_phy, sample_info_tab_phy)
```

Rename physeq object
```
obj <- ASV_physeq
otutable <- data.frame(OTU = rownames(phyloseq::otu_table(obj)@.Data),
                       phyloseq::otu_table(obj)@.Data,
                       phyloseq::tax_table(obj)@.Data,
                       check.names = FALSE)
```
Create a variable for the metadata
```
metadataX <- data.frame(phyloseq::sample_data(obj), 
                       check.names = FALSE)
```
Transform the table
```
library(data.table)
metadataX <-setDT(metadataX, keep.rownames = TRUE)[]
```
Create the av2 ammpvis2 object
```
av2 <- amp_load(otutable, metadataX)
#Phylum and Class
amp_heatmap(av2, 
            group_by = "number_site", 
            facet_by = "number_position", 
            plot_values = FALSE,
            tax_show = 10,
            tax_aggregate = "Class",
            tax_add = "Phylum",
            plot_colorscale = "sqrt",
            plot_legendbreaks = c(1, 10, 30, 60))
```
![image](https://user-images.githubusercontent.com/65085733/83812775-b53eb880-a681-11ea-8d7b-8f253e881ada.png)

```
#Class and Genus
amp_heatmap(av2, 
            group_by = "number_site", 
            facet_by = "number_position", 
            plot_values = FALSE,
            tax_show = 20,
            tax_aggregate = "Genus",
            tax_add = "Class",
            plot_colorscale = "sqrt",
            plot_legendbreaks = c(1, 10, 30)
)
```
![image](https://user-images.githubusercontent.com/65085733/83815849-b8887300-a686-11ea-9372-d447c01d6df9.png)