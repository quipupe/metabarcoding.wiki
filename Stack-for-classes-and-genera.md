## Stack plot for Classes
#Create a table to count the number of classes
```
clases_counts_tab <- otu_table(tax_glom(ASV_physeq, taxrank="Class"))
head(clases_counts_tab)
OTU Table:          [6 taxa and 17 samples]
                     taxa are rows
                    San_Mateo_1 San_Mateo_2 Tamboraque Hidroelectrica
Campylobacteria           11427        9294       5542           5892
Fusobacteriia             20759       22964      11023          27296
Bacteroidia               27601       32619      37497          33149
Gammaproteobacteria       30285       28732      23137          30767
Alphaproteobacteria        3773        3893       3719           5100
Actinobacteria             2187        2900       1576           4920
                    Santa_Eulalia Chacahuaro Chaclacayo Huachipa
Campylobacteria              3323       1570       7511     2522
Fusobacteriia                1236       1352       2357      743
Bacteroidia                 28590      43444      28614    21237
Gammaproteobacteria         28745      30787      25864    33904
Alphaproteobacteria          4193       8443       5735     8072
Actinobacteria               1387       3830        969      918
                    Pte_Libertadores Pte_Nuevo Pte_Universitaria Pte_Faucett
Campylobacteria                43617     31584             32659       29941
Fusobacteriia                   5487      5258             10256        9479
Bacteroidia                    16370     12521             14733       16123
Gammaproteobacteria            46323     36833             38339       43228
Alphaproteobacteria              872      1278               880         931
Actinobacteria                   131       154               236         240
                    Pte_Gambeta Playa_Chucuito Playa_LaPunta Humedal_Arenilla
Campylobacteria           30168           3596          1124             4856
Fusobacteriia             10883             19           133               26
Bacteroidia               17532          19834          8501             9050
Gammaproteobacteria       42348          31198         40226            86038
Alphaproteobacteria        1207          12201         10211            10337
Actinobacteria              313             32            82               15
                    Playa_Herradura
Campylobacteria                1667
Fusobacteriia                     3
Bacteroidia                   14968
Gammaproteobacteria           43774
Alphaproteobacteria           17103
Actinobacteria                   67
```
Create a vector with the names for each Class
```[,3] is for the Class column in the phyloseq file
clases_tax_vec <- as.vector(tax_table(tax_glom(ASV_physeq, taxrank="Class"))[,3])
rownames(class2_counts_tab) <- as.vector(class2_tax_vec)
unclassified2_tax_counts <- colSums(count_tab) - colSums(class2_counts_tab)
class2_and_unidentified_counts_tab <- rbind(class2_counts_tab, "Unclassified"=unclassified2_tax_counts)
class2_tax_phy_tab <- tax_table(tax_glom(ASV_physeq, taxrank="Class")) 

class2_tmp_vec <- class2_tax_phy_tab[,3]
rows_tmp2 <- row.names(class2_tax_phy_tab)
class2_tax_tab <- data.frame("Class"=class2_tmp_vec, row.names = rows_tmp2)
head(class_tax_tab)
head(class2_tax_tab)
head(class2_counts_tab)
rownames(class2_counts_tab) <- as.vector(class2_tax_tab$Class)

major2_taxa_counts_tab <- class2_and_unidentified_counts_tab
head(class2_and_unidentified_counts_tab)
head(major2_taxa_counts_tab)
identical(colSums(major2_taxa_counts_tab), colSums(count_tab))

major2_taxa_proportions_tab <- apply(major2_taxa_counts_tab, 2, function(x) x/sum(x)*100)
head(major2_taxa_proportions_tab)
dim(major2_taxa_proportions_tab)
temp2_filt_major_taxa_proportions_tab <- data.frame(major2_taxa_proportions_tab[apply(major2_taxa_proportions_tab, 1, max) > 5, ])
dim(temp2_filt_major_taxa_proportions_tab)

filtered2_proportions <- colSums(major2_taxa_proportions_tab) - colSums(temp2_filt_major_taxa_proportions_tab)
filt2_major_taxa_proportions_tab <- rbind(temp2_filt_major_taxa_proportions_tab, "Other"=filtered_proportions)

# first let's make a copy of our table that's safe for manipulating
filt2_major_taxa_proportions_tab_for_plot <- filt2_major_taxa_proportions_tab

# and add a column of the taxa names so that it is within the table, rather
# than just as row names (this makes working with ggplot easier)
filt2_major_taxa_proportions_tab_for_plot$Major_Taxa <- row.names(filt2_major_taxa_proportions_tab_for_plot)

# now we'll transform the table into narrow, or long, format (also makes
# plotting easier)
filt2_major_taxa_proportions_tab_for_plot.g <- gather(filt2_major_taxa_proportions_tab_for_plot, Sample, Proportion, -Major_Taxa)

# take a look at the new table and compare it with the old one
head(filt2_major_taxa_proportions_tab_for_plot.g)
head(filt2_major_taxa_proportions_tab_for_plot)
# manipulating tables like this is something you may need to do frequently in R
metadata
plot_organizado
# now we want a table with "color" and "characteristics" of each sample to
# merge into our plotting table so we can use that more easily in our plotting
# function
# here we're making a new table by pulling what we want from the sample
# information table
sample2_info_for_merge<-data.frame("Sample"=row.names(metadata), "char"=metadata$position, "color"=metadata$color_Lima, stringsAsFactors=F)

# and here we are merging this table with the plotting table we just made
# (this is an awesome function!)
filt2_major_taxa_proportions_tab_for_plot.g2 <- merge(filt2_major_taxa_proportions_tab_for_plot.g, sample2_info_for_merge)

# and now we're ready to make some summary figures with our wonderfully
# constructed table

## a good color scheme can be hard to find, i included the viridis package
## here because it's color-blind friendly and sometimes it's been really
## helpful for me, though this is not demonstrated in all of the following :/ 

# one common way to look at this is with stacked bar charts for each taxon per sample:
ggplot(filt2_major_taxa_proportions_tab_for_plot.g2, aes(x=Sample, y=Proportion, fill=Major_Taxa)) +
  geom_bar(width=0.6, stat="identity") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=90, vjust=0.4, hjust=1), legend.title=element_blank()) +
  labs(x="Sample", y="% of 16S rRNA gene copies recovered", title="All samples")
write.csv(filt2_major_taxa_proportions_tab_for_plot.g2, "clase_plot.csv")

plot2_organizado_clase<-read.csv("clase_plot.csv", header = T)


ggplot(plot2_organizado_clase, aes(x=Localidades, y=Proportion, fill=Major_Taxa)) +
  geom_bar(width=0.6, stat="identity") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=90, vjust=0.4, hjust=1), legend.title=element_blank()) +
  labs(x="Sample", y="% of 16S rRNA gene copies recovered", title="All samples") +
facet_grid(~char_number, scales = 'free_x', space = 'free_x')
