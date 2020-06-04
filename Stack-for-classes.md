## Stack plot for Classes
Create a table to count the number of classes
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
```
#[,3] is for the Class column in the phyloseq file
clases_tax_vec <- as.vector(tax_table(tax_glom(ASV_physeq, taxrank="Class"))[,3])
```
Add rownames to clases_count_tab
```
rownames(class2_counts_tab) <- as.vector(class2_tax_vec)
head(clases_counts_tab)
OTU Table:          [6 taxa and 17 samples]
                     taxa are rows
                    San_Mateo_1 San_Mateo_2 Tamboraque Hidroelectrica Santa_Eulalia
Campylobacteria           11427        9294       5542           5892          3323
Fusobacteriia             20759       22964      11023          27296          1236
Bacteroidia               27601       32619      37497          33149         28590
Gammaproteobacteria       30285       28732      23137          30767         28745
Alphaproteobacteria        3773        3893       3719           5100          4193
Actinobacteria             2187        2900       1576           4920          1387
                    Chacahuaro Chaclacayo Huachipa Pte_Libertadores Pte_Nuevo
Campylobacteria           1570       7511     2522            43617     31584
Fusobacteriia             1352       2357      743             5487      5258
Bacteroidia              43444      28614    21237            16370     12521
Gammaproteobacteria      30787      25864    33904            46323     36833
Alphaproteobacteria       8443       5735     8072              872      1278
Actinobacteria            3830        969      918              131       154
                    Pte_Universitaria Pte_Faucett Pte_Gambeta Playa_Chucuito
Campylobacteria                 32659       29941       30168           3596
Fusobacteriia                   10256        9479       10883             19
Bacteroidia                     14733       16123       17532          19834
Gammaproteobacteria             38339       43228       42348          31198
Alphaproteobacteria               880         931        1207          12201
Actinobacteria                    236         240         313             32
                    Playa_LaPunta Humedal_Arenilla Playa_Herradura
Campylobacteria              1124             4856            1667
Fusobacteriia                 133               26               3
Bacteroidia                  8501             9050           14968
Gammaproteobacteria         40226            86038           43774
Alphaproteobacteria         10211            10337           17103
Actinobacteria                 82               15              67
```
Count unclassified taxa
```
unclassified2_tax_counts <- colSums(count_tab) - colSums(clases_counts_tab)
head(unclassified2_tax_counts)
   San_Mateo_1    San_Mateo_2     Tamboraque Hidroelectrica  Santa_Eulalia 
           155            330            150            611            455 
    Chacahuaro 
           605
#This number is important, if you do the same thing for Genus the numbers of Unclassified taxa are too big
```
Add this Unclassified count to the main table
```
clases_and_unidentified_counts_tab <- rbind(clases_counts_tab, "Unclassified"=unclassified2_tax_counts)
tail(clases_and_unidentified_counts_tab)
                 San_Mateo_1 San_Mateo_2 Tamboraque Hidroelectrica Santa_Eulalia
Cloacimonadia              0           0          0              0             0
CPR2                       0           0          0              0             0
4-29-1                     0           0          0              0             0
Chitinivibrionia           0           0          0              0             0
Desulfobulbia              0           0          1              0             0
Unclassified             155         330        150            611           455
                 Chacahuaro Chaclacayo Huachipa Pte_Libertadores Pte_Nuevo
Cloacimonadia             0          0        2                0         0
CPR2                      0          0        2                0         0
4-29-1                    0          0        0                0         0
Chitinivibrionia          0          0        0                0         0
Desulfobulbia             0          0        0                2         0
Unclassified            605        141      197               89        67
                 Pte_Universitaria Pte_Faucett Pte_Gambeta Playa_Chucuito
Cloacimonadia                    0           1           0              0
CPR2                             0           0           0              0
4-29-1                           2           0           0              0
Chitinivibrionia                 0           0           0              0
Desulfobulbia                    0           0           0              0
Unclassified                    88          97          89             39
                 Playa_LaPunta Humedal_Arenilla Playa_Herradura
Cloacimonadia                0                0               0
CPR2                         0                0               0
4-29-1                       0                0               0
Chitinivibrionia             2                0               0
Desulfobulbia                0                0               0
Unclassified               229              154             179
```
Change name for further processing
```
clases_taxa_counts_tab <- clases_and_unidentified_counts_tab
tail(clases_taxa_counts_tab)
head(clases_taxa_counts_tab)
dim(clases_taxa_counts_tab) #114 17
```
Check if the sum of the numbers of ASVs per each location is similar to the original ASV table. This MUST be TRUE.
```
identical(colSums(clases_taxa_counts_tab), colSums(count_tab))
```
Calculate the proportions or frequencies
```
clases_taxa_proportions_tab <- apply(clases_taxa_counts_tab, 2, function(x) x/sum(x)*100)
head(clases_taxa_proportions_tab)
                    San_Mateo_1 San_Mateo_2 Tamboraque Hidroelectrica Santa_Eulalia
Campylobacteria       10.956212    8.477065   5.974365       4.789270      4.045089
Fusobacteriia         19.903736   20.945484  11.882971      22.187360      1.504583
Bacteroidia           26.463848   29.751817  40.422367      26.944930     34.802615
Gammaproteobacteria   29.037269   26.206481  24.942057      25.008738     34.991296
Alphaproteobacteria    3.617554    3.550809   4.009142       4.145499      5.104140
Actinobacteria         2.096896    2.645092   1.698953       3.999187      1.688395
                    Chacahuaro Chaclacayo   Huachipa Pte_Libertadores  Pte_Nuevo
Campylobacteria       1.475273   9.389689  3.3086692       37.4414133 33.9894321
Fusobacteriia         1.270426   2.946545  0.9747586        4.7101138  5.6584484
Bacteroidia          40.822770  35.771077 27.8613035       14.0522259 13.4745972
Gammaproteobacteria  28.929441  32.333233 44.4794291       39.7642797 39.6381951
Alphaproteobacteria   7.933585   7.169467 10.5898405        0.7485364  1.3753323
Actinobacteria        3.598914   1.211371  1.2043451        0.1124521  0.1657286
                    Pte_Universitaria Pte_Faucett Pte_Gambeta Playa_Chucuito
Campylobacteria            32.0201971  28.6136144   27.756003     5.11369292
Fusobacteriia              10.0553949   9.0587639   10.012881     0.02701896
Bacteroidia                14.4448257  15.4082130   16.130279    28.20494589
Gammaproteobacteria        37.5890975  41.3115569   38.962186    44.36512564
Alphaproteobacteria         0.8627874   0.8897256    1.110498    17.35043586
Actinobacteria              0.2313839   0.2293600    0.287975     0.04550561
                    Playa_LaPunta Humedal_Arenilla Playa_Herradura
Campylobacteria         1.7813278       4.21425348     2.007272902
Fusobacteriia           0.2107799       0.02256396     0.003612369
Bacteroidia            13.4724798       7.85399382    18.023311820
Gammaproteobacteria    63.7506141      74.66761551    52.709276563
Alphaproteobacteria    16.1825069       8.97090985    20.594114247
Actinobacteria          0.1299545       0.01301767     0.080676235
```
Use the ASVs with a frequency higher than 5% , only 6 classes
```
temp_filt_clases_taxa_proportions_tab <- data.frame(clases_taxa_proportions_tab[apply(clases_taxa_proportions_tab, 1, max) > 5, ])
dim(temp_filt_clases_taxa_proportions_tab) #6 17
head(temp_filt_clases_taxa_proportions_tab)
                    San_Mateo_1 San_Mateo_2 Tamboraque Hidroelectrica Santa_Eulalia
Campylobacteria       10.956212    8.477065   5.974365       4.789270      4.045089
Fusobacteriia         19.903736   20.945484  11.882971      22.187360      1.504583
Bacteroidia           26.463848   29.751817  40.422367      26.944930     34.802615
Gammaproteobacteria   29.037269   26.206481  24.942057      25.008738     34.991296
Alphaproteobacteria    3.617554    3.550809   4.009142       4.145499      5.104140
Clostridia             2.175518    1.073543   5.904294       1.562284      7.289194
                    Chacahuaro Chaclacayo   Huachipa Pte_Libertadores Pte_Nuevo
Campylobacteria      1.4752727   9.389689  3.3086692       37.4414133 33.989432
Fusobacteriia        1.2704259   2.946545  0.9747586        4.7101138  5.658448
Bacteroidia         40.8227699  35.771077 27.8613035       14.0522259 13.474597
Gammaproteobacteria 28.9294406  32.333233 44.4794291       39.7642797 39.638195
Alphaproteobacteria  7.9335845   7.169467 10.5898405        0.7485364  1.375332
Clostridia           0.6624632   3.872887  2.3470298        1.3193813  2.716227
                    Pte_Universitaria Pte_Faucett Pte_Gambeta Playa_Chucuito
Campylobacteria            32.0201971  28.6136144   27.756003     5.11369292
Fusobacteriia              10.0553949   9.0587639   10.012881     0.02701896
Bacteroidia                14.4448257  15.4082130   16.130279    28.20494589
Gammaproteobacteria        37.5890975  41.3115569   38.962186    44.36512564
Alphaproteobacteria         0.8627874   0.8897256    1.110498    17.35043586
Clostridia                  1.7393009   1.7641606    2.136351     0.03839536
                    Playa_LaPunta Humedal_Arenilla Playa_Herradura
Campylobacteria       1.781327755       4.21425348     2.007272902
Fusobacteriia         0.210779886       0.02256396     0.003612369
Bacteroidia          13.472479754       7.85399382    18.023311820
Gammaproteobacteria  63.750614114      74.66761551    52.709276563
Alphaproteobacteria  16.182506854       8.97090985    20.594114247
Clostridia            0.009508867       0.03297810     0.000000000
```
Calculate the proportions of other taxa
```
filtered2_proportions <- colSums(clases_taxa_proportions_tab) - colSums(temp_filt_clases_taxa_proportions_tab)
head(filtered2_proportions)
   San_Mateo_1    San_Mateo_2     Tamboraque Hidroelectrica  Santa_Eulalia  Chacahuaro
      7.845863       9.994801       6.864806      15.361918      12.263083   18.906043
#Add the Other taxa to the main table        
filt_clases_taxa_proportions_tab <- rbind(temp_filt_clases_taxa_proportions_tab, "Other"=filtered2_proportions)
tail(filt_clases_taxa_proportions_tab)
                    San_Mateo_1 San_Mateo_2 Tamboraque Hidroelectrica Santa_Eulalia
Fusobacteriia         19.903736   20.945484  11.882971      22.187360      1.504583
Bacteroidia           26.463848   29.751817  40.422367      26.944930     34.802615
Gammaproteobacteria   29.037269   26.206481  24.942057      25.008738     34.991296
Alphaproteobacteria    3.617554    3.550809   4.009142       4.145499      5.104140
Clostridia             2.175518    1.073543   5.904294       1.562284      7.289194
Other                  7.845863    9.994801   6.864806      15.361918     12.263083
                    Chacahuaro Chaclacayo   Huachipa Pte_Libertadores Pte_Nuevo
Fusobacteriia        1.2704259   2.946545  0.9747586        4.7101138  5.658448
Bacteroidia         40.8227699  35.771077 27.8613035       14.0522259 13.474597
Gammaproteobacteria 28.9294406  32.333233 44.4794291       39.7642797 39.638195
Alphaproteobacteria  7.9335845   7.169467 10.5898405        0.7485364  1.375332
Clostridia           0.6624632   3.872887  2.3470298        1.3193813  2.716227
Other               18.9060430   8.517102 10.4389694        1.9640497  3.147768
                    Pte_Universitaria Pte_Faucett Pte_Gambeta Playa_Chucuito
Fusobacteriia              10.0553949   9.0587639   10.012881     0.02701896
Bacteroidia                14.4448257  15.4082130   16.130279    28.20494589
Gammaproteobacteria        37.5890975  41.3115569   38.962186    44.36512564
Alphaproteobacteria         0.8627874   0.8897256    1.110498    17.35043586
Clostridia                  1.7393009   1.7641606    2.136351     0.03839536
Other                       3.2883965   2.9539655    3.891802     4.90038538
                    Playa_LaPunta Humedal_Arenilla Playa_Herradura
Fusobacteriia         0.210779886       0.02256396     0.003612369
Bacteroidia          13.472479754       7.85399382    18.023311820
Gammaproteobacteria  63.750614114      74.66761551    52.709276563
Alphaproteobacteria  16.182506854       8.97090985    20.594114247
Clostridia            0.009508867       0.03297810     0.000000000
Other                 4.592782770       4.23768528     6.662412099
```
## Stack figure
Make a copy of our table that's safe for manipulating
```
clases_stack <- filt_clases_taxa_proportions_tab
head(clases_stack)
# and add a column of the taxa names so that it is within the table, rather
# than just as row names (this makes working with ggplot easier)
clases_stack$Major_Taxa <- row.names(clases_stack)
head(clases_stack)
```
Transform the table into narrow, or long, format (also makes plotting easier)
```
clases_stack.g <- gather(clases_stack, Sample, Proportion, -Major_Taxa)
head(clases_stack.g)
```
Metadata_junio
```
metadata_junio<-read.csv("../OneDrive/Articles/rimac_microbiota/metadata_junio.csv", header = T, row.names = 1)
dim(metadata_junio)
dim(metadata)
```
Create an information table
```
datos_stack<-data.frame("Sample"=row.names(metadata_junio), "char"=metadata_junio$number_position, "color"=metadata_junio$color_Lima, stringsAsFactors=F)
# merge this table with the plotting table we just made
clases_stack.g2 <- merge(clases_stack.g, datos_stack)
write.csv(clases_stack.g2, "clases_stack_g2.csv") # optional
```
Add prefix numbers to the names so the result will be organized by locality
```
clases_stack.g2$Sample[clases_stack.g2$Sample == "Chacahuaro"] <- "05.Chacahuaro"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Chaclacayo"] <- "07.Chaclacayo"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Hidroelectrica"] <- "04.Hidroelectrica"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Huachipa"] <- "08.Huachipa"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Humedal_Arenilla"] <- "14.Humedal_Arenilla"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Playa_Chucuito"] <- "16.Playa_Chucuito"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Playa_Herradura"] <- "17.Playa_Herradura"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Playa_LaPunta"] <- "15.Playa_LaPunta"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Pte_Faucett"] <- "12.Pte_Faucett"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Pte_Gambeta"] <- "13.Pte_Gambeta"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Pte_Libertadores"] <- "09.Pte_Libertadores"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Pte_Nuevo"] <- "10.Pte_Nuevo"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Pte_Universitaria"] <- "11.Pte_Universitaria"
clases_stack.g2$Sample[clases_stack.g2$Sample == "San_Mateo_1"] <- "01.San_Mateo_1"
clases_stack.g2$Sample[clases_stack.g2$Sample == "San_Mateo_2"] <- "02.San_Mateo_2"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Santa_Eulalia"] <- "06.Santa_Eulalia"
clases_stack.g2$Sample[clases_stack.g2$Sample == "Tamboraque"] <- "03.Tamboraque"
```

Use the viridis package for color-blind issues
```
write.csv(filt2_major_taxa_proportions_tab_for_plot.g2, "clase_plot.csv") # optional

ggplot(clases_stack.g2, aes(x=Sample, y=Proportion, fill=Major_Taxa)) +
  geom_bar(width=0.6, stat="identity") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=90, vjust=0.4, hjust=1), legend.title=element_blank()) +
  labs(x="Sample", y="% of 16S rRNA gene copies recovered", title="All samples") +
 facet_grid(~char, scales = 'free_x', space = 'free_x')
```
![image](https://user-images.githubusercontent.com/65085733/83766674-5148cf80-a642-11ea-9bb2-d95bb7897ce8.png)
