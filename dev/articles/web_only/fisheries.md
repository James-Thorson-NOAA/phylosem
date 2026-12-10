# Phylogenetic comparative methods in fisheries science

Phylogenetic comparative methods (PCM) are rarely in fisheries science,
perhaps due to a lack of familiarity with methods and software among
fisheries scientists. This underuse is surprising, given that fisheries
science and management strongly depends on foundational results from
comparative methods regarding fish productivity and life-history
parameters, e.g., for defining proxies for biological reference points
and informing hard-to-estimate demographic rates such as stock-recruit
and natural mortality parameters.

## Preparing the Then et al. mortality database

To demonstrate the potential role for PCM in fisheries science, we
replicate (Thorson 2024) by re-analyzing a foundational dataset compiled
by \[Then et al. (2015)\]\[Available
online\](<https://www.vims.edu/research/departments/fisheries/programs/mort_db/>).
We specifically download the file “Mlifehist_ver1.0.csv” and then
include a copy as a data object in package *phylosem* to simplify the
following demonstration. This demonstration then provides basic syntax
and output from PCM, showing the relationship between natural mortality
rate, longevity, and growth parameters.

To do so, we first load a phylogeny for fishes saved from package
*fishtree*, which includes several versions of a phylogeny for fishes
develoepd by (Rabosky et al. 2018). We then associate all trait data
with a tip label from that phylogeny, and provide convenient names for
the modeled variables.

``` r

# Load packages
library(phylosem)
library(ggplot2)

# load tree
data( "fishtree_phylo" )
tree = fishtree_phylo

# Load data object
data( Mlifehist_ver1_0 )
Data = Mlifehist_ver1_0

# Reformat to match tree$tip.label
Data$Genus_species = factor( paste0(Data$Genus, "_", Data$Species) )

# Drop duplicates ... not dealing with variation among stocks within species
Data = Data[match(unique(Data$Genus_species),Data$Genus_species), ]

# log-transform to simplify later syuntax
Data = cbind( Data, 
  logM = log(Data[,'M']),
  logK = log(Data[,'K']),
  logtmax = log(Data[,'tmax']),
  logLinf = log(Data[,'Linf']) 
)

# Identify species in both datasets
species_to_use = intersect( tree$tip.label, Data$Genus_species )
species_to_drop = setdiff( Data$Genus_species, tree$tip.label )

# Drop tips not present in trait-data
# Not strictly necessary, but helpful to simplify later plots
tree = ape::keep.tip( tree, tip=species_to_use )

# Drop trait-data not in phylogeny
# Necessary to define correlation among data
rows_to_use = which( Data$Genus_species %in% species_to_use )
Data = Data[rows_to_use,]

# Only include modeled variables in trait-data passed to phylosem
rownames(Data) = Data$Genus_species
Data = Data[,c('logM','logK','logtmax','logLinf')]
```

## Fitting and selecting among phylogenetic structural equation models

We then define a path diagram specifying a set of linkages among
variables. In the following, we use a path diagram that ensures that
mortality rate is statistically independent of growth, conditional upon
a measurement for longevity. This specification ensures that, if
longevity is available, then it is the sole information used to predict
mortality rate. However, if longevity is not available, the model
reverts to predicting mortality from growth parameters.

We then fit this model using phylogenetic structural equation models. We
specifically apply a grid-search across the eight models formed by any
combination of modeled transformations of the phylogenetic tree. We then
use marginal AIC to select a model, and list estimated path
coefficients.

``` r

# Specify SEM structure
sem_structure = "
  logK -> logtmax, b1
  logLinf -> logtmax, b2
  logtmax -> logM, a
"

# Grid-search model selection using AIC for transformations
Grid = expand.grid( "OU" = c(FALSE,TRUE),
                    "lambda" = c(FALSE,TRUE),
                    "kappa" = c(FALSE,TRUE) )
psem_grid = NULL
for( i in 1:nrow(Grid)){
  psem_grid[[i]] = phylosem( data=Data,
                   tree = tree,
                   sem = sem_structure,
                   estimate_ou = Grid[i,'OU'],
                   estimate_lambda = Grid[i,'lambda'],
                   estimate_kappa = Grid[i,'kappa'],
                   control = phylosem_control(quiet = TRUE) )
}

# Extract AIC for each model and rank-order by parsimony
Grid$AIC = sapply( psem_grid, \(m) AIC(m) )
Grid = Grid[order(Grid$AIC,decreasing=FALSE),]

# Select model with lowest AIC
psem_best = psem_grid[[as.numeric(rownames(Grid[1,]))]]
```

| OU    | lambda | kappa |      AIC |
|:------|:-------|:------|---------:|
| FALSE | TRUE   | TRUE  | 1552.940 |
| FALSE | TRUE   | FALSE | 1553.164 |
| TRUE  | TRUE   | TRUE  | 1554.246 |
| TRUE  | TRUE   | FALSE | 1554.591 |
| TRUE  | FALSE  | TRUE  | 1563.338 |
| FALSE | FALSE  | TRUE  | 1643.863 |
| TRUE  | FALSE  | FALSE | 1726.400 |
| FALSE | FALSE  | FALSE | 2358.137 |

| Path                  | VarName           | Estimate | StdErr | t.value | p.value |
|:----------------------|:------------------|---------:|-------:|--------:|--------:|
| NA                    | Intercept_logM    |    1.668 |  0.318 |   5.250 |   0.000 |
| NA                    | Intercept_logK    |   -1.759 |  0.566 |   3.107 |   0.002 |
| NA                    | Intercept_logtmax |   -0.575 |  0.655 |   0.878 |   0.380 |
| NA                    | Intercept_logLinf |    6.559 |  0.445 |  14.742 |   0.000 |
| logK -\> logtmax      | b1                |   -0.448 |  0.067 |   6.716 |   0.000 |
| logLinf -\> logtmax   | b2                |    0.407 |  0.086 |   4.731 |   0.000 |
| logtmax -\> logM      | a                 |   -1.022 |  0.037 |  27.732 |   0.000 |
| logM \<-\> logM       | V\[logM\]         |    0.056 |  0.014 |   3.966 |   0.000 |
| logK \<-\> logK       | V\[logK\]         |    0.105 |  0.026 |   4.047 |   0.000 |
| logtmax \<-\> logtmax | V\[logtmax\]      |    0.078 |  0.019 |   4.029 |   0.000 |
| logLinf \<-\> logLinf | V\[logLinf\]      |    0.082 |  0.020 |   4.122 |   0.000 |

## Visualizing output

Finally, we can convert output to formats from other packages, and use
existing and third-party PCM packages to plot, query, and post-process
output.

``` r

# Plot path diagram
my_fitted_DAG = as_fitted_DAG(psem_best)
plot(my_fitted_DAG, type="color") + 
  coord_cartesian(clip = "off")
#> Warning: Cannot determine which variables of this model are binary, so the scale of its coefficients is unknown.
#>   Paths into a binary variable are log odds ratios, while paths into a continuous variable are standardized regression coefficients.
#> ℹ This model was fitted by a version of phylopath older than 1.4.0, which did not record it. Refit it to label the coefficients, and to stop receiving this warning.
```

![](fisheries_files/figure-html/unnamed-chunk-5-1.png)

``` r


# Total, direct, and indirect effects
total_effect(psem_best)
#>         to    from total_effect direct_effect indirect_effect
#> 1     logM    logM    1.0000000     0.0000000       1.0000000
#> 2     logK    logM    0.0000000     0.0000000       0.0000000
#> 3  logtmax    logM    0.0000000     0.0000000       0.0000000
#> 4  logLinf    logM    0.0000000     0.0000000       0.0000000
#> 5     logM    logK    0.4579994     0.0000000       0.4579994
#> 6     logK    logK    1.0000000     0.0000000       1.0000000
#> 7  logtmax    logK   -0.4480233    -0.4480233       0.0000000
#> 8  logLinf    logK    0.0000000     0.0000000       0.0000000
#> 9     logM logtmax   -1.0222668    -1.0222668       0.0000000
#> 10    logK logtmax    0.0000000     0.0000000       0.0000000
#> 11 logtmax logtmax    1.0000000     0.0000000       1.0000000
#> 12 logLinf logtmax    0.0000000     0.0000000       0.0000000
#> 13    logM logLinf   -0.4164192     0.0000000      -0.4164192
#> 14    logK logLinf    0.0000000     0.0000000       0.0000000
#> 15 logtmax logLinf    0.4073488     0.4073488       0.0000000
#> 16 logLinf logLinf    1.0000000     0.0000000       1.0000000
```

We also show how to plot output using phylosignal, although it is
currently unavailable on CRAN and therefore commented out:

``` r

# Load for plotting,
# https://r-pkgs.org/vignettes.html#sec-vignettes-eval-option
library(phylosignal)

# Plot using phylobase
my_phylo4d = as_phylo4d( psem_best )
barplot(my_phylo4d)
```

![](fisheries_files/figure-html/unnamed-chunk-6-1.png)

## Sensitivity to using taxonomic tree

After analysis, we can also conduct sensivity analyses. Here, we show
how to construct a taxonomic tree and use this in place of phylogenetic
information. As before, this requires some code to reformat the data and
then the statistical analysis is simple to specify. The estimated path
coefficients are very similar to estimates when using phyogeny.

``` r

library(ape)
Data = Mlifehist_ver1_0

# Make taxonomic factors
Data$Genus_species = factor( paste0(Data$Genus, "_", Data$Species) )
Data$Genus = factor( Data$Genus )
Data$Family = factor( Data$Family )
Data$Order = factor( Data$Order )

# Make taxonomic tree
tree = ape::as.phylo( 
  ~Order/Family/Genus/Genus_species, 
  data = unique(Data[,c("Order","Family","Genus","Genus_species")]), 
  collapse = FALSE
)
tree$edge.length = rep(1,nrow(tree$edge))
tree = collapse.singles(tree)
tmp = root(tree, node=ape::Ntip(tree)+1 )

# Drop duplicates ... not dealing with variation among stocks within species
Data = Data[match(unique(Data$Genus_species),Data$Genus_species), ]

# log-transform to simplify later syuntax
Data = cbind( Data, "logM" = log(Data[,'M']),
                    "logK" = log(Data[,'K']),
                    "logtmax" = log(Data[,'tmax']),
                    "logLinf" = log(Data[,'Linf']) )

# Only include modeled variables in trait-data passed to phylosem
rownames(Data) = Data$Genus_species
Data = Data[,c('logM','logK','logtmax','logLinf')]

# Fit model
psem_taxon = phylosem( data=Data,
                 tree = tree,
                 sem = sem_structure,
                 estimate_ou = TRUE,
                 control = phylosem_control(quiet = TRUE) )

# Plot path diagram
my_fitted_DAG = as_fitted_DAG(psem_taxon)
plot(my_fitted_DAG, type="color")
#> Warning: Cannot determine which variables of this model are binary, so the scale of its coefficients is unknown.
#>   Paths into a binary variable are log odds ratios, while paths into a continuous variable are standardized regression coefficients.
#> ℹ This model was fitted by a version of phylopath older than 1.4.0, which did not record it. Refit it to label the coefficients, and to stop receiving this warning.
```

![](fisheries_files/figure-html/unnamed-chunk-7-1.png) \# Works cited

Rabosky, Daniel L., Jonathan Chang, Pascal O. Title, et al. 2018. “An
Inverse Latitudinal Gradient in Speciation Rate for Marine Fishes.”
*Nature* 559 (7714): 392–95.
<https://doi.org/10.1038/s41586-018-0273-1>.

Then, Amy Y, John M Hoenig, Norman G Hall, and David A Hewitt. 2015.
“Evaluating the Predictive Performance of Empirical Estimators of
Natural Mortality Rate Using Information on over 200 Fish Species.”
*ICES Journal of Marine Science* 72 (1): 82–92.
<https://doi.org/10.1093/icesjms/fsu136>.

Thorson, James T. 2024. “Trees for Fishes: The Neglected Role for
Phylogenetic Comparative Methods in Fisheries Science.” *Fish and
Fisheries* 25 (1): 168–79. <https://doi.org/10.1111/faf.12800>.
