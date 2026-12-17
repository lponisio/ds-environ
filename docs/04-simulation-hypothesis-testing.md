
# Simulation-based hypothesis testing

##  Lecture summary: 

This chapter introduces model-based hypothesis testing with null and alternative hypotheses, simulation (permutation) to obtain an empirical null distribution, and interpreting p‑values. We then apply this to an ecological case study on hedgerows and bee communities, with a focus on trait differences and biodiversity metrics (α, β, γ).

###  Learning Objectives

By the end, you should be able to:

- Explain the **null** vs **alternative** model and choose a suitable **test statistic**.
- Simulate a **null distribution** and compute an **empirical p‑value**.
- Run an **A/B test** comparing two groups via permutation.
- Define and compute **alpha**, **beta**, and **gamma** diversity from sample data.
- Interpret results in an applied ecology setting (hedgerows vs controls).

###  Hypothesis testing

- **Models** are sets of assumptions about data; the question is **does the model fit?**
- **Null hypothesis**: a well‑defined probabilistic model for how data were generated; we can simulate data **under the null** to understand expected variation.  
- **Alternative hypothesis**: a different generative view; we choose a statistic whose large (or small) values favor the alternative.  
- **Assessing a model**: (1) choose a statistic; (2) simulate the statistic under the null; (3) compare the observed statistic to the simulated distribution (histogram).  
- **Conclusion**: If the observed statistic is inconsistent with the null distribution, the test **rejects the null** in favor of the alternative.  
- **p‑value**: the chance, **under the null**, of seeing the observed statistic or something **more extreme in the direction of the alternative**.

###  A/B testing
**What is A/B testing?**  
We compare outcomes between two conditions --- **A** (control; e.g., unrestored field edges) and **B** (treatment; e.g., hedgerows) --- to compare a metric such as **species richness**. Random assignment can support a causal interpretation. When we compare existing field sites, differences in their surroundings can also affect richness.

**Design & notation.** Let groups be \(g\in\{A,B\}\). For site \(i\) in group \(g\), observe outcome \(Y_{ig}\) (e.g., Shannon diversity). A simple test statistic is the **difference in means**  
\[
 (T_{obs})= \bar{Y}_B - \bar{Y}_A 
\]

($\bar{Y}$ denotes average, pronounced y-bar)

**Randomization/permutation test.** Under the null, the labels we shuffle must be exchangeable. For example, if treatment was assigned within pairs of fields, either field in each pair could have received it.

1. Compute the observed statistic ($T_{obs}$)  

2. **Shuffle** the group labels (respecting any blocks/years; see below) many times (e.g., 10,000 permutations).  

3. Recompute ($t_{sim}$) for each shuffle to form the **empirical null**, $T_{sim}$ 

4. For randomly drawn shuffles, calculate the two-sided p-value as `(1 + sum(abs(T_sim) >= abs(T_obs))) / (1 + length(T_sim))`. The extra one counts the observed arrangement. With 99 shuffles, even a result beyond every shuffled value gives `1/100` [@PhipsonSmyth2010].

**Blocking and paired designs.** If sites are naturally paired (e.g., each hedgerow matched to a nearby control) or sampled across **years**, compute the statistic **within block/year**, then average across blocks. Keep each treatment assignment together. For example, swap labels within matched pairs, and if a site has a single treatment across several years, move its whole time series together.


## Demo: A/B Testing with Mauna Loa CO₂

> **Goal.** Use the Mauna Loa monthly CO₂ record to run a two‑sided **A/B test** with a **permutation (randomization)** test.  
> **A** = 1960s, **B** = 2010s. Outcome: monthly change Δ ppm. We **block by month‑of‑year** to preserve seasonality.  
> Then tackle an **in-class challenge** on seasonal amplitude (per‑year max−min).


``` r
library("tidyverse", quietly = TRUE)

# Set a seed for reproducibility of permutations
set.seed(1)
```

### Import CO₂ monthly data

The file is in `data/co2_mm_mlo.txt` (copied with this Rmd). We skip commented header lines and parse the monthly **average** and **de‑seasonalized** series. In this file, `-9.99` and `-0.99` flag missing metadata.


``` r
co2 <- readr::read_table(
    file = "data/co2_mm_mlo.txt",
    comment = "#",
    col_names = c("year","month","decimal_date","average","deseasonalized",
                  "ndays","stdev_days","unc_month"),
    na = c("-1", "-9.99", "-0.99")
  )
```

```
## 
## ── Column specification ────────────────────────────────────────────────────────
## cols(
##   year = col_double(),
##   month = col_double(),
##   decimal_date = col_double(),
##   average = col_double(),
##   deseasonalized = col_double(),
##   ndays = col_double(),
##   stdev_days = col_double(),
##   unc_month = col_double()
## )
```

``` r
glimpse(co2)
```

```
## Rows: 809
## Columns: 8
## $ year           <dbl> 1958, 1958, 1958, 1958, 1958, 1958, 1958, 1958, 1958, 1…
## $ month          <dbl> 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 1, 2, 3, 4, 5, 6, 7, 8…
## $ decimal_date   <dbl> 1958.203, 1958.288, 1958.370, 1958.455, 1958.537, 1958.…
## $ average        <dbl> 315.71, 317.45, 317.51, 317.27, 315.87, 314.93, 313.21,…
## $ deseasonalized <dbl> 314.44, 315.16, 314.69, 315.15, 315.20, 316.21, 316.11,…
## $ ndays          <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA,…
## $ stdev_days     <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA,…
## $ unc_month      <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA,…
```

### Create the outcome and define A/B groups

We compute **Δ ppm** month‑to‑month and subset to the **1960s** and **2010s**. We also keep `month_name` to block permutations by month (preserving seasonality).


``` r
library(dplyr)
co2_delta <- co2 %>%
    arrange(year, month) %>%
    mutate(
      delta = average - dplyr::lag(average),
      decade = floor(year / 10) * 10,
      month_name = month.abb[month]
    )
```



``` r
### subset to the decades of interest (could also use filter) 
co2_ab <- co2_delta %>%
  filter(decade %in% c(1960, 2010), !is.na(delta))

## Base R option
## co2_ab <- subset(co2_delta, decade %in% c(1960, 2010) & !is.na(delta))

co2_ab$group <- ifelse(co2_ab$decade == 1960, "A_1960s", "B_2010s")
table(co2_ab$group)
```

```
## 
## A_1960s B_2010s 
##     120     120
```

### Observed effect (difference in means)

Our statistic: \(\Delta = \bar{\Delta}_{2010s} - \bar{\Delta}_{1960s}\). Positive values imply faster month‑to‑month increases in the 2010s.


``` r
## calculate the mean delta by group
obs_means <- co2_ab %>%
  group_by(group) %>%
  summarize(T_obs = mean(delta))

T_obs <- obs_means$T_obs[obs_means$group == "B_2010s"] - obs_means$T_obs[obs_means$group == "A_1960s"]
T_obs
```

```
## [1] 0.13175
```

``` r
## base R option
## obs_means <- tapply(co2_ab$delta, co2_ab$group, mean, na.rm = TRUE)

## T_obs <- obs_means["B_2010s"] - obs_means["A_1960s"]
## names(T_obs) <- "T_obs"
```

### Permutation test (two‑sided), **blocked by month**

We permute the **group labels within each month-of-year** to preserve seasonal structure under the assumption that January values, for example, could exchange decade labels. Nearby months can still be correlated. Treat this shuffle as a classroom model for comparing decades.


``` r
perm_once_blocked <- function(df) {
  gp <- df$group
  for (m in unique(df$month_name)) {
    idx <- which(df$month_name == m)
    gp[idx] <- sample(gp[idx], replace = FALSE)
  }
  mean(df$delta[gp == "B_2010s"]) - mean(df$delta[gp == "A_1960s"])
}

B <- 5000
T_star <- replicate(B, perm_once_blocked(co2_ab))

# Two-sided permutation p-value
p_perm <- (1 + sum(abs(T_star) >= abs(T_obs))) / (1 + length(T_star))
p_perm
```

```
## [1] 0.00359928
```

#### Visualize the permutation null


``` r
tibble(T_star = T_star) %>%
    ggplot(aes(x = T_star)) +
    geom_histogram(bins = 40, alpha = 0.7) +
    geom_vline(xintercept = T_obs, linetype = 2) +
    geom_vline(xintercept = -T_obs, linetype = 2) +
    labs(title = "Permutation null for Δ (2010s − 1960s), blocked by month",
         x = "Permuted Δ", y = "Count") +
    theme_minimal()
```

<img src="04-simulation-hypothesis-testing_files/figure-html/perm-plot-1.png" alt="" width="672" />
Report the observed difference in ppm and the p-value. How unusual was the difference under this shuffle?



#### Sanity check: raw Δ distributions


``` r
ggplot(subset(co2_ab, !is.na(delta)), aes(x = delta, fill = group)) +
    geom_histogram(position = "identity", alpha = 0.5, bins = 30) +
    labs(x = "Monthly change Δ ppm", y = "Count",
         title = "Monthly CO₂ growth: 1960s vs 2010s") +
    theme_minimal()
```

<img src="04-simulation-hypothesis-testing_files/figure-html/delta-dists-1.png" alt="" width="672" />

---

### Challenge Problem — Seasonal amplitude A/B test

**Question.** Is the **seasonal amplitude** (per‑year `max(average) − min(average)`) different between the **1960s** and the **2010s**? Predict which decade has the larger swing before comparing the two tails.

**First, make a plan:**
1) Use years with all 12 monthly concentrations to compute yearly amplitudes.
2) Define A (1960s years) and B (2010s years).  
3) Observed effect: mean(amplitude\_B) − mean(amplitude\_A).  
4) Permutation test at the **year level** by randomly reassigning years to A/B (keeping counts fixed).


``` r
# Build amplitudes for complete years
amp <- co2 %>%
  group_by(year) %>%
  filter(n() == 12, all(!is.na(average))) %>%
  summarize(average = max(average) - min(average)) %>%
  mutate(decade = floor(year / 10) * 10)

amp_ab <- subset(amp, decade %in% c(1960, 2010))
amp_ab$group <- ifelse(amp_ab$decade == 1960, "A_1960s", "B_2010s")

# Observed effect
obs_amp <- tapply(amp_ab$average, amp_ab$group, mean, na.rm = TRUE)
T_obs_amp <- obs_amp["B_2010s"] - obs_amp["A_1960s"]
names(T_obs_amp) <- "T_obs_amp"

# Year-level permutation (keeps A/B year counts fixed)
B <- 5000
T_star_amp <- replicate(B, {
  gp <- sample(amp_ab$group, replace = FALSE)
  mean(amp_ab$average[gp == "B_2010s"]) - mean(amp_ab$average[gp == "A_1960s"])
})
p_two_sided_amp <- (1 + sum(abs(T_star_amp) >= abs(T_obs_amp))) / (B + 1)

T_obs_amp; p_two_sided_amp
```

```
## T_obs_amp 
##     0.425
```

```
## [1] 0.04019196
```

Report the difference in seasonal amplitude in ppm. What does the year-level shuffle tell you about the two decades?


### Biodiversity metrics: α, β, γ diversity
- **Alpha (α) diversity**: **within‑site** diversity (e.g., species richness per site). It captures local diversity at the sampling unit.  

**Richness (S or $^0$𝐷 )**

- Use when: You care about how many species (checklists, conservation targets for rarity).
- Counts each detected species once, whether you saw it once or fifty times.
- Caveat: Longer surveys often detect more species. Rarefaction lets us compare expected richness at a common sampling effort.

**Shannon**

- \(H'=-\sum_i p_i\ln p_i\) [@Shannon1948]
- Use when: You want a balance of richness and evenness; you care about “typical” species.
- Emphasizes: Intermediate weighting—neither rare nor dominant species overly control the value.

**Simpson**

- \(1-\sum_i p_i^2\) [@Simpson1949]
- Inverse Simpson \(^{2}D=1/\sum_i p_i^2\)
- Use when: You care about dominance/common species. 
- Emphasizes: Down-weights rare species strongly.

**Hill numbers** 

Hill numbers express diversity as the number of equally common species that would give the same value [@Hill1973]. Here \(p_i\) is the proportion of individuals belonging to species \(i\).

- \(^{0}D\): richness (S)
- \(^{1}D = \exp(H')\): effective species corresponding to Shannon
- \(^{2}D = 1/\sum p_i^2\): inverse Simpson (down-weights rare species)

###  Functional diversity (trait-based)

**What is a functional trait?** 
A measurable species life history or phenotypic characteristic that influences performance: **body size**, **diet breadth/specialization**, **tongue length**, **phenology**, **nesting substrate**, etc.

Functional diversity: is the variation in organisms’ functional traits within a community—i.e., the breadth and distribution of ways species “make a living” and affect ecosystem processes. 

**Common trait diversity metrics**

- **Functional richness (FRic)** — volume of trait space occupied (convex hull) [@Villeger2008]. Often increases with species richness ($\alpha$ diversity).
- **Functional evenness (FEve)** — how evenly abundances are distributed in trait space [@Villeger2008].  

![High Feve](fig/funcDiv/FEven_high.png){width=65%}

![Low FEve](fig/funcDiv/FEven_low.png){width=65%}

- **Functional divergence (FDiv)** — degree to which abundances lie toward trait extremes [@Villeger2008].  

![High FDiv](fig/funcDiv/FDiv_high.png){width=65%}

![Low FDiv](fig/funcDiv/FDiv_low.png){width=65%}

- **Functional dispersion (FDis)** is the average distance to the community’s trait centroid, weighted by relative abundance. **Rao’s Q** uses the trait distance between two randomly drawn individuals [@Laliberte2010; @Rao1982].

![High FDis](fig/funcDiv/Fdis_high.png){width=65%}

![Low FDis](fig/funcDiv/FDis_low.png){width=65%}

**Interpretation guide** 

- Higher **FRic/FDis**: broader strategies; potential for complementarity.
- Higher **FEve**: reduced dominance by a single strategy; balanced species functions.  
- Higher **FDiv**: niche differentiation; extremes well represented.

**Traits as mechanisms.** Certain habitat types may shift **functional trait** composition (e.g., body size, nesting substrate, diet breadth), increasing **functional divergence** and **evenness**, which can **increase β** by promoting niche differentiation. 

### Beta diversity (among-site turnover)

- **Beta (\(\beta\)) diversity**: *compositional variation among sites* (how different communities are). 
- **Gamma (γ) diversity**: **regional** or pooled diversity across all sites in the study.  

Traditional calculation: 

  1. **Multiplicative** [@Whittaker1972]: \(\beta_W = \dfrac{\gamma}{\bar{\alpha}}\) 
  2. Additive: \(\gamma - \bar{\alpha}\).

**Community Nestedness vs. Turnover (Replacement)**

- **Nestedness**: communities with fewer species are **subsets** of richer ones (shared core + losses).  
  - Metric: **NODF** — Nestedness based on Overlap and Decreasing Fill [@AlmeidaNeto2008].
- **Turnover (replacement)**: differences across sites occur because **species are replaced**, not just lost.  
  - Partitioning \(\beta\) into **turnover vs. nestedness** components clarifies processes [@Baselga2010].

**Why it matters**  
- If communities are **nested**, ask whether a gradient could explain why some sites hold a subset of the species found at others.
- If patterns show **turnover**, environments/resources are heterogeneous; restoration may create distinct assemblages.  
- Use a turnover–nestedness partition to quantify the contribution of replacement to dissimilarity [@Baselga2010].


![Beta diversity from nestedness](fig/funcDiv/BetaDiversity_Partition_nest.png){width=65%}

![Beta diversity from turnover](fig/funcDiv/BetaDiversity_Partition_turnover.png){width=65%}


**Multivariate dispersion workflow**

1. Compute a site-by-site dissimilarity matrix (e.g., Bray–Curtis for abundance) [@Anderson2006].

![Dissimilarity matrix](fig/funcDiv/BetaDispersion_Workflow_Anderson2006_page-00.png){width=65%}

2. Ordinate (PCoA).

![PCoa](fig/funcDiv/BetaDispersion_Workflow_Anderson2006_page-01.png){width=65%}


3. Compute distances of sites to their **group centroid** using the ordination coordinates.

![Group centroids boxplot](fig/funcDiv/BetaDispersion_Workflow_Anderson2006_page-02.png){width=65%}


4. Compare mean distances among groups with a permutation test (`vegan::permutest` on the `betadisper` result).

![Permutation](fig/funcDiv/BetaDispersion_Workflow_Anderson2006_page-03.png){width=65%}


**What’s a dissimilarity matrix?**

Suppose you net ten bees at each of three field margins with the same sampling effort. Before calculating anything, decide which two margins have the most similar mix of bees.


``` r
bee_counts <- rbind("Bombus vosnesenskii" = c(5, 0, 2),
                    "Halictus ligatus" = c(3, 4, 1),
                    "Apis mellifera" = c(2, 6, 7))
colnames(bee_counts) <- c("Site 1", "Site 2", "Site 3")
```


|                    | Site 1| Site 2| Site 3|
|:-------------------|------:|------:|------:|
|Bombus vosnesenskii |      5|      0|      2|
|Halictus ligatus    |      3|      4|      1|
|Apis mellifera      |      2|      6|      7|

<div class="figure">
<img src="04-simulation-hypothesis-testing_files/figure-html/field-margin-counts-1.png" alt="Each bar is a sample of ten bees. Segment heights give the counts of each species in this hypothetical survey." width="672" />
<p class="caption">(\#fig:field-margin-counts)Each bar is a sample of ten bees. Segment heights give the counts of each species in this hypothetical survey.</p>
</div>

In the table above, each column is one site. In a dissimilarity matrix, there is one row and one column per site. Its diagonal is zero because each site matches itself. The entries across the diagonal mirror one another because comparing site 1 with site 2 gives the same distance as comparing site 2 with site 1.

We’ll use **Bray–Curtis dissimilarity** between two sites \(x\) and \(y\) [@BrayCurtis1957]:
\[
\mathrm{BC}(x,y) \;=\; \frac{\sum_i |x_i - y_i|}{\sum_i (x_i + y_i)} \,.
\]

|         | Site1 | Site2 | Site3 |
|:-------:|:-----:|:-----:|:-----:|
| Site1   |   0     |   0.5   |   0.5   |
| Site2   |   0.5   |   0     |   0.3   |
| Site3   |   0.5   |   0.3   |   0     |

For sites 2 and 3, the species counts differ by 2, 3, and 1 bees. Divide their sum by the 20 bees in those two samples to get 0.30. Does the smallest distance in the table match your prediction? In R, `vegan::vegdist(t(bee_counts))` makes this comparison with sites as rows.

**When to use which dissimilarity?**

- **Bray–Curtis** (abundances) compares species counts. A species absent from both samples contributes nothing to the distance.
- **Jaccard / Sørensen** (presence–absence): use when only detection/non-detection is reliable.  

###  Biotic homogenization and traits

**Biotic homogenization** means communities become **more similar** over space or through time (i.e., **β‑diversity decreases**). In the hedgerow context, the hypothesis is that restoration **counteracts homogenization** by creating habitat heterogeneity that supports distinct species sets across sites.

**Ecological (environmental) filtering**: abiotic and biotic conditions of a habitat *select* species/traits that can persist, favoring some strategies and excluding others. Filtering helps explain shifts in community composition and trait distributions across environments (see general synthesis in [@Legendre2012]).

- Ex: In conventional margins, frequent disturbance/resources may filter for **small, generalist, ground‑nesting** bees.  
- Restored **hedgerows** can **relax** filters, allowing a *wider trait set* and greater community heterogeneity.

---


## Discussion & Reflection: Ponisio et al. (2016): On-farm habitat restoration counters biotic homogenization in intensively managed agriculture 

Read the [published article](https://doi.org/10.1111/gcb.13117) [@Ponisio2016].

<div style="margin: 1rem 0;">
<embed src="readings/reading-Ponisio2016.pdf" type="application/pdf" width="100%" height="800px" />
</div>

### Pre‑class reflection (please submit short answers via canvas)

Use short, evidence-based answers linked to the paper. Where asked, reference the figure, method, or statistic that supports your claim. We will cover these same questions during our in class discussion.


1. **Core claim in one sentence.** In your own words, summarize the central finding about hedgerows and community heterogeneity (β-diversity). What *measure* of β-diversity did the study use, and why was a null-model correction necessary?

2. **Trait perspective.** Choose one trait measure in Figure 4. What does it measure, and how do mature hedgerows compare with controls?

3. **Ecological filter.** What evidence suggests conventional field margins act as an ecological filter on bee traits (e.g., body size, specialization, nesting)? Give one concrete example reported in the paper. 

4. **Nestedness vs. replacement.** What does it mean that communities were generally *not* nested (NODF), and what other evidence would you look for to assess species **replacement** as a source of β-diversity? How might a nested pattern have changed the interpretation?

5. **Measurement choice.** The paper uses an **abundance-based dissimilarity** estimator that accounts for unseen species and then computes **multivariate dispersion** (distance to group centroid) as β-diversity. Explain why naïvely comparing average pairwise dissimilarities could be misleading without these controls.

---


## Lab: Do the bees at hedgerows and weedy field margins (controls) have the same distribution of traits? 




Do restored hedgerows and weedy field margins attract bees of different body sizes? We’ll use the specimen and trait data from the hedgerow study and compare our results with Figure 4a–b. The study randomized individuals from the regional pool. Our simpler classroom test shuffles habitat labels among sites sampled in the same year [@Ponisio2016].

**Conservation/ecology Topics** 

- Become familiar with different metrics of biodiversity, including trait diversity.  
- Become familiar with the concept of biotic homogenization. 

**Computational Topics**

- Join data 
- Make histograms 
- Subsetting, reshaping data using dplyr (more practice)
- Use logical indexing to subset data (more practice)
- Write functions (more practice)
- Write for loops (more practice)

**Statistical Topics**

- AB testing, simulating the null hypothesis 
- Calculate empirical p-values
- Interpret the observed trait means relative to a null distribution

-------------------------------


``` r
# Load necessary libraries in R
library(tidyverse)

# For reproducibility purposes
set.seed(123)
```


``` r
## read in the specimen data 
spec <- read.csv("data/specimens-complete.csv")

## explore the columns
str(spec)
```

```
## 'data.frame':	186842 obs. of  40 variables:
##  $ UniqueID      : chr  "M2007SR1Barger_001" "M2007SR1Barger_002" "M2007SR1Barger_003" "M2007SR1Barger_004" ...
##  $ TempID        : int  17590 17591 17598 17599 17600 17601 17602 17603 17604 17605 ...
##  $ Sex           : chr  "m" "f" "m" "f" ...
##  $ Determiner    : chr  "M. Hauser" "R. Thorp" "R. Thorp" "R. Thorp" ...
##  $ DateDetermined: chr  "4/12/11" "7/2/08" "7/2/08" "7/2/08" ...
##  $ Collector     : chr  "K. Ullmann" "K. Ullmann" "K. Ullmann" "K. Ullmann" ...
##  $ NetNumber     : int  NA NA NA NA NA NA NA NA NA NA ...
##  $ Notes         : chr  "" "" "" "" ...
##  $ BeeNonbee     : chr  "non-bee" "bee" "bee" "bee" ...
##  $ Order         : chr  "Diptera" "Hymenoptera" "Hymenoptera" "Hymenoptera" ...
##  $ Family        : chr  "Syrphidae" "Halictidae" "Megachilidae" "Apidae" ...
##  $ Genus         : chr  "Eupeodes" "Lasioglossum" "Megachile" "Ceratina" ...
##  $ SubGenus      : chr  "" "(Dialictus)" "" "" ...
##  $ Species       : chr  "fumipennis" "incompletum" "gentilis" "acantha" ...
##  $ SubSpecies    : chr  "" "" "" "" ...
##  $ PlantGenus    : chr  "Brassica" "Brassica" "Marrubium" "Marrubium" ...
##  $ PlantSpecies  : chr  "sp." "sp." "vulgare" "vulgare" ...
##  $ Date          : chr  "4/24/07" "4/24/07" "4/24/07" "4/24/07" ...
##  $ SampleRound   : int  1 1 1 1 1 1 1 1 1 1 ...
##  $ SiteStatus    : chr  "control" "control" "control" "control" ...
##  $ NetPan        : chr  "net" "net" "net" "net" ...
##  $ StartTime     : chr  "15:14:00" "15:14:00" "15:14:00" "15:14:00" ...
##  $ EndTime       : chr  "17:21:00" "17:21:00" "17:21:00" "17:21:00" ...
##  $ TempStart     : num  26.4 26.4 26.4 26.4 26.4 ...
##  $ TempEnd       : num  24.9 24.9 24.9 24.9 24.9 ...
##  $ WindStart     : num  1 1 1 1 1 1 1 1 1 1 ...
##  $ WindEnd       : num  1.7 1.7 1.7 1.7 1.7 1.7 1.7 1.7 1.7 1.7 ...
##  $ SkyStart      : chr  "clear" "clear" "clear" "clear" ...
##  $ SkyEnd        : chr  "clear" "clear" "clear" "clear" ...
##  $ WeatherNotes  : chr  "" "" "" "" ...
##  $ Site          : chr  "Barger" "Barger" "Barger" "Barger" ...
##  $ Country       : chr  "USA" "USA" "USA" "USA" ...
##  $ State         : chr  "CA" "CA" "CA" "CA" ...
##  $ County        : chr  "Yolo" "Yolo" "Yolo" "Yolo" ...
##  $ GPS           : chr  "N38 34.575 W121 49.834" "N38 34.575 W121 49.834" "N38 34.575 W121 49.834" "N38 34.575 W121 49.834" ...
##  $ Year          : int  2007 2007 2007 2007 2007 2007 2007 2007 2007 2007 ...
##  $ JulianDate    : int  114 114 114 114 114 114 114 114 114 114 ...
##  $ GenusSpecies  : chr  "Eupeodes fumipennis" "Lasioglossum (Dialictus) incompletum" "Megachile gentilis" "Ceratina acantha" ...
##  $ SiteStatusBACI: chr  "hedgerow" "hedgerow" "hedgerow" "hedgerow" ...
##  $ ypr           : int  0 0 0 0 0 0 0 0 0 0 ...
```

Each row is a uniquely identified insect specimen and all of it's attributes. If we explore the species ID-related columns in more depth, we can see that there are many different types of insects in addition to bees. There are also some specimens that have never been IDed (missed data is a blank cell in these case). 


``` r
unique(spec$Order)
```

```
##  [1] "Diptera"     "Hymenoptera" "Coleoptera"  "Hemiptera"   "Lepidoptera"
##  [6] ""            "Araneae"     "Orthoptera"  "Odonata"     "Homoptera"  
## [11] "Mantodea"
```

``` r
unique(spec$Family)
```

```
##  [1] "Syrphidae"    "Halictidae"   "Megachilidae" "Apidae"       ""            
##  [6] "Pieridae"     "Lycaenidae"   "Colletidae"   "Vespidae"     "Nymphalidae" 
## [11] "Chrysididae"  "Andrenidae"   "Hesperiidae"  "Formicidae"   "Crabronidae" 
## [16] "Tachinidae"   "Sphecidae"    "Conopidae"    "Ulidiidae"    "Cicadellidae"
## [21] "Chloropidae"  "Simuliidae"   "Melittidae"   "Pipunculidae" "Papilionidae"
```

``` r
sort(unique(spec$GenusSpecies))
```

```
##   [1] ""                                         
##   [2] "Agapostemon texanus"                      
##   [3] "Allograpta exotica"                       
##   [4] "Allograpta micrura"                       
##   [5] "Allograpta obliqua"                       
##   [6] "Anasimyia lunulatus"                      
##   [7] "Ancistrocerus catskill"                   
##   [8] "Ancistrocerus lineativentris"             
##   [9] "Ancistrocerus spilogaster"                
##  [10] "Andrena angustitarsata"                   
##  [11] "Andrena astragali"                        
##  [12] "Andrena auricoma"                         
##  [13] "Andrena caerulea"                         
##  [14] "Andrena candida"                          
##  [15] "Andrena cerasifolii"                      
##  [16] "Andrena cercocarpi"                       
##  [17] "Andrena chlorogaster"                     
##  [18] "Andrena chlorura"                         
##  [19] "Andrena cressonii infasciata"             
##  [20] "Andrena knuthiana"                        
##  [21] "Andrena melanochroa"                      
##  [22] "Andrena microchlora"                      
##  [23] "Andrena misella"                          
##  [24] "Andrena nigrocaerulea"                    
##  [25] "Andrena orthocarpi"                       
##  [26] "Andrena piperi"                           
##  [27] "Andrena scurra"                           
##  [28] "Andrena semipunctata"                     
##  [29] "Andrena sp."                              
##  [30] "Andrena subaustralis"                     
##  [31] "Andrena subchalybea"                      
##  [32] "Andrena submoesta"                        
##  [33] "Andrena w-scripta"                        
##  [34] "Anthidiellum notatum robertsoni"          
##  [35] "Anthidium illustre"                       
##  [36] "Anthidium illustre robertsoni"            
##  [37] "Anthidium manicatum"                      
##  [38] "Anthidium utahense"                       
##  [39] "Anthidium utahense robertsoni"            
##  [40] "Anthophora curta"                         
##  [41] "Anthophora edwardsii"                     
##  [42] "Anthophora urbana"                        
##  [43] "Anthophorula chionura"                    
##  [44] "Aporinellus fasciatus"                    
##  [45] "Asemosyrphus polygrammus"                 
##  [46] "Ashmeadiella aridula"                     
##  [47] "Ashmeadiella aridula astragali"           
##  [48] "Ashmeadiella bucconis denticulata"        
##  [49] "Ashmeadiella cactorum basalis"            
##  [50] "Ashmeadiella californica"                 
##  [51] "Ashmeadiella gilletti"                    
##  [52] "Ashmeadiella salviae basalis"             
##  [53] "Ashmeadiella timberlakei"                 
##  [54] "Ashmeadiella timberlakei solida"          
##  [55] "Atalopedes campestris"                    
##  [56] "Atilides halesus"                         
##  [57] "Battus philenor"                          
##  [58] "Belomicrus sericeum"                      
##  [59] "Bembix americana"                         
##  [60] "Bombus"                                   
##  [61] "Bombus californicus"                      
##  [62] "Bombus crotchii"                          
##  [63] "Bombus melanopygus"                       
##  [64] "Bombus vandykei"                          
##  [65] "Bombus vosnesenskii"                      
##  [66] "Brephidium exilis"                        
##  [67] "Calliopsis boharti"                       
##  [68] "Calliopsis fracta"                        
##  [69] "Calliopsis hesperia equina"               
##  [70] "Calliopsis scitula"                       
##  [71] "Calliopsis scutellaris"                   
##  [72] "Callophrys augustinus"                    
##  [73] "Ceratina acantha"                         
##  [74] "Ceratina arizonensis"                     
##  [75] "Ceratina dallatorreana"                   
##  [76] "Ceratina nanula"                          
##  [77] "Ceratina punctigena"                      
##  [78] "Ceratina sequoiae"                        
##  [79] "Ceratina timberlakei"                     
##  [80] "Ceriana tridens"                          
##  [81] "Chalybion californicum"                   
##  [82] "Chelostoma phaceliae"                     
##  [83] "Chlorion aerarium"                        
##  [84] "Chrysis amala"                            
##  [85] "Chrysis scitule"                          
##  [86] "Chrysura inusitata"                       
##  [87] "Chrysura pacifica"                        
##  [88] "Chrysura sagmatis"                        
##  [89] "Coelioxys apacheorum"                     
##  [90] "Coelioxys gilensis"                       
##  [91] "Coelioxys novomexicanus"                  
##  [92] "Coelioxys octodentatus"                   
##  [93] "Coenonympha tullia"                       
##  [94] "Colias eurytheme"                         
##  [95] "Colletes fulgidus"                        
##  [96] "Colletes hyalinus"                        
##  [97] "Colletes hyalinus gaudialis"              
##  [98] "Copestylum mexicanum"                     
##  [99] "Cupido amyntula"                          
## [100] "Cylindromyia"                             
## [101] "Diadasia australis"                       
## [102] "Diadasia bituberculata"                   
## [103] "Diadasia chionura"                        
## [104] "Diadasia consociata"                      
## [105] "Diadasia diminuta"                        
## [106] "Diadasia enavata"                         
## [107] "Diadasia nigrifrons"                      
## [108] "Diadasia ochracea"                        
## [109] "Diadasia rinconis"                        
## [110] "Dianthidium pudicum"                      
## [111] "Dianthidium ulkei"                        
## [112] "Dufourea sp."                             
## [113] "Dufourea sp. 1"                           
## [114] "Ectemnius areuatus"                       
## [115] "Ectemnius spinifer"                       
## [116] "Eristalinus aeneus"                       
## [117] "Eristalis arbustorum"                     
## [118] "Eristalis hirta"                          
## [119] "Eristalis stipator"                       
## [120] "Eristalis tenax"                          
## [121] "Erynnis funeralis"                        
## [122] "Eucera actuosa"                           
## [123] "Eucera dorsata"                           
## [124] "Eucera edwardsii"                         
## [125] "Eucera frater"                            
## [126] "Eucera frater albopilosa"                 
## [127] "Eucera sp."                               
## [128] "Eucera virgata"                           
## [129] "Eumenes crucifera"                        
## [130] "Eumerus"                                  
## [131] "Eumerus strigatus"                        
## [132] "Euodynerus annulatus"                     
## [133] "Euodynerus foraminatus"                   
## [134] "Euodynerus hidalgo"                       
## [135] "Eupeodes fumipennis"                      
## [136] "Eupeodes volucris"                        
## [137] "Euxesta"                                  
## [138] "Ferdinandea"                              
## [139] "Gymnosoma"                                
## [140] "Gymnosomam"                               
## [141] "Habropoda tristissima"                    
## [142] "Halictus farinosus"                       
## [143] "Halictus ligatus"                         
## [144] "Halictus tripartitus"                     
## [145] "Hedychridium paulum"                      
## [146] "Hedychridium soliarellae"                 
## [147] "Helophilus latifrons"                     
## [148] "Heriades occidentalis"                    
## [149] "Hesperapis ilicifoliae"                   
## [150] "Hesperapis regularis"                     
## [151] "Hoplitis albifrons"                       
## [152] "Hoplitis albifrons maura"                 
## [153] "Hoplitis grinnelli"                       
## [154] "Hoplitis producta gracilis"               
## [155] "Hoplitis sambuci"                         
## [156] "Hylaeus"                                  
## [157] "Hylaeus calvus"                           
## [158] "Hylaeus conspicuus"                       
## [159] "Hylaeus episcopalis"                      
## [160] "Hylaeus leptocephalus"                    
## [161] "Hylaeus mesillae"                         
## [162] "Hylaeus rudbeckiae"                       
## [163] "Hylaeus sp."                              
## [164] "Hylaeus verticalis"                       
## [165] "Isodontia elegans"                        
## [166] "Junonia coenia"                           
## [167] "Lapposyrphus lapponicus"                  
## [168] "Lasioglossum (Dialictus)"                 
## [169] "Lasioglossum (Dialictus) brunneiventre"   
## [170] "Lasioglossum (Dialictus) diversopunctatum"
## [171] "Lasioglossum (Dialictus) impavidum"       
## [172] "Lasioglossum (Dialictus) incompletum"     
## [173] "Lasioglossum (Dialictus) knereri"         
## [174] "Lasioglossum (Dialictus) punctatoventre"  
## [175] "Lasioglossum (Dialictus) sp."             
## [176] "Lasioglossum (Dialictus) sp. BM"          
## [177] "Lasioglossum (Dialictus) tegulare group"  
## [178] "Lasioglossum (Evylaeus)"                  
## [179] "Lasioglossum (Evylaeus) diatretum"        
## [180] "Lasioglossum (Evylaeus) granosum"         
## [181] "Lasioglossum (Evylaeus) kincaidii"        
## [182] "Lasioglossum (Evylaeus) nigrescens"       
## [183] "Lasioglossum (Evylaeus) sp."              
## [184] "Lasioglossum (Evylaeus) sp. 3M"           
## [185] "Lasioglossum (Evylaeus) sp. 4"            
## [186] "Lasioglossum (Evylaeus) sp. B"            
## [187] "Lasioglossum (Evylaeus) sp. I"            
## [188] "Lasioglossum (Evylaeus) sp. P"            
## [189] "Lasioglossum diversopunctatum"            
## [190] "Lasioglossum mellipes"                    
## [191] "Lasioglossum olympiae"                    
## [192] "Lasioglossum ovaliceps"                   
## [193] "Lasioglossum punctatoventre"              
## [194] "Lasioglossum sisymbrii"                   
## [195] "Lasioglossum titusi"                      
## [196] "Leptochilus irwini"                       
## [197] "Leptochilus rufinodus"                    
## [198] "Lerodea eufala"                           
## [199] "Limentis lorquini"                        
## [200] "Lycaena helloides"                        
## [201] "Mallota sackeni"                          
## [202] "Megachile"                                
## [203] "Megachile angelarum"                      
## [204] "Megachile apicalis"                       
## [205] "Megachile brevis"                         
## [206] "Megachile coquilletti"                    
## [207] "Megachile fidelis"                        
## [208] "Megachile frugalis"                       
## [209] "Megachile gentilis"                       
## [210] "Megachile lippiae"                        
## [211] "Megachile montivaga"                      
## [212] "Megachile occidentalis"                   
## [213] "Megachile onobrychidis"                   
## [214] "Megachile parallela"                      
## [215] "Megachile prosopidis"                     
## [216] "Megachile rotundata"                      
## [217] "Megachile texana"                         
## [218] "Melissodes agilis"                        
## [219] "Melissodes communis alopex"               
## [220] "Melissodes lupinus"                       
## [221] "Melissodes robustior"                     
## [222] "Melissodes stearnsi"                      
## [223] "Melissodes tepida timberlakei"            
## [224] "Myathropa florea"                         
## [225] "Neocnemodon"                              
## [226] "Neocnemodon sp"                           
## [227] "Nomada hesperia"                          
## [228] "Nomada sp. 3"                             
## [229] "Nomada sp. 3M"                            
## [230] "Nomada sp. 5"                             
## [231] "Nomada sp. A"                             
## [232] "Nomada sp. AM"                            
## [233] "Nomada sp. CK-1"                          
## [234] "Nomada sp. CK-1M"                         
## [235] "Nomada sp. CK-2M"                         
## [236] "Nomada sp. CKM-2"                         
## [237] "Nomada sp. HS-Y-1"                        
## [238] "Odontomyia sp"                            
## [239] "Osmia"                                    
## [240] "Osmia aglaia"                             
## [241] "Osmia atrocyanea"                         
## [242] "Osmia brevis"                             
## [243] "Osmia californica"                        
## [244] "Osmia cara"                               
## [245] "Osmia coloradensis"                       
## [246] "Osmia cyanella"                           
## [247] "Osmia densa"                              
## [248] "Osmia gabrielis"                          
## [249] "Osmia gaudiosa"                           
## [250] "Osmia glauca"                             
## [251] "Osmia granulosa"                          
## [252] "Osmia laeta"                              
## [253] "Osmia lignaria propinqua"                 
## [254] "Osmia nemoris"                            
## [255] "Osmia odontogaster"                       
## [256] "Osmia pusilla"                            
## [257] "Osmia regulina"                           
## [258] "Osmia sp. CK-BR"                          
## [259] "Osmia sp. MB"                             
## [260] "Osmia sp. MD"                             
## [261] "Osmia sp. MG"                             
## [262] "Osmia sp. MJ"                             
## [263] "Osmia texana"                             
## [264] "Osmia trevoris"                           
## [265] "Palpada alhambra"                         
## [266] "Panurginus"                               
## [267] "Panurginus nigrellus"                     
## [268] "Panurginus sp."                           
## [269] "Papilio rutulus"                          
## [270] "Paragus"                                  
## [271] "Paragus haemorrhous"                      
## [272] "Paragus longistylus"                      
## [273] "Parhelophilus laetus"                     
## [274] "Peponapis pruinosa"                       
## [275] "Perdita salicis tristis"                  
## [276] "Pholisora catullus"                       
## [277] "Phyciodes mylitta"                        
## [278] "Pieris rapae"                             
## [279] "Pipiza"                                   
## [280] "Platycheirus"                             
## [281] "Platycheirus quadratus"                   
## [282] "Platycheirus stegnus"                     
## [283] "Platycheirus trichopus"                   
## [284] "Plebejus acmon"                           
## [285] "Poanes melane"                            
## [286] "Polistes aurifer"                         
## [287] "Polistes dominula"                        
## [288] "Polistes dorsalis"                        
## [289] "Pontia protodice"                         
## [290] "Prionyx attratus"                         
## [291] "Prionyx parkeri"                          
## [292] "Prionyx thomae"                           
## [293] "Protosmia rubifloris"                     
## [294] "Pyrgus communis"                          
## [295] "Pyrgus scriptura"                         
## [296] "Scaeva affinis"                           
## [297] "Sceliphron caementarium"                  
## [298] "Sphaerophoria contigua"                   
## [299] "Sphaerophoria pyrrhina"                   
## [300] "Sphaerophoria sulphuripes"                
## [301] "Sphecodes"                                
## [302] "Sphecodes sp."                            
## [303] "Sphecodes sp. 1"                          
## [304] "Sphecodes sp. 1M"                         
## [305] "Sphecodes sp. AM"                         
## [306] "Sphecodes sp. B"                          
## [307] "Sphecodes sp. D"                          
## [308] "Sphecodes sp. GM"                         
## [309] "Sphex pensylvanicus"                      
## [310] "Stelis laticincta"                        
## [311] "Stelis montana"                           
## [312] "Stenodynerus blandus"                     
## [313] "Stenodynerus claremontensis"              
## [314] "Stenodynerus cochisensis"                 
## [315] "Strymon melinus"                          
## [316] "Svastra obliqua expurgata"                
## [317] "Syritta flaviventris"                     
## [318] "Syritta pipiens"                          
## [319] "Syrphus opinator"                         
## [320] "Syrphus torvus"                           
## [321] "Tachytes distinctus"                      
## [322] "Tetraloniella pomonae"                    
## [323] "Thecophora"                               
## [324] "Toxomerus marginatus"                     
## [325] "Toxomerus occidentalis"                   
## [326] "Trichopoda"                               
## [327] "Triepeolus concavus"                      
## [328] "Triepeolus heterurus"                     
## [329] "Triepeolus melanarius"                    
## [330] "Triepeolus sp. 1"                         
## [331] "Triepeolus sp. 1M"                        
## [332] "Triepeolus sp. 2M"                        
## [333] "Triepeolus sp. A"                         
## [334] "Triepeolus sp. CK-1"                      
## [335] "Triepeolus sp. D"                         
## [336] "Triepeolus sp. EM"                        
## [337] "Triepeolus sp. FM"                        
## [338] "Triepeolus sp. GM"                        
## [339] "Triepeolus sp. nr. lestes"                
## [340] "Triepeolus subnitens"                     
## [341] "Triepeolus timberlakei"                   
## [342] "Triepeolus utahensis"                     
## [343] "Tropidia quadrata"                        
## [344] "Vanessa cardui"                           
## [345] "Xeromelecta californica"                  
## [346] "Xylocopa"                                 
## [347] "Xylocopa sonorina"                        
## [348] "Xylocopa tabaniformis orpifex"
```

### Question 1: Practicing the data subsetting tools from dplyr

- 1a. Thinking back to the dplyr tools you learned last week, subset the data to only bees. The families of bees are "Halictidae", "Megachilidae", "Apidae", "Colletidae", "Andrenidae" and "Melittidae". In addition, drop all rows without anything in the 'Species' column, otherwise we could end up with specimens only identified to Genus.  

Keep the data object named spec (i.e., don't create a new name for the subsetted data.)  

HINT: %in% maybe useful, or remember how to string together Booleans in 'dplyr'.  


``` r
### The dimensions of the subsetted data should be 99097 by 40
# dim(spec)
```

- 1b. Now take a look at the site statuses, or the site "treatments",



These data include many more site treatments than we need to reproduce the publication because it includes all of the sites ever surveyed in this landscape. We don't really care about the restored sites (that is the year the hedgerow was planted so they are between a hedgerow and a control). We don't have many "natural" sites  (we couldn't find any). Forbs are hedgerows with additional forb plantings, also not what we need.

- 1c. Keep females caught by hand net at mature hedgerows and controls. Use one call to `filter()`. Look at the values in `SiteStatus`, `NetPan`, and `Sex` first so you know how each category was recorded.

Similar to before keep the name of the data the same. The publication also includes the maturing sites, but we are going to make our lives a little easier by keeping our analysis to two treatments. 


``` r
### The dimensions of the subsetted data should be 8810 by 40.
# dim(spec)
```

- 1d. Lastly, drop all the random columns we don't care about. All we want to keep are "UniqueID", "GenusSpecies", "Site", "SiteStatus" and "Year". 


``` r
### let's drop all the random columns we don't care about
```

### Demo: Joining data 

Next, we want to add in species traits. 


``` r
### load the traits table, this includes traits for all the bees
traits <- read.csv('data/bee.csv')
```

Imagine netting three bees and looking up their traits. We have a size for the bumble bee, but our tiny lookup table has no size for the sweat bee.


``` r
catch <- data.frame(bee = c("Bombus", "Bombus", "Halictus"))
sizes <- data.frame(bee = c("Bombus", "Osmia"), size_mm = c(4, 2))

inner_join(catch, sizes, by = "bee")
```

```
##      bee size_mm
## 1 Bombus       4
## 2 Bombus       4
```

``` r
left_join(catch, sizes, by = "bee")
```

```
##        bee size_mm
## 1   Bombus       4
## 2   Bombus       4
## 3 Halictus      NA
```

Which join keeps all three specimens? What does `NA` tell you about the sweat bee? A `right_join()` would keep every row of the size table, and a `full_join()` would keep every bee in either table. These sizes are made up for practice. In the study we’ll match on species and use intertegular distance (the distance between the wing bases) as a measure of body size.

### Question 2

- 2a. Keep `GenusSpecies`, `MeanITD`, and floral specialization (`d`) from the trait table. Join by `GenusSpecies` so every specimen stays in the data. Call the result `spec.traits`.



``` r
### your code here

### The dimensions should be 8810    7
# dim(spec.traits)
```

- 2b. How many specimens are missing body size data? 
HINT: the function 'is.na()' may be useful.
EXTRA HINT: Remember the TRUEs are counted as 1s in R.


``` r
### your code here
```

- 2c. What are the unique species names missing body size data. 

``` r
### your code here
```

- 2d. These were relatively rare species that didn't have enough individuals to accurately estimate body size. Since we cannot do much with them, go ahead and drop them. Keep the data named spec.traits. You can use the tools we have learned in dyplyr, or just clever indexing. 

HINT: There are several ways you can drop the rows without body size data, try to avoid hard coding by copy pasting the names above. What if you added new data and wanted to re-run the code? You might miss some species if you remove them "by hand". 
EXTRA HINT: Remember that ! reverses TRUEs and FALSEs (so TRUE because FALSE and vice versa).

EXTRA EXTRA HINT: If you decide to use indexing, remember that when we index a 2D object we need to specify the indexes of the rows and columns. 

``` r
### your code here

### The dimensions should be 8634 7
# dim(spec.traits)
```

### Lab Question 3

- 3a. Use `group_by()` and `summarize()` to calculate the average body size and specialization for each site, year, site status combination. Create a new object called `sys.traits`. Use `table(sys.traits$Year, sys.traits$SiteStatus)` to see which years include both habitats. Keep those years for the shuffle so each year contributes to both habitat means.


``` r
### your code here
```

- 3b. Visualize this data with a histograms for each trait.
HINT: 'geom_histogram()' is the function that makes histograms, and it only needs an x aesthetic. 

``` r
### body size
### your code here
```



``` r
### Specialization
### your code here
```
- 3c. What does one observation in each histogram represent? Identify a range of body sizes common among the site-year means.
-- ANSWER: 

### Demo: Do the bees at hedgerows and weedy field margins (controls) have the same distribution of traits? 

Under our classroom null, habitat labels are exchangeable among the sampled sites within a year. Each site-year keeps its measured trait means. We predict larger, more specialized bees at hedgerows and smaller, more generalized bees at controls. Decide which tail of the distribution corresponds to each prediction.

Some sites were sampled in several years. Shuffling each year separately treats those site-years as independent across years. Keep that assumption in mind when comparing your classroom result with the paper.

**Step 0**: Let's first try to do our randomization with 1 year of data then work out way up. 

``` r
## Let's pick 2013, it was a nice year.
year1 <- sys.traits %>%
  filter(Year == 2013)

head(year1)
```

**Step 1:**Shuffle the treatment column


``` r
## step 1) year1.sample shuffles a column

year1.shuffle <-  sample(year1$SiteStatus, 
                         nrow(year1), replace=FALSE)

year1.shuffle
```

**Step 2:** Add the shuffled column back on to the table

``` r
year1$ShuffleSiteStatus <-  year1.shuffle
head(year1)
```

**Step 3:** Take the mean of the simulated data.


``` r
shuffle.traits <- year1 %>%
  group_by(Year, ShuffleSiteStatus) %>%
  summarise(d=mean(d), 
            MeanITD = mean(MeanITD))
```

### Lab Question 4

- 4a. Combine Steps 1-3 into a function: Now that we have worked through all the steps with one year, write a function that takes yr and sys.traits. Don't forget to add a nice annotation in the first few line describing what the function does. Call your function 'randomizeTraits'


``` r
# randomizeTraits <- ...
```

- 4b.  Test out your function on a 2013. Run your function a few times. Do the mean values for the traits change? Why? 

``` r
### your code here
```
-- ANSWER: 

### Question 5
Now we want to use our function on each year of data and save our results. The perfect situation for a for loop! 

- 5a. We will want to loop over the different years in the data. Start by creating a vector of the unique year values, call it 'years'. It would be nice to sort that vector as well so that the years are in order. 


``` r
### your code here
# years <- ...
```

- 5b. We will do this together in class, but first try to think it through.

The next step was a bit tricky. Unlike before in class (lab 1),  where we saved the calculations from our function into a vector, we have a dataframe  I found that the easiest way to get the column names right was to start to the first year of data, then rbind() (row bind) that to the previous year. Call your randomized data random.traits

HINT: If you do as I suggested above, you will not want to include year one in your for loop. If you have a vector x, x[-1] will drop the first element of that vector.



``` r
# random.traits <- ...
```

- 5c. Take the mean body size and specialization for each site status across years of that simulated full dataset, call it mean.years


``` r
# mean.years <- ...
```

- 5d. Now combine all the steps above into a single function called repRandomComm that:
- shuffles year 1 using the randomizeTraits function
- loops over the remaining years, row binding the data to prior year each time 
- takes the mean of the traits across years, and returns that value. 

It should have two arguments years and sys.traits

NOTE: It isn't A+ to have argument names be the same as objects in your Global Environment (can you think of why?), but sometimes argument names can just too silly if you keep trying to tweak them. Let's just be kinda A- with our naming to avoid confusion. 


``` r
### your code here
```

Try out your function! 


``` r
### your code here
```

- 5e. Last step! Run your randomization 100 times using a for loop. Similar to our above for loop, it was helpful to run the randomization once to get the format of the dataframe correct, then just rbind the rest of the iterations onto that.


``` r
### The dimensions should be 200 3 (two rows are created each iteration)
# dim(randomized.comms)
```

###  Demo: Interpreting the results
To determine whether our randomized communities have similar trait values as our observed communities, we will calculate an empirical p-value. 

For each habitat, compare its observed mean with one simulated mean per shuffle. Give years equal weight in both calculations, just as you did in Question 5c.


``` r
obs.means.yr <- sys.traits %>%
  group_by(Year, SiteStatus) %>%
  summarise(d=mean(d), 
            MeanITD = mean(MeanITD))

obs.means <- obs.means.yr %>%
  group_by(SiteStatus) %>%
  summarise(d=mean(d), 
            MeanITD = mean(MeanITD))


obs.means 
```

To visualize our observed data in relation to our randomized data, we will plot a histogram of our simulated data and add a vertical line for our observed data. 


``` r
ggplot(randomized.comms, aes(x=MeanITD, fill=ShuffleSiteStatus)) +
  geom_histogram() +
    geom_vline(data = obs.means,
    mapping =aes(xintercept = MeanITD, linetype = SiteStatus))
```
For controls, count shuffles with a mean body size as small as the observed control mean. For hedgerows, count shuffles with a mean at least as large as the observed hedgerow mean. Include the observed arrangement once in each calculation [@PhipsonSmyth2010].


``` r
control_null <- randomized.comms$MeanITD[randomized.comms$ShuffleSiteStatus == "control"]
control_obs <- obs.means$MeanITD[obs.means$SiteStatus == "control"]
(1 + sum(control_null <= control_obs)) / (1 + length(control_null))

mature_null <- randomized.comms$MeanITD[randomized.comms$ShuffleSiteStatus == "mature"]
mature_obs <- obs.means$MeanITD[obs.means$SiteStatus == "mature"]
(1 + sum(mature_null >= mature_obs)) / (1 + length(mature_null))
```

Report the two p-values you obtained. Use your histogram to explain which body sizes were unusual under the shuffle.

###  Question 6

Follow the same steps for the specialization (d)
- 6a. Make a histogram with the randomized and observed values.

``` r
### your code here
```

- 6b.  What is the probability that bees at controls are as generalized (so small values of d) as what we observed, given the null hypothesis is true?

``` r
### your code here
```

- 6c. How strong is the evidence for lower specialization at controls?
-- ANSWER: 

- 6d.  What is the probability that bees at mature hedgerows are as specialized (so large values of d) as what we observed, given the null hypothesis is true?

- 6e. How strong is the evidence for higher specialization at mature hedgerows?

-- ANSWER: 

With these analyses we have approximated the analysis of Ponisio et al. 2016. Congratulations :) 
