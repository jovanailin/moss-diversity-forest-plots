# Ecological parameters and moss diversity in forest plots

This repository holds a statistical analysis of moss communities in forest plots on
Fruška Gora, a mountain in northern Serbia. We did it as a team of mathematics students,
working directly on the doctoral research of Miloš Ilić at the Department of Biology and
Ecology, Faculty of Sciences, University of Novi Sad, who collected the data
([Ilić, 2019](#references)). A study of ground-floor bryophytes at seven forest sites on
Fruška Gora was later published by [Ilić et al. (2023)](#references).

The full report is in [`analysis.html`](analysis.html) (download it and open it in a
browser; GitHub does not render HTML files). Its source is [`analysis.Rmd`](analysis.Rmd).

## Research question

Which ecological parameters of a forest plot are associated with

1. the diversity of its moss flora (species richness and the Shannon index), and
2. the composition of the moss community?

## Data

There are 35 sampling plots in seven localities, five plots per locality. For every plot
we have nine environmental variables and the abundances of 55 species. The species are
mostly mosses with a few liverworts, so "moss" here stands for bryophytes in general.
Four localities belong to forest type 1 (beech-dominated deciduous forest) and three to
forest type 2 (conifer plantation). A separate pair of sheets describes a species
co-occurrence network with 54 nodes.

| Locality | Code in plot IDs | Forest type | Plots |
|---|---|---|---|
| Strazilovo | ST | 1 | 5 |
| Papratski Do | PD | 1 | 5 |
| Dumbovo | D | 1 | 5 |
| Lazin Vir | LV | 1 | 5 |
| Vrdnik | V | 2 | 5 |
| Jazak | J | 2 | 5 |
| Kanov Breg | KB | 2 | 5 |

### Files

| File in `data/` | Original file name | Rows x columns | Content |
|---|---|---|---|
| `environment.xlsx` | `Env.xlsx` | 35 x 10 | Plot ID and nine environmental variables |
| `environment_without_forest_type.xlsx` | `Env2.xlsx` | 35 x 9 | Same table without forest type |
| `environment_by_locality.xlsx` | `EnvN.xlsx` | 35 x 10 | Same table with the locality code in place of the plot ID |
| `environment_with_shannon.xlsx` | `EnvV.xlsx` | 35 x 11 | Same table plus a Shannon index column. This is the file the analysis reads |
| `species_abundance.xlsx` | `Spec.xlsx` | 35 x 55 | Species abundances, plots in rows (same order as the environmental table), species in columns |
| `species_abundance_working_copy.xlsx` | `Spec_1.xlsx` | 35 x 55, plus a second sheet | Copy of the species table; the second sheet is a working sheet with the first five plots and their column totals |
| `network_nodes.xlsx` | `nodes.xlsx` | 54 x 2 | Network nodes (species) with their mean cover |
| `network_edges.xlsx` | `edges.xlsx` | 196 x 3 | Weighted edges; each connection is listed in both directions |

The four environment files contain the same numbers, and so do the two species files.
The report checks this every time it runs.

### Data dictionary

Column headers were translated to English by
[`data-raw/translate_data.R`](data-raw/translate_data.R). The script rewrites the header
row only and then compares every other cell with the original files in commit `5a21ec5`.
No value, row or column was changed. The original files stay available in the git history.

| File | Column | Original header | Meaning | Unit |
|---|---|---|---|---|
| environment files | `plot_id` | blank in `Env.xlsx`, `A` in `Env2.xlsx` and `EnvV.xlsx` | Locality code plus plot number, for example `ST1` | text |
| `environment_by_locality.xlsx` | `locality_code` | `site` | Locality code, for example `ST` | text |
| environment files | `soil_ph` | `pH` | pH of the top soil layer | pH units |
| environment files | `soil_moisture` | `sm` | Moisture of the top 10 cm of soil | % (mass of water in fresh soil) |
| environment files | `soil_temperature` | `st` | Temperature of the top 10 cm of soil | °C |
| environment files | `herb_cover` | `hc` | Cover of herbaceous vascular plants | % cover |
| environment files | `litter_cover` | `lc` | Litter cover | % cover |
| environment files | `stream_distance` | `sd` | Distance from the plot centre to the nearest stream | m; 0 where there is no stream (see below) |
| environment files | `tree_count` | `tn` | Number of woody plants | count |
| environment files | `shrub_count` | `bn` | Number of shrubs | count |
| environment files | `forest_type` | `ft` | Forest type | 1 = beech-dominated deciduous forest, 2 = conifer plantation |
| `environment_with_shannon.xlsx` | `shannon_index` | `Shannon` | Shannon diversity index supplied with the data | natural-log units |
| species files | 55 species columns, for example `Atr_und` | unchanged | Abundance of the species in the plot. Headers are abbreviated Latin names and were not edited (one has a stray space, `Eur _pul`, which the code removes when loading) | integer, 0 to 32; percentage cover according to the thesis |
| `network_nodes.xlsx` | `node_id` | `oznaka` (Serbian for "label") | Species code, `S1` to `S54`; names in `network_species.csv` | text |
| `network_nodes.xlsx` | `abundance` | `Abudance` | Mean cover of the species in the microplots where it occurs with other species | % cover |
| `network_edges.xlsx` | `from`, `to` | unchanged | The two species of an edge | text |
| `network_edges.xlsx` | `weight` | unchanged | Number of 50 x 50 cm microplots in which the two species occur together | count |
| `network_species.csv` | `node_id`, `species`, `liverwort`, `thesis_community` | new file | Species name for each network node, whether it is a liverwort, and its community in the thesis, from Table 24 of the thesis | text |

The sheets carry no units. Meanings and units in this table come from the thesis, which
describes how each variable was measured (Ilić, 2019, sections 4.2.4.1 and 4.2.5). In the
thesis, the distance from a stream is a missing value where the forest has no stream
(Vrdnik and Papratski Do). In these sheets those plots have 0, and so do all plots in
Jazak and Kanov Breg and one plot in Lazin Vir. The thesis describes the forests of five
of the seven localities: Strazilovo, Papratski Do and Lazin Vir are mixed deciduous forest
dominated by beech, Dumbovo is pure beech forest and Vrdnik is a plantation of Austrian
pine (*Pinus nigra*). Jazak and Kanov Breg are not described there.

## Methods

- **Descriptive statistics** per variable and per locality, and a correlation matrix of
  the predictors.
- **Diversity measures** per plot: species richness and the Shannon index,
  `H = -sum(p_i * ln(p_i))`, computed from the species table.
- **Generalised linear models.** Gaussian GLMs (identity link) for the Shannon index,
  first one predictor at a time with Holm correction, then six predictors together. A
  Poisson GLM (log link) for species richness. A linear mixed model with a random
  intercept for locality, because plots are nested in localities.
- **Canonical correspondence analysis (CCA)** of the species table constrained by the
  environmental variables, with permutation tests for the model, the axes and the
  terms, adjusted R squared and variance inflation factors.
- **NMDS and PERMANOVA** on Bray-Curtis dissimilarities as an unconstrained check of the
  CCA pattern, with a test of multivariate dispersion.
- **Community detection** on the species co-occurrence network: label propagation over
  200 seeds and greedy modularity optimisation, compared with the communities in the
  thesis.

Predictors are standardised, so model coefficients are changes per one standard
deviation. Seeds are fixed (42) and permutation tests use 999 permutations.

## Main results

All numbers below are from the rendered report.

**Diversity.** Type 1 plots hold 13.4 species on average (Shannon index 2.18), type 2
plots 3.3 species (Shannon index 0.89).

**Single-predictor models.** Seven of the nine predictors are related to the Shannon
index after Holm correction. Soil moisture is the strongest: +0.66 per SD (95% CI 0.54
to 0.79), R squared 0.77. Herb cover is unrelated (R squared 0.00, p = 0.985).

**Collinearity.** Soil moisture, litter cover, tree count and forest type are one block
(moisture and litter cover r = -0.91, litter cover and forest type r = 0.92). In a model
with all nine predictors the variance inflation factors reach 14.6. We kept soil
moisture as the representative of the block and dropped the other three, which leaves
six predictors with VIF below 5.

**Six-predictor models for the Shannon index** (change per 1 SD, 95% CI):

| Predictor | Gaussian GLM | Mixed model, locality intercept |
|---|---|---|
| Soil moisture | 0.51 (0.28 to 0.74) | 0.56 (0.35 to 0.77) |
| Number of shrubs | 0.24 (0.09 to 0.39) | 0.19 (0.08 to 0.33) |
| Distance from stream | 0.13 (0.01 to 0.25) | 0.14 (0.03 to 0.25) |
| Soil pH | -0.02 (-0.22 to 0.17) | -0.05 (-0.25 to 0.14) |
| Soil temperature | 0.03 (-0.08 to 0.14) | -0.02 (-0.11 to 0.10) |
| Herb cover | -0.07 (-0.18 to 0.04) | -0.09 (-0.19 to 0.01) |

The GLM explains 86.6% of the variance. Soil pH looks important on its own (+0.42 per
SD) but has no effect once moisture is in the model.

**Species richness.** In the Poisson GLM one SD more soil moisture multiplies expected
richness by 1.64 (95% CI 1.28 to 2.09); shrubs 1.25 (1.07 to 1.47); stream distance 1.18
(1.05 to 1.32). The dispersion statistic is 0.47, so there is no overdispersion.

**CCA.** The nine environmental variables account for 62.7% of the total inertia (3.857),
45.8% after adjustment. The permutation test supports the model (pseudo-F = 4.68,
p = 0.001) and the first five axes. Axis 1 (23.6% of total inertia) is the contrast
between the two forest types; axis 2 (11.9%) separates type 1 plots by distance from a
stream, moisture and pH. With six variables the constrained share is 48.6% (adjusted
34.8%). Stream distance and soil moisture have the clearest marginal effects, and they
are the only two that stay significant when plots are permuted only within their locality
(p = 0.001 and p = 0.026).

**NMDS and PERMANOVA.** The NMDS (stress 0.101) shows the same split without using the
environmental data. Forest type explains 41.4% of the variation in composition at plot
level (p = 0.001). With localities as the unit (n = 7) the result is the most extreme of
the 35 possible assignments (p = 0.029, the smallest value this test can give).
Dispersion differs between the types (0.50 against 0.30, p = 0.001): type 2 plots are
both different and more uniform.

**Network.** The network has 54 nodes and 98 distinct edges in three components (50, 2
and 2 nodes). Label propagation gives 6 to 10 communities depending on the seed, most
often 9 (119 of 200 runs), as in the thesis. The two isolated pairs are *Abietinella
abietina* with *Plagiothecium curvifolium* and *Rhytidiadelphus triquetrus* with
*Dicranum scoparium*, the two communities the thesis found only in conifer forest.
Greedy modularity optimisation gives 9 communities with
modularity 0.50.

![CCA of the nine-variable model: plots, environmental variables and species](figures/cca_biplot.png)

![Model coefficients for the Shannon index](figures/shannon_model_coefficients.png)

## How to reproduce

1. Clone the repository and open `ecological_parameters_analysis.Rproj` in RStudio, or
   start R in the project folder.
2. Install the packages. Either restore the recorded versions with
   `renv::restore()` (R 4.5.2), or install the packages listed in `DESCRIPTION` with
   `install.packages()`.
3. Render the report:

   ```r
   rmarkdown::render("analysis.Rmd")
   ```

This writes `analysis.html`, the figures in `figures/` and the result tables in
`output/tables/`. Rendering takes under a minute.

`data-raw/translate_data.R` does not need to be run again. It is kept to document how
the column headers were translated, and it can be run to repeat the verification against
the original files.

## Repository layout

```
analysis.Rmd                  report source
analysis.html                 rendered report
R/
  plot_theme.R                colours, ggplot theme, titles, figure saving
  figures.R                   all figure functions
  load_data.R                 data loading, variable and locality mappings, consistency check
  descriptive.R               summary statistics and diversity indices
  glm.R                       GLMs, mixed model, VIF, dispersion, residual tests
  ordination.R                CCA, permutation tests, NMDS, PERMANOVA
  network.R                   network construction and community detection
data/                         xlsx files and network_species.csv (see the tables above)
data-raw/translate_data.R     header translation and verification script
figures/                      figures written by the report (300 dpi)
output/tables/                result tables written by the report (csv)
DESCRIPTION                   list of required packages
renv.lock                     exact package versions
```

### Figures

| File | What it shows |
|---|---|
| `environment_by_locality.png` | The eight numeric environmental variables by locality: the five plots and the locality median |
| `diversity_by_locality.png` | Species richness and Shannon index by locality: the five plots and the locality median |
| `predictor_correlations.png` | Lower triangle of the correlation matrix of the nine predictors, with the correlated block outlined |
| `shannon_vs_predictors.png` | Shannon index against each predictor with a single-predictor GLM fit, R squared and Holm-adjusted p-value |
| `shannon_model_coefficients.png` | Effects per SD with 95% CI: single-predictor, six-predictor GLM and mixed model |
| `shannon_model_diagnostics.png` | Residuals against fitted values and normal Q-Q plot |
| `cca_axes.png` | Share of total inertia per constrained axis, with permutation support |
| `cca_biplot.png` | CCA in three panels with the same axes: plots, environmental variables, species |
| `nmds.png` | NMDS in two panels with the same axes: plots, fitted environmental variables |
| `label_propagation_stability.png` | Number of communities found by label propagation over 200 seeds |
| `network_communities.png` | The network coloured by community |

In every figure the localities are in the same order (type 1 first, then type 2, each
sorted by median Shannon index), blue is forest type 1 and orange is forest type 2.

## Limitations

- There are 35 plots and nine correlated predictors. Models with all nine are
  overparameterised, so the report relies on six-predictor models and adjusted measures.
- Plots are nested in seven localities and forest type is a property of the locality.
  For effects that vary between localities the real sample size is close to 7, and
  plot-level p-values are too small.
- Forest type, soil moisture, litter cover and tree count are confounded. The data are
  observational, so the associations are not evidence of cause.
- Distance from a stream is 0 in 21 plots, including all plots of four localities. For
  Vrdnik and Papratski Do the thesis says the forest has no stream, so there 0 means "no
  stream". The variable mixes presence and distance, and its positive effect should not
  be read literally.
- Units, the meaning of forest type and the network definition come from the thesis, not
  from the data files.
- The residuals of the Gaussian model have a heavy lower tail (Shapiro-Wilk p = 0.009),
  so its confidence intervals are approximate.
- Eight of the 55 species occur in a single plot, which makes their positions in the CCA
  unstable.
- The Shannon column supplied with the data is slightly higher than the recomputed one
  in every plot (by 0.02 to 0.21). I could not find out why.
- The network is built from microplot records that are not in this repository, so it
  cannot be rebuilt or checked from the plot-level data.

## References

Ilić, M. (2019). *Diverzitet, distribucija, diferencijacija mikrostaništa i struktura
zajednica mahovina Fruške gore* [Diversity, distribution, microhabitat differentiation
and community structure of the mosses of Fruška Gora]. Doctoral dissertation, Department
of Biology and Ecology, Faculty of Sciences, University of Novi Sad.
[PDF](https://nardus.mpn.gov.rs/bitstream/handle/123456789/11197/Disertacija.pdf)

Ilić, M., Igić, R., Ćuk, M., Veljić, M., Radulović, S., Orlović, S., & Vukov, D. (2023).
Environmental drivers of ground-floor bryophytes diversity in temperate forests.
*Oecologia*, 202(2), 275–285. https://doi.org/10.1007/s00442-023-05391-0

## Authors

The analysis was done by a team of mathematics students, as part of the doctoral
research of Miloš Ilić.

- Milica Stojaković
- Marko Vukmirović
- Stojan Gavrić
- Jovana Ilin
