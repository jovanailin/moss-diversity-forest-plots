# Ecological parameters and moss diversity in forest plots

Which ecological parameters of a forest plot go with the diversity of its moss flora
(species richness and the Shannon index) and with the composition of the moss community?
We answer this with data from 35 plots on Fruška Gora, a mountain in northern Serbia,
collected by Miloš Ilić for his doctoral thesis ([Ilić, 2019](#references)).

- Blog post: [Moss diversity on Fruška Gora: statistical analysis in R](https://jovanailin.github.io/posts/research/01-moss-diversity/)
- Full report: [`analysis.html`](analysis.html) (download it and open it in a browser; GitHub
  does not render HTML files), source [`analysis.Rmd`](analysis.Rmd)

## Main findings

- Type 1 plots (beech-dominated forest) hold 13.4 species on average (Shannon index 2.18),
  type 2 plots (conifer plantation) 3.3 (Shannon index 0.89).
- Soil moisture is the strongest predictor of the Shannon index (R squared 0.77 on its own).
  The six-predictor GLM explains 86.6% of the variance.
- The nine environmental variables account for 62.7% of the total inertia in the CCA, and
  forest type explains 41.4% of the variation in composition (PERMANOVA).
- Label propagation on the species co-occurrence network most often finds 9 communities
  (119 of 200 runs), as in the thesis.

## Run it

From the project folder (or `ecological_parameters_analysis.Rproj` in RStudio):

```r
renv::restore()   # recorded versions (R 4.5.2), or install the packages listed in DESCRIPTION
rmarkdown::render("analysis.Rmd")
```

## Layout

```
analysis.Rmd, analysis.html   report source and rendered report
R/                            functions used by the report
data/                         data files (see below)
data-raw/translate_data.R     header translation and verification script
figures/, output/tables/      figures and csv tables written by the report
DESCRIPTION, renv.lock        required packages and exact versions
```

## Data

35 plots in seven localities, five per locality, with nine environmental variables and the
abundances of 55 species per plot (mostly mosses, a few liverworts). Forest type 1
(beech-dominated deciduous forest): Strazilovo (ST), Papratski Do (PD), Dumbovo (D), Lazin
Vir (LV). Forest type 2 (conifer plantation): Vrdnik (V), Jazak (J), Kanov Breg (KB). The
codes start the plot IDs, for example `ST1`.

| File in `data/` | Original name | Rows x columns | Content |
|---|---|---|---|
| `environment.xlsx` | `Env.xlsx` | 35 x 10 | Plot ID and nine environmental variables |
| `environment_without_forest_type.xlsx` | `Env2.xlsx` | 35 x 9 | Same, without forest type |
| `environment_by_locality.xlsx` | `EnvN.xlsx` | 35 x 10 | Same, with the locality code in place of the plot ID |
| `environment_with_shannon.xlsx` | `EnvV.xlsx` | 35 x 11 | Same, plus a Shannon index column. The analysis reads this file |
| `species_abundance.xlsx` | `Spec.xlsx` | 35 x 55 | Species abundances, plots in rows in the same order |
| `species_abundance_working_copy.xlsx` | `Spec_1.xlsx` | 35 x 55, plus a second sheet | Copy of the species table and a working sheet |
| `network_nodes.xlsx` | `nodes.xlsx` | 54 x 2 | Network nodes (species) with their mean cover |
| `network_edges.xlsx` | `edges.xlsx` | 196 x 3 | Weighted edges, each listed in both directions |
| `network_species.csv` | new file | | Species name, liverwort flag and thesis community of each node (Table 24 of the thesis) |

The four environment files hold the same numbers, and so do the two species files; the
report checks this on every run.

[`data-raw/translate_data.R`](data-raw/translate_data.R) translated the column headers to
English. It rewrites the header row only and compares every other cell with the original
files in commit `5a21ec5`, so no value, row or column changed. It does not need to be run
again.

| Column | Original header | Meaning | Unit |
|---|---|---|---|
| `plot_id` | blank in `Env.xlsx`, `A` in `Env2.xlsx` and `EnvV.xlsx` | Locality code plus plot number | text |
| `locality_code` | `site` | Locality code (`environment_by_locality.xlsx` only) | text |
| `soil_ph` | `pH` | pH of the top soil layer | pH units |
| `soil_moisture` | `sm` | Moisture of the top 10 cm of soil | % (mass of water in fresh soil) |
| `soil_temperature` | `st` | Temperature of the top 10 cm of soil | °C |
| `herb_cover` | `hc` | Cover of herbaceous vascular plants | % cover |
| `litter_cover` | `lc` | Litter cover | % cover |
| `stream_distance` | `sd` | Distance from the plot centre to the nearest stream | m; 0 where there is no stream |
| `tree_count` | `tn` | Number of woody plants | count |
| `shrub_count` | `bn` | Number of shrubs | count |
| `forest_type` | `ft` | Forest type | 1 = beech-dominated deciduous forest, 2 = conifer plantation |
| `shannon_index` | `Shannon` | Shannon index supplied with the data | natural-log units |
| 55 species columns, e.g. `Atr_und` | unchanged | Abundance of the species; headers are abbreviated Latin names (`Eur _pul` has a stray space, removed when loading) | integer, 0 to 32; percentage cover according to the thesis |
| `node_id` | `oznaka` (Serbian for "label") | Species code, `S1` to `S54`; names in `network_species.csv` | text |
| `abundance` | `Abudance` | Mean cover of the species in the microplots where it occurs with other species | % cover |
| `from`, `to`, `weight` | unchanged | The two species of an edge and the number of 50 x 50 cm microplots in which they occur together | text, count |

The sheets carry no units; meanings and units come from the thesis (Ilić, 2019, sections
4.2.4.1 and 4.2.5). In the thesis the stream distance is missing where the forest has no
stream (Vrdnik and Papratski Do). The sheets have 0 there, and also in all plots of Jazak
and Kanov Breg and one plot in Lazin Vir. The thesis does not describe the forests of Jazak
and Kanov Breg. The network was built from microplot records that are not in this
repository.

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

Milica Stojaković, Marko Vukmirović, Stojan Gavrić and Jovana Ilin, a team of mathematics
students working on the doctoral research of Miloš Ilić.
