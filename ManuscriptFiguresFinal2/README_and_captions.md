# Manuscript figures

The five final PNGs are in `outputs/`:

- `Figure2.png`: empirical retention, support frequencies, support classes and mean gaps.
- `Figure3.png`: conceptual filtering, empirical skewness, singleton and gap null comparisons.
- `Figure4.png`: consumer degree example, partner loss and species remaining connected.
- `FigureS1.png`: conceptual role–support scenarios and species-level relationships, fitted separately by guild.
- `FigureS2.png`: percentages of datasets assigned to each degree family at 0%, 40% and 80% removal.

Run `julia --project=PATH_TO_RALSA build_figures.jl` to redraw all five. Append `figure2`, `figure3`, `figure4`, `figures1` or `figures2` to redraw only the named figure. `prepare` rebuilds the numerical cache from confirmed records and the existing exact known-link sampler; ordinary rendering reuses it. No distribution models are fitted by this script. `data/` holds necessary numerical inputs, definitions and provenance. Only PNG artwork is exported.

## Figure 2

Spatial support and retention of empirical interactions. (A) Expected retention under uniform fixed-count site removal. Thin lines represent datasets; thick lines show equal-dataset means. Shading marks the regional–local retention gap. Exact integer-removal curves are interpolated only for displaying the mean. (B) Frequencies of positive link support K. (C) Fractions of links in five support classes, with sampled site counts N. (D) Mean gaps in percentage points, averaged over integer removal levels m/N ≤ 0.8, including zero. Dataset order in B–D follows increasing gap. Species retention uses confirmed occupancy records with their existing observation limitations.

## Figure 3

Spatial filtering and local support. (A) Smooth, schematic silhouettes illustrate increasing and non-monotonic skewness across occupancy, co-occurrence and interaction support. They are cartoons, not empirical or fitted distributions; axes indicate frequency and number of sites without numerical scales. Scenario headings sit above each row; column headings identify species occupancy, co-occurrence and interaction support. (B) Observed skewness of unweighted species occupancy, all positive co-occurrences (including pairs never observed interacting), and positive interaction support. Grey lines identify trajectories across stages; green, blue and orange points identify the stages. Skewness is the third central moment divided by the cubed standard deviation. These are summaries of different populations, not matched individual observations.

(C) Singleton percentages and (D) mean retention gaps, comparing empirical observations with the known-link allocation null. The null fixes observed regional pair identities, their co-occurrence opportunities and total support, with every known link represented at least once. Thus its conditioning differs from the all-pair co-occurrences in B. Orange points are empirical values; blue points and segments are null means and central 95% allocation intervals from 5,000 exact conditional allocations. These are neither confidence intervals nor variation among removal sequences. Gap averaging follows Figure 2. The saved null was generated with the existing exact sampler; rendering does not rerun it.

## Figure 4

Changes in network structure and species persistence under site removal. (A) Consumer degree distributions in Garraf PP2 at 0%, 40% and 80% removal. Each curve is the mean of 100 retained-network complementary cumulative distributions, using connected consumers only. Degree is unscaled; P(degree ≥ x) is logarithmic. Lines connect the occupied degree steps. (B) Mean partners lost per original species and (C) percentage of original species still connected. Thin lines show datasets; thick lines and points show equal-dataset means after equal averaging of guilds within datasets. These two panels retain both guilds, unlike the consumer example in A. Groups are defined from initial degree: within dataset and guild, distinct degrees are split at their lower midpoint. This is not a median split of species counts. Saved definitions are in data/group_definitions.csv. Removal follows the saved 100 permutations with nearest-integer site counts. Similarity of curve shapes is not assumed to imply invariant structure.

## Figure S1

Regional generalism and spatial support. (A) Three hypothetical relationships between regional degree and mean support per partner. (B) Each point represents a species, with its number of initial regional partners and arithmetic mean K across those partners. Consumers are purple circles and resources green squares. Ordinary least-squares lines with intercepts are fitted separately by guild within each dataset and use the corresponding point colour. Lines span only the observed degree range of their guild. Legend symbols can be replaced by guild icons during layout. Axes have dataset-specific ranges.

## Figure S2

Distribution-family selection for consumer degree across ten datasets. Stacked bars show the percentage of datasets assigned to power law, truncated power law, log-normal or exponential at 0%, 40% and 80% removal. Values reproduce the existing degree-model-selection summary. At baseline the selected family has the highest AIC weight; after removal it has the highest arithmetic mean AIC weight across 100 removal replicates. Each dataset has equal weight. Family labels indicate relative model support, not definitive regime shifts; this compact summary does not display selection uncertainty.

## Sources and checks

| Panels | Source |
|---|---|
| 2A–D | Cached curves, gaps and support, reconstructed from outputs/support_prediction_zero/confirmed records |
| 3A; S1A | Illustrations defined in build_figures.jl |
| 3B | outputs/statistical description of local support/support_skewness/stage_changes_unweighted_CO.csv; checked against confirmed occupancy and pair records when drawn |
| 3C–D | data/known_null.csv, existing exact known-link allocation |
| 4A | data/degree_curves.csv, confirmed interactions and 100 saved removal orders |
| 4B–C | data/groups.csv and group_definitions.csv, same records and removal orders |
| S1B | outputs/support_prediction_zero/confirmed/pairs.csv, positive links |
| S2 | DoesDegreeDistributionChange/degree_model_selection/outputs/summary_proportions.csv |

Preparation input hashes are retained in data/input_versions.csv. Current plotted-input hashes are in data/plot_provenance.csv. The exact sampler's finite-enumeration check is retained in data/sampler_check.csv. Existing limitations remain: interaction-derived presences, incomplete detection, unequal sampling and shared collections. No unobserved interactions are estimated. Other repository analyses are untouched.

