# Data dictionary
The authoritative numerical outputs are the UTF-8 CSVs in tables/, audit/, national_benchmark/, review/ and regional_profiles/.
The Excel workbook is an editable convenience copy; CSV values retain full printed precision.

## Common identifiers and units
- code: official UBOS RCode for sub-regions; UGA for the national aggregate. Code values are identifiers, not measurements.
- subregion, region: official census sub-region and broad region (Uganda/National are national totals).
- scenario: 0 = HILDA+ historical reconstruction; 1–5 = SSP1–SSP5; primary Woodman forcing 2.6, 4.5, 7.0, 6.0, 8.5 W/m². Zhang scenario 4 uses 3.4 W/m². Scenario values are not probability weights.
- start, end, year, start_year, end_year, reference_year: calendar years. A start-to-end period includes annual transitions with starting year ≥ start and ending year ≤ end. For example, 2020–2050 has thirty annual transition intervals.
- class_code/from_code/to_code and corresponding labels: 11 urban, 22 cropland, 33 pasture/rangeland, 441 managed forest, 442 unmanaged forest, 55 unmanaged grass/shrubland, 66 sparse/no vegetation; 77 water (excluded from terrestrial analyses). Zhang codes are 1 cropland, 2 forest, 3 grassland, 4 urban, 5 barren and 6 water.
- area, gain, loss, transition, footprint and stock fields suffixed _ha: hectares. _km2: square kilometres. _pct: percent of the explicitly named denominator. _pct_land_per_year: percent of fixed terrestrial area per year. net_pct_fixed_land is a percentage-point change as a share of the fixed land domain. Counts are scenario counts, not independent samples.
- Numeric zero is a mapped, recorded or calculated zero for the named quantity; it is not proof of a field-observed zero. Empty ratios arise when the denominator is zero; missing annual off-diagonal rows represent exactly zero event area. Overlap index is undefined for an empty union.
- Event area sums annual class transitions; a cell may contribute repeatedly. Unique physical footprints count locations once across a period. Endpoint area describes only start/end classes.
- No values in the census tables are projections, and no WEFH outcome is estimated directly.

## Primary files
| CSV | Description |
|---|---|
| annual_class_area | All 17 sub-region and national annual class stocks, relative to fixed 2020 terrestrial area. |
| annual_off_diagonal_transitions | All nonzero annual from–to transition event areas; missing combinations are zero. |
| cumulative_transition_matrices | Explicit off-diagonal annual event sums per class pair for each reporting period, including zeros. |
| endpoint_transition_matrices | Beginning-to-ending transition areas including diagonal stable classes; not cumulative annual flows. |
| gross_net_class_summary | Gain, loss, net, gross and offsetting event area by class; net = gain − loss and gross = gain + loss. |
| concealed_forest_conversion | Cropland and forest period stocks, gross flows, source-class transitions, annualized values, unique footprints and the diagnostic H = max(0, F − max(0, net crop)), where F is cumulative forest-to-crop event area. Recalculate H at each geographic scale; national H is not a sum of regional H. |
| scenario_persistence | Conditional count of scenarios with positive conversion, descriptive magnitude/rate thresholds and minimum/median/maximum values. Thresholds: 0.01% land per year and 100 ha; alternatives 0.005% and 50 ha, 0.025% and 200 ha. |
| wetland_reference_overlap | Joint fractional overlap with GLWD dominant and aquatic-majority source-cell footprints; reference footprint is not actual wetland area and overlap is not future wetland loss. |
| energy_health_context | Observed 2024 traditional solid-fuel stove and three-stone/open-fire shares juxtaposed with future conditional forest conversion rates. |
| UBOS_2024_cooking_stove_context | Percentages from official NPHC 2024 Table 11.12; combined two stove types. |
| subregional_area_QA | Source polygon area, fractional full-grid area, fixed terrestrial area and 20×20 sub-cell sensitivity. |
| Zhang_urban_supplement | Separate model's new urban and cropland-to-urban endpoint footprint areas, by scenario, period and GLWD reference. Zhang history_2020 is simulated reference. |

## Audit outputs
- global_f_transition_sensitivity.csv: unchanged primary country-f versus alternative global-f LandScaleR parameter, all five pathways, all sub-regions and national totals, at 2030, 2050, 2100.
- global_f_footprint_overlap.csv: separate configuration event footprints, their unique intersection and union; Jaccard = intersection/union, unitless. Empty if zero union.
- paired_model_common_support.csv: class areas and relative changes from each model's own baseline on common terrestrial support. Broad classes are not semantically interchangeable.
- Zhang_native_grid_urban_sensitivity.csv: native-grid versus common-grid estimates (ha) and relative difference (%).
- exact_weight_metric_sensitivity.csv, boundary_sensitivity.csv: independent exact polygon intersection versus original sub-cell allocation.
- temporal_concentration.csv: timing and fraction of major allocation events.
- official_reference_benchmark.csv: official 2010, 2015, 2019 and 2021 stocks from the later abstract (km² multiplied by 100); different class definitions, not an accuracy assessment.
- JSON records include source hashes, calculation checks, map pixels, QGIS layout/layer validity and publication artwork QA.

## Attribution
Source: Uganda Bureau of Statistics (NPHC 2024 census, Tables 11.11, 11.12 and 11.14 and boundary dashboard); own processing. Land-use source: Woodman et al. (2025), Zenodo 15017066, and Zhang et al. (2023), Figshare 23542860 version 1. Wetland-reference source: Lehner et al. (2025), GLWD v2. See SOURCE_REGISTER.csv, SOURCE_RIGHTS.csv, and original data citation links.

## Official national land accounts benchmark (v1.1)
- national_benchmark/official_account_stocks.csv: official national and four broad-regional 2010 and 2015 aggregate land-account stocks in hectares; all 13 official classes; exact printed/PDF page and source URL.
- national_benchmark/official_bilateral_exchange.csv: ten official signed net paired conversions from forest classes into farmland classes (Table 2.6). Negative denotes reverse net exchange; not gross flows.
- national_benchmark/national_regional_benchmark.csv: absolute and relative net changes for broad forest and farmland/cropland classes in the official and model sources, compared with each source baseline. Directional agreement is a Boolean, not a local accuracy score.
- national_benchmark/matched_endpoint_exchange.csv: national net forest-to-farmland exchange over matched 2010–2015 endpoints. The official data provide net bilateral exchange; the reconstructed gross opposing endpoint flows are explicitly separate, not accumulated annual events.
- national_benchmark/benchmark_QA.json: check metadata, optional report SHA256 (null when the source report is absent), matched direction and limitations.

## New verification files

- review/annual_diagnostics.csv records every destination year including zeros. Fields forest_crop, crop_loss, crop_gain, forest_switch (442 to 441), and all_change are annual event hectares. The latter counts each changed cell once.
- review/regional_checks.csv covers 2020–2050. Forest balances and F, H, endpoint and loss_ex_peak (total loss less peak) are in ha. crop_pp is percentage points of fixed land. loss_peak_share is a fraction between 0 and 1. Undefined dates and peak shares are blank. F_cells counts native cells with any positive geographic weight and F_years counts active intervals. Neither count is additive across regions.
- review/claim_trace.csv gives values in SSP1 through SSP5 order unless the filter specifies another order. Empty-union Jaccard indices and missing peak years are undefined. Sections, table and figure numbers refer to the current manuscript and supplement. The CSVs retain floating-point precision for recomputation only.
- National fractions include the geographic weight of model water. Wetland fractions are joint fractions on terrestrial cells. Unique masks encode 0 outside, 1 absent, 2 present. Parameter masks encode 0 outside, 1 other land, 2 water, 3 country only, 4 global only and 5 both. Endpoint codes and their priority are defined in make_revised_figures.py. The auxiliary dominant subregion raster uses 1–17 in ascending census-code order. It is for display only.

## Regional endpoint maps

review/regional_map_values.csv holds one row per transition, SSP and subregion (425 rows). Each area is the sum of endpoint_transition_matrices entries for the origin_codes and to_code shown, using 2020 and 2050 in country-f. pct_land equals 100 times endpoint_ha divided by fixed_land_ha. Panels a to d of Fig. 3 use 55 to 441, 33 to 441, 22 to 441 and 55 to 22. Group e combines codes 11, 33, 55 and 66 entering 441 for Fig. S9a. It includes a and b and must not be added to them. These are endpoint shares, not annual rates. The grid diagnostic in review/regional_map_QC.json compares two adjacent rows of 100 terrestrial cells over 31.5–32.5°E, in SSP1 to SSP5 order, north then south. Its entries are unweighted counts.

## Regional balance profiles
- regional_profiles/Subregion_land_balances.csv: the seven terrestrial class balances for all 17 census subregions, five SSPs and 2030, 2050 and 2100 endpoints.
- regional_profiles/Broad_region_land_balances.csv: the corresponding four-region accounts. Hectares are summed across subregions before division by the broad-region fixed terrestrial area.
- fixed_land_ha: area of the 2020 terrestrial mask; net_pp = 100 × net_ha / fixed_land_ha, in percentage points. gain_event_ha, loss_event_ha and gross_event_ha are cumulative event areas, not unique conversion footprints.
- Regional_land_change_by_SSP.xlsx contains editable long-form tables and wide 2050 profiles. Figures show net stocks, not gross bilateral flows.

## Checksums
PACKAGE_SHA256.csv describes the actual release files; FILE_MANIFEST_SHA256.csv and SOURCE_FILES_EXPECTED.csv preserve the archived analytical inputs, including 18 deliberately omitted files.
