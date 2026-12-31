# Uganda land-use transitions: data and analysis code

This repository supports the study of land-use transitions in Uganda under five Shared Socioeconomic Pathways (SSPs). Annual land-use accounts cover 2010–2020 (historical reconstruction) and 2021–2100 (conditional projections). The principal comparison is 2020–2050; tables also report 2030 and 2100.

The study uses all 17 census subregions, a fixed 2020 terrestrial mask and native-grid area weighting. Read [DATA_DICTIONARY.md](DATA_DICTIONARY.md) for variable definitions and units. [SOURCE_REGISTER.csv](SOURCE_REGISTER.csv) records data versions and citations; [SOURCE_RIGHTS.csv](SOURCE_RIGHTS.csv) and [LICENSES.md](LICENSES.md) describe source permissions. See [PROVENANCE.md](PROVENANCE.md) for the calculation and release history.

## Files

| Path | Contents |
| --- | --- |
| `tables/` | Annual stocks, transition matrices, gross and net change, wetland overlap and contextual statistics |
| `audit/` | Allocation, boundary and model comparisons; five global-f Uganda raster windows |
| `inputs/` | Five country-f Uganda raster windows and two GLWD reference windows |
| `national_benchmark/` | Extracted national land-account values and historical comparisons |
| `regional_profiles/` | Broad-region and subregional land balances, workbook and plot script |
| `qa/`, `review/` | Source acquisition records, numerical cross-checks and claim trace |
| `sources/` | Upstream metadata, source documentation and published census table extracts |

## Verify the archived tables

From the repository root, verify files before running scripts that write outputs:

```bash
python verify_archive.py
python verify_tables.py
python review/trace.py
python make_data_workbook.py
python regional_profiles/make_profiles.py .
```

The first command verifies the archive manifest. The second reconciles stocks, annual flows, endpoint margins, gross/net balances and overlap arithmetic without GIS. The remaining commands recreate the numerical claim trace, Excel workbook and regional balance profiles. The CSVs are the authoritative numerical files; workbook formatting and other regenerated file metadata can vary by software version. Run in a separate working copy because scripts may overwrite outputs.

## Reproduce the spatial analysis

The verified analysis used Python 3.13, GDAL/OGR 3.10.3, NumPy 2.2, pyproj 3.7, SciPy 1.15, Matplotlib 3.10 and Pillow. The workbook and trace used Python 3.12, pandas 2.2 and openpyxl 3.1. Install compatible versions in an environment that supports GDAL's Python bindings.

1. Check [SOURCE_FILES_EXPECTED.csv](SOURCE_FILES_EXPECTED.csv). Ten Woodman and two GLWD cropped raster windows are included and their SHA256 values match the archived inputs. If necessary, recover them with `retrieve_woodman.py`, `retrieve_global_f_sensitivity.py` and `retrieve_glwd.py`. These scripts require network access; Woodman retrieval uses verified byte ranges, not a fully downloaded and rehashed global file. Recovery can require several gigabytes of storage.
2. The UBOS dashboard response, processed boundary GeoPackage and 16 Zhang raster windows are omitted from this release pending redistribution permissions. After checking the providers' terms, run `python reacquire_missing_inputs.py` to attempt recovery from the original endpoints. It checks the boundary checksum and feature contents, and verifies the Zhang original MD5 and cropped output checksums. If the exact source vintage cannot be recovered, obtain it from the provider or authors subject to access terms. Do not silently substitute updated boundaries.
3. With the verified inputs in place, run:
   ```bash
   python analyse.py
   python audit_global_f.py
   python audit_paired_models.py
   python independent_audit.py
   python national_benchmark/compare_official_accounts.py
   python review/recheck.py
   python review/spatial_crosscheck.py
   python review/trace.py
   ```
   The historical comparison uses the extracted official stock and signed exchange values in `national_benchmark/`; the original report PDF is not required.
4. Regenerate figures and check the raster/display outputs:
   ```bash
   python make_figures.py
   python make_revised_figures.py
   python make_downscaling_figure.py
   python make_timing.py
   python make_regional_maps.py
   python regional_profiles/make_profiles.py .
   python verify_map_pixels.py
   python review/check_extra_layers.py
   ```
   The released figure numbering is used by these scripts. The regional profiles are Fig. 6 and Figs. S10–S13. The allocation sensitivity and cooking context are Figs. 7 and 8. No QGIS installation is required for these checks.

`FILE_MANIFEST_SHA256.csv` records the analytical-input and baseline-output inventory, including files intentionally omitted from the public candidate. `PACKAGE_SHA256.csv` records the files present in this release. These manifests serve different purposes.

## Interpretation and access

The five pathways are conditional model allocations, not probabilities or forecasts of individual parcels. Historical agreement at regional scale does not establish predictive accuracy. The Woodman urban extent is static after 2020; separate Zhang urban endpoint results must not be added to Woodman transitions. The 2024 census indicators are observed aggregate statistics, not projected household health outcomes.

The locally regenerated `analysis/regional_transitions_2050.gpkg` contains source boundary geometry. Do not distribute that file or the recovered source inputs unless their redistribution rights are confirmed. The regional percentages in `review/regional_map_values.csv` do not contain geometry. Keep licensed third-party files and source attributions intact. Original analysis code is available under the [MIT License](LICENSE-CODE.txt); original derived data and figures are available under [CC BY 4.0](LICENSE-DATA.md), to the extent the rights are held. Third-party material retains its applicable terms. The versioned release citation and DOI will be added when assigned.
