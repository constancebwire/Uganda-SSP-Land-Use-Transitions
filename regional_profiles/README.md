# Regional land-use balances

These profiles summarise the 2020–2030, 2020–2050 and 2020–2100 land-use accounts for Uganda's four broad regions and 17 census subregions. They are derived from the verified regional revision tables, with source archive SHA256 e36993ff99d9c98b768e7dac7d3c57609955bbbfb26079eae6251122b1a23cc1.

From the repository root:

```bash
python regional_profiles/make_profiles.py .
```

The script recreates both CSVs, the Excel workbook and the 2050 charts (Fig. 6 and Figs. S10–S13). Each bar represents a net stock change in percentage points of fixed 2020 terrestrial area; it does not identify a source-to-destination flow. Broad-regional areas are summed before computing shares. All panels at the same geographical level use a common scale. Urban extent remains fixed in the primary Woodman model, and water is excluded from the land-share denominator. Direct endpoint transitions and the separate Zhang urban analysis are reported elsewhere in the repository. The profiles are conditional model results, not local predictions.
