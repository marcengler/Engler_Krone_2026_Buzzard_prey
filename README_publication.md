# Engler & Krone: Socioeconomic associations and diel variation in prey provisioning of urban Common Buzzards

## Files

- `analysis_publication.R`: complete analysis script.
- `prey_items.csv`: the existing anonymised export, containing 2,625 prey records, 40 nest-years, 23 sites and 22 columns.
- `README_publication.md`: instructions and data dictionary.

The analysis requires only the CSV as input. No JSON, helper script or reference-results file is needed. Use the original exported CSV without editing or resaving its numeric values.

## Run

1. Install the packages listed below if needed.
2. Open `analysis_publication.R` in RStudio and replace `C:/Users/.../prey_items.csv` in the single `readr::read_csv()` line with the full path to your CSV. Use forward slashes in Windows paths.
3. Run the script from the beginning in a fresh R session, or execute its sections in order. The full analysis takes approximately three hours on the author's machine.

The script proceeds through import/preparation, diet composition, diversity analyses, rat-proportion analyses, and diel analyses. It retains the original model formulas, seed calls and statistical execution order. Factor levels are explicit so anonymised labels preserve the original ordering.

Tables and named figures are saved to `outputs/tables/` and `outputs/figures/` beneath the current R working directory (shown by `getwd()`). Fitted models, confidence-interval objects and session information are also saved under `outputs/`. Existing output files with the same names are replaced when rerun. Figures and intermediate results can also be inspected interactively in RStudio. Diagnostic plots use the active graphics device.

## Software

Reference environment: R 4.5.2 on Windows x86_64.

Required packages: tidyverse 2.0.0, lubridate 1.9.4, corrplot 0.95, DHARMa 0.4.7, mgcv 1.9.3, spaMM 4.6.1, cowplot 1.2.0 and MASS 7.3.65. Relevant tidyverse component versions: dplyr 1.1.4, readr 2.1.6 and ggplot2 4.0.1. Use the reference versions when comparing numerical results. The script does not install or update packages.

## Data dictionary

Each row represents one retained recorded prey item. Nest-year attributes are repeated on those rows. Missing values are written as `NA`; zero denotes an observed or assigned zero, not missing data.

| Column | Unit / format | Meaning |
| --- | --- | --- |
| `item_id` | none | Unique public item identifier in the original row order; regenerated for this export. |
| `year` | calendar year | Breeding/observation year; original factor levels are restored from metadata. |
| `location` | none | Pseudonymous persistent site code A-W, consistent with Table S4; shared across years. |
| `location_id` | none | Pseudonymous nest-year identifier N01-N40; different years at the same site have different IDs. |
| `brood_size` | young per brood | Brood size assigned to the nest-year; repeated on prey-item rows. |
| `age` | days | Final corrected nestling age assigned to the prey record, retained without recalculation. |
| `class` | none | Original class code: amphibians, bird, human_waste, mammal, reptiles or Unidentified. |
| `species` | none | Original taxon/identification category; includes broad unidentified groups. Eurasian_Rabbit denotes European rabbit. |
| `species_group` | none | Original pooled group; Long-tailed_mice includes broadly identified long-tailed mice and Yellow-necked_Mouse. |
| `species_ident` | 0 or 1 | Original species-level identification flag, used when deriving the diversity categories. |
| `datetime_unix` | seconds since 1970-01-01 00:00:00 UTC | Exact corrected timestamp; imported in Europe/Berlin for all calendar-date and clock-hour calculations. |
| `installation_date` | YYYY-MM-DD | Camera installation date from territory_data; used for Table 1, Table S4 and installation age. |
| `body_mass` | g | Assigned taxon-specific reference mass; not measured delivered/consumed biomass. Food waste is assigned 100 g. |
| `esix_500` | index units | Unstandardised ESIx value within the 500-m buffer; unchanged from the verified analysis. |
| `popden_500` | inhabitants per hectare | Unstandardised human population density within the 500-m buffer; source raster has 100-m cells. |
| `green_spaces_prop_500` | proportion, 0-1 | Public green-space area divided by total 500-m buffer area; overlapping green-space polygons were merged in private preprocessing. |
| `esix_1000` | index units | Unstandardised ESIx value within the 1000-m buffer; unchanged from the verified analysis. |
| `popden_1000` | inhabitants per hectare | Unstandardised human population density within the 1000-m buffer; source raster has 100-m cells. |
| `green_spaces_prop_1000` | proportion, 0-1 | Public green-space area divided by total 1000-m buffer area; overlapping green-space polygons were merged in private preprocessing. |
| `esix_2000` | index units | Unstandardised ESIx value within the 2000-m buffer; unchanged from the verified analysis. |
| `popden_2000` | inhabitants per hectare | Unstandardised human population density within the 2000-m buffer; source raster has 100-m cells. |
| `green_spaces_prop_2000` | proportion, 0-1 | Public green-space area divided by total 2000-m buffer area; overlapping green-space polygons were merged in private preprocessing. |

Site codes A–W identify the same location across years; N01–N40 identify distinct nest-years. Direct site names and coordinates are omitted. `Unused01` occurs only as an unused factor level retained from the original dataset; it is not an additional sampled site.

## Analysis conventions

- The CSV contains the final corrected records, assigned reference masses and pre-extracted environmental covariates. The script does not repeat private Excel/GIS preprocessing.
- Numeric columns are read as text and then converted explicitly to preserve the exported precision. Corrected timestamps are converted from UTC epoch seconds to Europe/Berlin; local dates and decimal hours are reconstructed from them.
- Sampling-effort summaries use camera installation through the last recorded prey item, inclusive. For diel models, hourly counts from 04:00 through 21:00 are completed between the first and last recorded-prey dates; both boundary dates are excluded, retaining 17,316 nest-hours. The CSV does not itself document image-by-image camera coverage.
- Table S4 stop reasons retain the original inference: age at the last prey record greater than 46 days is labelled “provisioning ended”; otherwise “battery”. These labels are inferred rather than independently recorded technical-failure observations.
- Predictions retain fitted group-specific effects, average over the observed ages within each nest-year, and weight nest-years equally. Plotted hourly positions include the original 0.5-hour midpoint shift.


# end
