# Beyond Average Exposure
## Mapping combined pollution and health burdens in New York City

[Analysis](analysis.py) · [Neighborhood rankings](results/neighborhoods.csv) · [Screening results](results/screen_summary.csv) · [Sources](results/sources.csv)

**Would a list of the most polluted neighborhoods reach the communities with the highest adult asthma emergency department (ED) visit rates?** Across 42 NYC neighborhoods, the two top-quartile lists shared just one neighborhood, Hunts Point – Mott Haven, when ranked by 2016–2023 averages.

![Map and scatter plot of three-pollutant rankings and adult asthma ED visits](results/NYC_burden_map.png)

The analysis links estimates of fine particles, nitrogen dioxide and black carbon with poverty and 375,569 adult asthma ED visits over 336 neighborhood-years. Pollution tracking continues through 2025. The last two years have no matching health outcomes in this snapshot.

## How much do the rankings change?

Hunts Point – Mott Haven ranked high on both measures in six of eight years. Williamsburg – Bushwick did so in five. Both remained in the top pollution quartile in 2025.

![Annual overlap across neighborhoods](results/NYC_persistence.png)

The exact list depends on the threshold. Using the 70th, 75th and 80th percentiles produced five, one and zero jointly high neighborhoods, respectively. Single-pollutant rankings each identified one or two of the eleven highest-rate neighborhoods. [Compare all 96 specifications](results/sensitivity.csv).

## A retrospective test of four screening rules

Using 2016–2019 information, each rule selected 11 neighborhoods. We compared each list with the 11 highest adult asthma ED rates in 2022–2023.

![Screening results for four rules using the same shortlist size](results/NYC_screening.png)

| Ranking rule | Later high-burden neighborhoods identified |
| --- | ---: |
| Pollution | 1 of 11 |
| Pollution and poverty, equally weighted | 8 of 11 |
| Poverty | 9 of 11 |
| Previous ED rate | 10 of 11 |

The strongest indicator of later ED burden in this comparison was prior ED use. Pollution rankings address a different goal, locating high exposure. The shortlist size is illustrative. This single time split cannot establish intervention effects or guarantee future performance.

## Poverty and ED use

At comparable pollution scores, a 10-percentage-point higher neighborhood poverty rate was associated with 58.1 more annual ED visits per 10,000 adults (HC3 95% CI 46.9 to 69.3). After adjustment for poverty, the estimated difference per ten pollution score points was −0.75 (95% CI −3.42 to 1.93). This imprecise area-level estimate cannot establish individual risks. [Regression table](results/models.csv) · [Neighborhood screening lists](results/screen_detail.csv)

## Reproduction


From this extracted folder with Python 3.12, run

    python -m pip install -r requirements.txt
    python analysis.py

With dependencies installed, the bundled snapshot runs offline. Run python analysis.py --refresh only in a copy to download current NYC Health files. The production branch can change. See results/sources.csv for exact public URLs and SHA-256 checksums and raw/LICENSE for the repository license. Original source repository is https://github.com/nychealth/EHDP-data . All records are public aggregates.

## Inputs and measures

Join UHF42 by GeoID and calendar year using raw/GeoLookup.csv, TimePeriods.json and metadata.json. Map UHF42.geojson excludes the unassigned code 0. Indicator and measure IDs are given below.

- NYC Community Air Survey annual modeled neighborhood concentrations. pm25 is fine particles in µg/m³ (2023/1425), no2 is nitrogen dioxide in ppb (2025/1431) and bc is black carbon absorbance (2024/1428). File numbers are indicator identifiers, not dates. Each covers 2016–2025.
- NY State SPARCS adult asthma ED visits (2380/1197, count) and ed (2380/1199, annual rate per 10,000 adults 18+, age-adjusted to the 2000 US standard). Repeat visits count. Start in 2016 after the ICD transition. COVID affected service use. Counts are summed, rates averaged.
- ACS poverty (103/221) is percent below the federal poverty level among people with status determined. Match five-year periods ending in 2016 through 2023. Adjacent estimates overlap. No imputation for 2024–2025.

## Output guide

- annual.csv contains 420 area-years of pollution, including 336 with outcomes and poverty. Air is the equal-weight mean of three within-year ranks divided by 42 and multiplied by 100. It is a relative index, not a dose or regulatory threshold. Ties use average ranks. Flags use inclusive 75th percentiles, so ties can increase group size. Missing flags in later years are unknown.
- neighborhoods.csv ranks eight-year means of the original pollutants before combining ranks. It reports recurring joint burden (years_both), tied priority by recurrence (review_order, 1 highest), and 2025 air status. group_means.csv uses equal area weights. Asthma only and Air only mean only one metric met its cutoff.
- sensitivity.csv covers four windows, eight scoring rules and three cutoffs. The z-score variant averages standardized pollutants. Each no_ variant drops a pollutant. joint_IDs lists areas meeting both cutoffs. Results are descriptive, with no claim of statistically significant geographic clustering.
- models.csv uses OLS with an intercept on 42 area means. Slopes per ten score points or ten percentage points, HC3 standard errors, t intervals and exact single-area deletion ranges. Exposure and outcomes are ecological. Spatial dependence and measurement error are not modeled.
- screen_detail.csv and screen_summary.csv compare top 8, 11 and 14 lists from 2016–2019 with the top quartile of mean age-adjusted ED rates in 2022–2023. Combined averages ranks of pollution score and poverty. Fixed-size ties are broken by ascending GeoID and flagged in the summary. No tie at 11. Prior ED is a persistence benchmark. This exploratory retrospective check is not a prospective validation. 2020–2021 are omitted from screening only and included in the main analysis.
- Three PNG figures show joint burden, repeated overlap and the fixed-size comparison.
