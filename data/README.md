# Pohang Precipitation Data

## Data description

The dataset `pohang.rds` contains the ten largest daily precipitation observations for each calendar year at Pohang station (ID 138), Republic of Korea, from 1949 to 2022.

| Item | Description |
|---|---|
| Station | Pohang (KMA station 138) |
| Variable | Daily precipitation |
| Unit | mm |
| Period | 1949–2022 |
| Number of annual blocks | 74 |
| Number of observations per block | 10 |
| Total number of observations | 740 |
| Data dimensions | 74 × 10 |
| Range | 16.4–516.4 mm |
| Ordering | Descending within each annual block |
| File format | RDS |

The row names correspond to the observation years. All observations are finite and nonnegative. No precipitation values were imputed or modified.

## Loading the data

From the repository root, the dataset can be loaded in R using:

```r
pohang <- readRDS("data/pohang.rds")
```

## Reproducing the analysis

```bash
Rscript scripts/run_pohang.R data/pohang.rds
```

## Data source

Korea Meteorological Administration (KMA), Weather Data Service.

- Data portal: https://data.kma.go.kr/
- Copyright policy: https://data.kma.go.kr/cmmn/static/staticPage.do?page=pageCr