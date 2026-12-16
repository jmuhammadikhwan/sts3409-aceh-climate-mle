# sts3409-aceh-climate-mle
STS3409 Group Assignment 1. - Interactive MLE dashboard for Aceh climate
# Aceh Climate: Interactive MLE Dashboard

**Live app:** (https://group-l.shinyapps.io/aceh-mle-dashboard/)

## Data
NASA NEX-GDDP-CMIP6 (ACCESS-CM2), variables: tas, pr, sfcWind.
See `docs/data_dictionary.md`.

## Run locally
```r
install.packages(c("shiny", "ggplot2", "numDeriv", "plotly"))
shiny::runApp()
```

## Team
| Name                          | MATRIX NO       | Contribution                                    |
|MUHAMMAD IKHWAN BIN JALALUDDIN | 227577          | FIND DATA AND CREATE SHINY R DASHBOARD & SLIDES |
|KRISHEN A/L SURESH             | 227611          | REPORTS AND SLIDES                              |
|MUHAMMAD ZHARIF BIN NUZUL AZAM | 228720          | REPORTS AND SLIDES                              |
