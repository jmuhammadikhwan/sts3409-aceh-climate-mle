# Data Dictionary

| Variable | Description                             | Unit                    |
| date     | Calendar day                            | 01/01/1985 - 31/12/2014 |
| tas      | Daily mean near-surface air temperature | °C                      |
| pr       | Daily precipitation                     | mm/day                  |
| wind     | Daily near-surface wind speed (sfcWind) | m/s                     |
| year     | Derived from date                       | integer                 |
| month    | Derived from date                       | 1-12                    |

Source: NASA NEX-GDDP-CMIP6, ACCESS-CM2 historical run,
downloaded via ClimateDataDownload.com. Grid cell near Banda Aceh.
Cleaning: see `load_daily()` in `app.R`.
