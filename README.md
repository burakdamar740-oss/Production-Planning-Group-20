# Production Planning Group 20

RStudio / Shiny application.

Install the required packages in R before running the app:

```r
install.packages(c("shiny", "readxl", "forecast", "ggplot2", "lpSolve", "rsconnect"))
shiny::runApp()
```

From the project root, run calculation smoke tests:

```sh
Rscript tests/forecasting_smoke.R
Rscript tests/aggregate_smoke.R
Rscript tests/facility_smoke.R
Rscript tests/inventory_smoke.R
```

For Connect Cloud, regenerate the manifest after all modules are added (with dependencies installed):

```r
rsconnect::writeManifest()
```

The checked-in manifest predates these modules. Do not deploy the development branch using that stale manifest.

Aggregate Planning accepts CSV or Excel (first worksheet) with columns Period, Demand, Working_days in that order. The editable CSV input provides sample data. Costs use a consistent currency and are expressed per worker, per unit, or per period as labeled. The transportation cheapest-cell solution is a heuristic; the LP option computes the actual minimum cost. Disaggregation uses setup cost and annual usage (the Bitran-Hax square-root allocation, with optional aggregate-unit conversion).

Facility Layout and Facility Location accept editable example CSV tables and CSV/Excel uploads. Matrix tables use department/machine names as the first column. Hungarian assignment accepts M for forbidden cells and adds zero-cost dummy machines. Factor weights are normalized, CRAFT displays every exchange considered, and the modified Weiszfeld algorithm handles coincidence with a demand point. The break-even table distinguishes pairwise crossings from the cheapest site ranges.

Inventory Planning includes ABC, EOQ/reorder point, EPQ, all-units discounts and newsvendor. Upload or edit CSV tables, or use the downloadable field/value template for single-item inputs. Exports are CSV. Demand and production rates and direct holding costs are annualized; day means working day, week is 1/52 year, and month is 1/12 year. EOQ reorder point is inventory position. The ABC item crossing a cumulative threshold remains in the previous class. Discount candidates use upward-rounded EOQs clipped to each integer price range. Newsvendor reports expected mismatch cost (overage and underage), not full accounting cost.
