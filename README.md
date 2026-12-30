# HIV testing and access to a personal provider in Texas

**2025 CDC BRFSS · Python · DuckDB SQL · Complex survey analysis**

Do Texas adults who report having a personal health care provider also report more lifetime HIV testing? This analysis compares adults ages 18–64 within three age bands. State HIV prevention teams can use it to decide which groups warrant a closer look with local testing or program data.

![Two-panel chart. Lifetime testing estimates are lowest among ages 18–34 with or without a provider and ages 50–64 without one. All provider-gap confidence intervals cross zero.](outputs/texas_hiv_testing.png)

## Findings

| Age | Has a provider | No provider | Gap in percentage points (95% CI) |
|---|---:|---:|---:|
| 18–34 | 39.3% | 38.2% | 1.1 (−6.4 to 8.6) |
| 35–49 | 59.1% | 57.4% | 1.8 (−8.1 to 11.7) |
| 50–64 | 48.3% | 38.5% | 9.7 (−6.2 to 25.7) |

Gaps use unrounded estimates. The largest estimated gap was among adults ages 50–64. Only 125 complete responses represented those without a provider in that age band, and the gap was imprecise. All three intervals included zero. The similar, roughly 4-in-10 estimates among adults ages 18–34 suggest looking at outreach channels that reach people both inside and outside clinical settings.

The analysis used 3,445 complete responses for the point estimates and all 6,250 Texas survey records for the variance calculations. The workflow checked weighted percentages and counts independently in SQL, estimated age-specific gaps using design-based variance, and assessed the sensitivity to missing responses and the treatment of singleton strata.

## Reproduce

Use Python 3.11 or later. From the repository root, install the pinned analysis packages and run the pipeline. Allow approximately 1 GB for the CDC archive and its extracted file.

```sh
python -m pip install -r requirements.txt
python analysis/run.py
```

The runner downloads the public-use SAS transport archive into `.cache/`, checks its SHA-256 fingerprint, reads it in batches, and regenerates the aggregate artifacts below. For a network that blocks automated downloads, save the SAS Transport ZIP from the [CDC release page](https://www.cdc.gov/brfss/annual_data/annual_2025.html) as `.cache/LLCP2025XPT.zip` and rerun. The analysis requires no SAS license.

- [Estimates, intervals, and missing-outcome bounds](outputs/estimates.csv)
- [Age-specific provider gaps and intervals](outputs/contrasts.csv)
- [Variance sensitivity](outputs/singleton_sensitivity.csv)
- [Data-quality report](outputs/quality.json)
- [Methods, data dictionary, and references](docs/methods.md)

## Interpretation

The outcome is self-reported lifetime testing, excluding blood donation. Provider status is measured at interview. The data cannot establish when a relationship with a provider began, where testing happened, or whether the provider relationship led to testing. Missing answers and recall can bias estimates. The analysis is statewide and uses the noninstitutionalized adult population covered by BRFSS. It contains no geographic or individual screening recommendations.
