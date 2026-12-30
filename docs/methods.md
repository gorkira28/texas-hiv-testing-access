# Methods and data dictionary

## Source and cohort

The source is the CDC 2025 BRFSS August 2026 release, the combined landline and cellphone public-use file with 356,158 records. Texas is state FIPS 48. The analysis uses the core questionnaire and the CDC’s core survey weight, stratum, and primary sampling unit (PSU). The ZIP fingerprint is recorded in the [quality report](../outputs/quality.json).

| Variable | Role and coding |
|---|---|
| `_STATE` | 48 for Texas |
| `_AGEG5YR` | Codes 1–3 ages 18–34, 4–6 ages 35–49, 7–9 ages 50–64, 10–13 ages 65 or older, 14 unknown |
| `PERSDOC3` | 1 one personal health care provider, 2 more than one, 3 none, 7 unsure, 9 refused. The first two values form the “has a provider” group. |
| `HIVTST7` | 1 reports ever testing for HIV, 2 reports never testing, 7 unsure, 9 refused. The survey question excludes testing for blood donation. |
| `_LLCPWT` | Final combined landline and cellphone respondent weight |
| `_STSTR` | Survey stratum |
| `_PSU` | Primary sampling unit, grouped within stratum |

Of the 6,250 Texas records, 4,127 had ages 18–64. In that age range, 70 lacked valid provider status and 628 lacked a valid testing response, with overlap between these counts. The 3,445 Texas records with valid responses in both fields accounted for 81.4% of the survey weight among records ages 18–64. The 18–64 range approximates the adult portion of the [CDC routine screening age range](https://www.cdc.gov/hivnexus/hcp/diagnosis-testing/).

## Estimation

Within each age-by-provider domain, the point estimate is the weighted sum of yes responses divided by the sum of weights among valid yes/no responses. Comparisons are differences in these estimates within age bands, in percentage points. The bands are descriptive and differences can still reflect age mix within bands and other factors.

For a domain with weighted mean `p` and denominator `D`, the contribution of a complete respondent in the domain is `w * (y - p) / D`. All other Texas respondents contribute zero. Sum within PSUs in each stratum. For a stratum with `m` PSUs, multiply the sample variance of the PSU totals by `m`. Sum across strata using the with-replacement Taylor linearization formula. For a gap, subtract the provider groups’ PSU contributions before calculating variance so the contrast includes their covariance.

Four of 52 strata contain a single sampled PSU. The main calculation assigns each the mean variance contribution of the remaining 48 strata, using the documented [average-stratum convention](https://r-survey.r-forge.r-project.org/survey/exmample-lonely.html). It assumes those 48 contributions are informative about the four singleton strata. The sensitivity table shows standard errors when the singleton variance contributions instead equal zero. The point estimates are identical under both rules. The zero-contribution rule reduces the standard errors by about 4% and the three gap intervals still include zero.

Intervals are pointwise 95% Wald intervals with a Student t critical value and 6,198 design degrees of freedom (PSUs minus strata). Prevalence interval endpoints are bounded to 0–100%. The pipeline withholds estimates by stopping if a domain has fewer than 50 complete observations or all observations give the same answer. Comparisons are descriptive. Multiple comparisons, confounder adjustment, and formal tests of differences between age bands are outside this analysis.

## Data quality and missing responses

The pipeline verifies the archive fingerprint and published row count, valid weights and design fields, official code ranges, sample counts, and weighted percentages. The SQL cross-check uses the same recoded records as Python and independently computes the group numerators and denominators. Taylor variances are checked by two algebraically equivalent calculations. Neither check is an independent survey-package replication.

`estimates.csv` gives complete-case counts (`n`, `tested_n`), unweighted and weighted percentages, standard errors in percentage points, and 95% intervals. It also gives the weighted share with unknown test history (`missing_test_pct`) among records with known age and provider status. The last two columns show the weighted percentage under extreme assumptions that everyone in that same domain with an unknown test history had never tested or had ever tested. These are arithmetic bounds for missing testing responses within the observed provider groups, separate from sampling uncertainty and blind to provider-status nonresponse.

Among adults ages 50–64 without a personal provider, 31.2% of the weighted group lacked a valid test history. Assigning all those responses to “no” or “yes” puts the point estimate between 26.5% and 57.7%. That range reinforces the need to verify the apparent difference before using it to allocate outreach resources.

`contrasts.csv` gives the within-age gap, its standard error, and 95% interval. `singleton_sensitivity.csv` gives the standard errors under both singleton rules. All outputs contain aggregates only.

## Limitations and ethics

Survey weights address aspects of selection and nonresponse specified by CDC. Complete-case analysis can still be biased if respondents who skip the questions differ from those who answer them. The present-day provider measure and lifetime testing measure refer to different time frames. Self-report can also misclassify testing history. The analysis cannot identify HIV infection, the duration of a provider relationship, or access to care in specific communities. Use the estimates to frame outreach questions and look for local evidence, especially where estimates are imprecise. Avoid inferring behavior or care needs for any individual.

## References

- CDC. 2025 Behavioral Risk Factor Surveillance System, public release and documentation. [Release page](https://www.cdc.gov/brfss/annual_data/annual_2025.html) · [Codebook ZIP](https://www.cdc.gov/brfss/annual_data/2025/zip/codebook25_llcp-v2-508.zip)
- CDC. 2025 calculated variables and complex sampling weights. [Calculated variables](https://www.cdc.gov/brfss/annual_data/2025/pdf/2025-calculated-variables-version4-508.pdf) · [Sampling guidance](https://www.cdc.gov/brfss/annual_data/2025/pdf/Complex-Sampling-Weights-and-Preparing-Module-Data-for-Analysis-2025-508.pdf)
- CDC. Clinical testing guidance for HIV. [HIV Nexus](https://www.cdc.gov/hivnexus/hcp/diagnosis-testing/)
- Thomas Lumley. Lonely PSUs in complex survey analyses. [R survey documentation](https://r-survey.r-forge.r-project.org/survey/exmample-lonely.html)
