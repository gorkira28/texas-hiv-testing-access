"""Acquire 2025 BRFSS data and estimate Texas HIV testing survey domains."""

import hashlib
import json
import shutil
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import duckdb
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import t

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".cache"
OUT = ROOT / "outputs"
URL = "https://www.cdc.gov/brfss/annual_data/2025/files/LLCP2025XPT.zip"
SHA256 = "d26a8b391aa2966b58dc2a3ffddf8da050e9f38eb143d0f5ca7b3d21ece08f98"
FIELDS = ["_STSTR", "_PSU", "_LLCPWT", "_AGEG5YR", "PERSDOC3", "HIVTST7"]
AGES = {"18–34": (1, 3), "35–49": (4, 6), "50–64": (7, 9)}
PROVIDERS = {"Has a provider": (1, 2), "No provider": (3,)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def acquire():
    CACHE.mkdir(exist_ok=True)
    archive = CACHE / "LLCP2025XPT.zip"
    if not archive.exists():
        temporary = archive.with_suffix(".part")
        with urlopen(URL, timeout=90) as response, temporary.open("wb") as target:
            shutil.copyfileobj(response, target)
        temporary.replace(archive)
    with archive.open("rb") as source:
        require(hashlib.file_digest(source, "sha256").hexdigest() == SHA256,
                "CDC archive differs from the analyzed release. Verify it before updating the hash.")
    xpt = CACHE / "LLCP2025.XPT"
    with ZipFile(archive) as source:
        temporary = xpt.with_suffix(".part")
        member, = [entry for entry in source.namelist() if entry.strip().upper().endswith(".XPT")]
        with source.open(member) as data, temporary.open("wb") as target:
            shutil.copyfileobj(data, target)
        temporary.replace(xpt)
    return xpt


def read_texas(xpt):
    pieces = []
    total = 0
    with pd.read_sas(xpt, format="xport", chunksize=8000) as reader:
        for block in reader:
            pieces.append(block.loc[block["_STATE"].eq(48), FIELDS])
            total += len(block)
    require(total == 356158, f"Unexpected CDC release record count: {total}")
    df = pd.concat(pieces, ignore_index=True).rename(columns=dict(zip(
        FIELDS, ["stratum", "psu", "weight", "age_code", "provider_code", "test_code"])))
    require(len(df) > 0 and df[["stratum", "psu", "weight"]].notna().all().all(),
            "Texas design variables missing")
    require(np.isfinite(df.weight).all() and df.weight.gt(0).all(), "Invalid survey weights")
    for name, values in {"age_code": range(1, 15), "provider_code": [1, 2, 3, 7, 9],
                         "test_code": [1, 2, 7, 9]}.items():
        require(df[name].dropna().isin(values).all(), f"Unexpected CDC value in {name}")
    return df


def variances(scores):
    """With-replacement Taylor variance over the full Texas survey design."""
    totals = scores.groupby(level="stratum")
    size = totals.transform("size")
    multiple = size.ge(2)
    centered = scores[multiple] - totals.transform("mean")[multiple]
    value = ((size[multiple] / (size[multiple] - 1)) * centered.pow(2)).sum()
    # Equivalent independent summation of n_h times the sample variance.
    reference = (totals.size() * totals.var(ddof=1)).sum()
    np.testing.assert_allclose(value, reference, atol=1e-15, rtol=1e-12)
    # Average-stratum imputation avoids assuming singleton PSUs were sampled with certainty.
    sizes = totals.size()
    require(sizes.ge(2).any(), "No multi-PSU stratum to estimate the variance")
    adjusted = value * len(sizes) / sizes.ge(2).sum()
    return float(adjusted), float(value)


def estimate(df):
    df = df.assign(age=pd.Series(index=df.index, dtype="object"),
                   provider=pd.Series(index=df.index, dtype="object"))
    for label, (low, high) in AGES.items():
        df.loc[df.age_code.between(low, high), "age"] = label
    for label, codes in PROVIDERS.items():
        df.loc[df.provider_code.isin(codes), "provider"] = label
    df["tested"] = df.test_code.map({1: 1.0, 2: 0.0})
    adult = df.age.notna()
    known_provider = df.provider.notna()
    known_test = df.tested.notna()
    eligible = adult & known_provider & known_test
    units = pd.MultiIndex.from_frame(df[["stratum", "psu"]].drop_duplicates())
    degrees = len(units) - units.get_level_values("stratum").nunique()
    require(degrees > 0, "Insufficient survey degrees of freedom")
    critical = t.ppf(0.975, degrees)
    rows, contrasts, sensitivity = [], [], []
    for age in AGES:
        influence = {}
        point = {}
        for provider in PROVIDERS:
            domain = df.age.eq(age) & df.provider.eq(provider)
            group = df.loc[domain & known_test].copy()
            n = len(group)
            yes = int(group.tested.sum())
            require(n >= 50 and 0 < yes < n, f"Small or degenerate domain: {age}, {provider}")
            total_weight = group.weight.sum()
            point[provider] = p = np.average(group.tested, weights=group.weight)
            domain_weight = df.loc[domain, "weight"].sum()
            response_share = total_weight / domain_weight
            group["score"] = group.weight * (group.tested - p) / total_weight
            score = group.groupby(["stratum", "psu"]).score.sum().reindex(units, fill_value=0.0)
            require(abs(score.sum()) < 1e-12, "Domain score failed centering check")
            influence[provider] = score
            se, se_zero = np.sqrt(variances(score))
            sensitivity.append(dict(age=age, quantity=provider, se_pp=100 * se,
                                    se_zero_singletons_pp=100 * se_zero))
            rows.append(dict(age=age, provider=provider, n=n, tested_n=yes,
                             unweighted_pct=100 * yes / n, weighted_pct=100 * p,
                             se_pp=100 * se, low_pct=100 * max(0, p - critical * se),
                             high_pct=100 * min(1, p + critical * se),
                             missing_test_pct=100 * (1 - response_share),
                             all_missing_no_pct=100 * p * response_share,
                             all_missing_yes_pct=100 * (p * response_share + 1 - response_share)))
        difference = point["Has a provider"] - point["No provider"]
        se, se_zero = np.sqrt(variances(influence["Has a provider"] - influence["No provider"]))
        sensitivity.append(dict(age=age, quantity="Provider gap", se_pp=100 * se,
                                se_zero_singletons_pp=100 * se_zero))
        contrasts.append(dict(age=age, difference_pp=100 * difference, se_pp=100 * se,
                              low_pp=100 * (difference - critical * se),
                              high_pp=100 * (difference + critical * se)))

    # Separate SQL calculation checks both unweighted counts and weighted denominators.
    records = df
    with duckdb.connect() as db:
        db.register("records", records)
        sql = db.execute((ROOT / "analysis" / "point_check.sql").read_text()).df()
    estimates = pd.DataFrame(rows)
    check = estimates.merge(sql, on=["age", "provider"], validate="one_to_one")
    require(len(check) == len(estimates) == len(sql) and estimates.n.sum() == eligible.sum(),
            "SQL and Python domains do not reconcile")
    np.testing.assert_array_equal(check.n, check.sql_n)
    np.testing.assert_array_equal(check.tested_n, check.sql_yes)
    np.testing.assert_allclose(check.weighted_pct, check.sql_pct, atol=1e-10, rtol=0)

    audit = dict(texas_records=len(df), age_18_64=int(adult.sum()),
                 unknown_age=int(df.age_code.isna().sum() + df.age_code.eq(14).sum()),
                 no_valid_provider=int((adult & ~known_provider).sum()),
                 no_valid_test=int((adult & ~known_test).sum()),
                 complete_cases=int(eligible.sum()), strata=int(len(units.levels[0])),
                 psus=len(units), design_df=degrees, archive_sha256=SHA256,
                 singleton_strata=int(df.groupby("stratum").psu.nunique().eq(1).sum()),
                 complete_case_weight_share=float(df.loc[eligible, "weight"].sum()
                                                  / df.loc[adult, "weight"].sum()),
                 sql_max_abs_difference_pp=float((check.weighted_pct - check.sql_pct).abs().max()))
    return estimates, pd.DataFrame(contrasts), pd.DataFrame(sensitivity), audit


def plot(estimates, contrasts):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.spines.left": False, "text.color": "#152A39"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5.5), sharey=True,
                                      gridspec_kw={"width_ratios": [1.5, 1]})
    fig.patch.set_facecolor("#f7f9fa")
    for ax in (left, right):
        ax.set_facecolor("#f7f9fa")
        ax.spines["bottom"].set_color("#b6c3cb")
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dae3e8")
        ax.tick_params(axis="y", length=0)
    y = np.arange(len(AGES))
    for (provider, color, marker, offset) in zip(PROVIDERS, ["#136f73", "#aa4e21"],
                                                 ["o", "D"], [-0.14, 0.14]):
        sub = estimates.loc[estimates.provider.eq(provider)]
        left.errorbar(sub.weighted_pct, y + offset,
                      xerr=[sub.weighted_pct - sub.low_pct, sub.high_pct - sub.weighted_pct],
                      fmt=marker, color=color, capsize=4, label=provider)
    left.set_yticks(y, list(AGES))
    left.set_ylim(2.48, -0.48)
    left.set_xlim(0, 70)
    left.set_xlabel("Adults who report ever testing (%)")
    left.legend(loc="upper center", bbox_to_anchor=(0.52, 1.16), frameon=False, ncol=2)
    right.axvline(0, color="#607582", linestyle="--", linewidth=1.2)
    right.errorbar(contrasts.difference_pp, y,
                   xerr=[contrasts.difference_pp - contrasts.low_pp,
                         contrasts.high_pp - contrasts.difference_pp],
                   fmt="s", color="#344b75", capsize=4)
    right.set_title("Provider gap", loc="left", pad=17, fontsize=12, fontweight="bold")
    right.set_xlabel("Has provider minus no provider (percentage points)")
    fig.text(0.09, 0.92, "Who reports ever getting an HIV test in Texas?",
             fontsize=23, fontweight="bold")
    fig.text(0.09, 0.86, "2025 BRFSS  |  Texas adults aged 18–64 by age and personal provider status",
             fontsize=12, color="#415d6d")
    fig.text(0.09, 0.075, "Dots show survey-weighted estimates. Lines show pointwise 95% design-based confidence intervals.",
             color="#415d6d", fontsize=9)
    fig.subplots_adjust(left=0.09, right=0.96, top=0.72, bottom=0.23, wspace=0.25)
    fig.savefig(OUT / "texas_hiv_testing.png", dpi=180, metadata={"Software": "Matplotlib"})
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    estimates, contrasts, sensitivity, audit = estimate(read_texas(acquire()))
    estimates.to_csv(OUT / "estimates.csv", index=False, float_format="%.6f")
    contrasts.to_csv(OUT / "contrasts.csv", index=False, float_format="%.6f")
    sensitivity.to_csv(OUT / "singleton_sensitivity.csv", index=False, float_format="%.6f")
    (OUT / "quality.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    plot(estimates, contrasts)
    print(f"Validated {len(estimates)} survey domains and {len(contrasts)} contrasts.")


if __name__ == "__main__":
    main()
