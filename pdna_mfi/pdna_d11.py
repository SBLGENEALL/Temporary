"""D11 analysis. Run alongside pdna_mfi.py: python pdna_d11.py [input.xlsx]"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

from pdna_mfi import holm, rank_test

MEASURES = ["Qubit_ng_uL", "D11"]
KEY = ["construct", "method"]


def ratio_summary(label, ratios):
    delta = np.log2(ratios.to_numpy())
    mean = delta.mean()
    se = stats.sem(delta) if len(delta) > 1 else np.nan
    half = stats.t.ppf(.975, len(delta)-1) * se if se > 0 else np.nan
    p = 2 * stats.t.sf(abs(mean/se), len(delta)-1) if se > 0 else np.nan
    return dict(metric=label, n_pairs=len(delta), ratio=2**mean,
                CI95_low=2**(mean-half), CI95_high=2**(mean+half), p_vs_1=p)


def analyze(path):
    data = pd.read_excel(path, sheet_name="Input", dtype={"construct":str, "prep_id":str, "pool_id":str})
    data = data.dropna(how="all", subset=MEASURES).copy()
    if data.empty or data[KEY + MEASURES].isna().any().any():
        raise ValueError("각 행에 construct, method, Qubit_ng_uL, D11을 모두 입력하세요.")
    for col in KEY:
        data[col] = data[col].astype(str).str.strip()
    if data.construct.eq("").any() or set(data.method) != {"mini", "MIDI"}:
        raise ValueError("construct와 method (MIDI/mini)를 확인하세요.")
    for col in MEASURES:
        data[col] = pd.to_numeric(data[col], errors="raise")
        if not np.isfinite(data[col]).all() or data[col].le(0).any():
            raise ValueError(f"{col}에는 유한한 양수를 입력하세요.")
    if "DNA_uL" in data:
        vol = pd.to_numeric(data.DNA_uL, errors="raise").dropna()
        if vol.nunique() > 1 or vol.le(0).any():
            raise ValueError("이 분석은 모든 TF의 DNA 투입 부피가 같을 때 사용하세요.")
    if data.duplicated(KEY).any():
        ids = ["prep_id","pool_id"]
        if not set(ids).issubset(data) or data[ids].isna().any().any() or data.pool_id.duplicated().any():
            raise ValueError("반복 TF는 기존 양식의 prep_id와 고유 pool_id로 구분하세요.")
        if data.groupby("prep_id")[KEY+["Qubit_ng_uL"]].nunique().gt(1).any().any():
            raise ValueError("같은 prep_id의 샘플 정보와 Qubit 농도를 확인하세요.")
        # Geometric means across pools within prep, then equally weighted preps.
        logged = data.copy()
        logged[MEASURES] = np.log2(data[MEASURES])
        unit = 2**logged.groupby(KEY+["prep_id"])[MEASURES].mean().groupby(KEY).mean()
    else:
        unit = data.set_index(KEY)[MEASURES]
    wide = unit.unstack("method")
    if wide.isna().any().any():
        raise ValueError("각 construct의 MIDI와 mini 측정값을 한 쌍으로 입력하세요.")
    pairs = pd.DataFrame(index=wide.index)
    correlations = []
    def add_correlation(label, x, y):
        rho, p, test = rank_test(x.to_numpy(), y.to_numpy())
        correlations.append(dict(comparison=label, n=len(x), rho=rho, p=p, test=test))
    for method in ["MIDI","mini"]:
        for col in MEASURES:
            pairs[method+"_"+col] = wide[col][method]
        add_correlation(method, wide["Qubit_ng_uL"][method], wide["D11"][method])
    pairs["Qubit_ratio"] = wide["Qubit_ng_uL"]["mini"] / wide["Qubit_ng_uL"]["MIDI"]
    pairs["MFI_ratio"] = wide["D11"]["mini"] / wide["D11"]["MIDI"]
    pairs["MFI_ratio_over_Qubit_ratio"] = pairs.MFI_ratio / pairs.Qubit_ratio
    add_correlation("paired ratios", pairs.Qubit_ratio, pairs.MFI_ratio)
    corr = pd.DataFrame(correlations)
    corr.loc[:1,"p_Holm_2_methods"] = holm(corr.p.iloc[:2])
    summary = pd.DataFrame([ratio_summary(c, pairs[c]) for c in
                            ["MFI_ratio", "Qubit_ratio", "MFI_ratio_over_Qubit_ratio"]])
    out = Path(path).with_name(Path(path).stem+"_D11_results.xlsx")
    with pd.ExcelWriter(out) as writer:
        for name, frame in [("Correlation",corr),("Ratio_summary",summary),("By_construct",pairs.reset_index())]:
            frame.to_excel(writer, sheet_name=name, index=False)
    print(out)


if __name__ == "__main__":
    analyze(sys.argv[1] if len(sys.argv)>1 else "pdna_d11_input.xlsx")
