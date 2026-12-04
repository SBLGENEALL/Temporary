"""Usage: python pdna_mfi.py pdna_input.xlsx"""
from itertools import permutations
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

DAYS = ["D4", "D7", "D11", "D15", "D19"]
IDS = ["construct", "method", "prep_id", "pool_id"]
INPUTS = ["ND_ng_uL", "Qubit_ng_uL", "DNA_uL"]
PRED = INPUTS[:2] + ["ND_ng", "Qubit_ng", "Qubit_over_ND"]


def holm(values):
    p = pd.Series(values, dtype=float)
    ordered = p.dropna().sort_values()
    # Missing tests remain part of the planned family.
    p.loc[ordered.index] = np.minimum(1, np.maximum.accumulate(
        ordered.to_numpy() * (len(p) - np.arange(len(ordered)))))
    return p


def contrast(a, b, paired):
    if paired:
        matched = pd.concat([a, b], axis=1).dropna()
        a, b = matched.iloc[:, 0], matched.iloc[:, 1]
    else:
        a, b = a.dropna(), b.dropna()
    result = dict(n_A=len(a), n_B=len(b), fold_A_over_B=np.nan,
                  CI95_low=np.nan, CI95_high=np.nan, p=np.nan)
    if min(len(a), len(b)) == 0:
        return result
    diff = a.mean() - b.mean()
    result["fold_A_over_B"] = 2 ** diff
    if min(len(a), len(b)) < 2:
        return result
    if paired:
        se, df = (a-b).sem(), len(a)-1
    else:
        va, vb = a.var()/len(a), b.var()/len(b)
        se = np.sqrt(va+vb)
        if se == 0:
            return result
        df = (va+vb)**2 / (va**2/(len(a)-1) + vb**2/(len(b)-1))
    if se > 0:
        half = stats.t.ppf(.975, df) * se
        result.update(CI95_low=2**(diff-half), CI95_high=2**(diff+half),
                      p=2*stats.t.sf(abs(diff/se), df))
    return result


def rank_test(x, y):
    """Two-sided Spearman permutation test at the construct level."""
    if len(x) < 3 or np.ptp(x) < 1e-12 or np.ptp(y) < 1e-12:
        return np.nan, np.nan, "insufficient pairs or constant ranks"
    rx, ry = (stats.rankdata(v) for v in (x, y))
    rx -= rx.mean()
    ry -= ry.mean()
    observed = rx @ ry
    rho = observed / (np.linalg.norm(rx) * np.linalg.norm(ry))
    if len(x) <= 8:
        scores = np.array(list(permutations(ry))) @ rx
        p = np.mean(np.abs(scores) >= abs(observed) - 1e-10)
        return rho, p, "exact permutation"
    rng = np.random.default_rng(2026)
    hits = sum(abs(rx @ rng.permutation(ry)) >= abs(observed) - 1e-10
               for _ in range(9999))
    return rho, (1 + hits) / 10000, "Monte Carlo permutation"


def paired_qubit(log):
    details, results = [], []
    for predictor in ["Qubit_ng", "Qubit_ng_uL"]:
        for day in ["overall", *DAYS]:
            # Use the same pools for this predictor and outcome.
            cols = [predictor, day]
            subset = log.dropna(subset=cols).copy()
            subset[predictor] = np.log2(subset[predictor])
            by_prep = subset.groupby(["construct", "method", "prep_id"])[cols].mean()
            means = by_prep.groupby(["construct", "method"]).mean()
            wide = means.unstack("method")
            index = pd.MultiIndex.from_product([cols, ["MIDI", "mini"]])
            wide = wide.reindex(columns=index).dropna()
            x = wide[predictor]["MIDI"] - wide[predictor]["mini"]
            y = wide[day]["MIDI"] - wide[day]["mini"]
            for cid in wide.index:
                details.append(dict(construct=cid, day=day, predictor=predictor,
                                    Qubit_MIDI_over_mini=2**x[cid], MFI_MIDI_over_mini=2**y[cid]))
            rho, p, test = rank_test(x.to_numpy(), y.to_numpy())
            results.append(dict(day=day, predictor=predictor, n_pairs=len(x),
                                rho=rho, p=p, test=test))
    summary = pd.DataFrame(results)
    days = summary.day != "overall"
    summary.loc[days, "p_Holm_days"] = summary[days].groupby("predictor").p.transform(holm)
    return summary, pd.DataFrame(details, columns=["construct", "day", "predictor",
                                                   "Qubit_MIDI_over_mini", "MFI_MIDI_over_mini"])


def analyze(path):
    data = pd.read_excel(path, sheet_name="Input", dtype={k: str for k in IDS})
    data = data.dropna(how="all", subset=DAYS + INPUTS).copy()
    if data.empty or data[IDS].isna().any().any():
        raise ValueError("입력값 또는 construct/method/prep_id/pool_id를 확인하세요.")
    for k in IDS:
        data[k] = data[k].str.strip()
    if (data[IDS] == "").any().any() or data.pool_id.duplicated().any():
        raise ValueError("ID 공백 또는 pool_id 중복을 확인하세요.")
    for c in DAYS + INPUTS:
        data[c] = pd.to_numeric(data[c], errors="raise")
        vals = data[c].dropna()
        if (vals <= 0).any() or not np.isfinite(vals).all():
            raise ValueError(f"{c}에는 양수 또는 빈칸을 입력하세요.")
    if data[DAYS].isna().all(axis=1).any():
        raise ValueError("입력한 각 pool에는 MFI가 하나 이상 필요합니다.")
    if data.groupby("prep_id")[["construct","method",*INPUTS[:2]]].nunique(dropna=False).gt(1).any().any():
        raise ValueError("같은 prep_id의 construct, method, 농도는 일치해야 합니다.")
    if set(data.method) != {"MIDI","mini"}:
        raise ValueError("method는 MIDI와 mini로 입력하세요.")
    sets = [set(data.loc[data.method == m,"construct"]) for m in ["MIDI","mini"]]
    paired = sets[0] == sets[1]
    if not paired and sets[0] & sets[1]:
        raise ValueError("일부만 짝지어진 설계입니다. construct ID와 분석 설계를 확인하세요.")
    for c, name in zip(INPUTS[:2], PRED[2:4]):
        data[name] = data[c] * data.DNA_uL
    data["Qubit_over_ND"] = data.Qubit_ng_uL / data.ND_ng_uL
    log = data.copy()
    log[DAYS] = np.log2(log[DAYS])
    log["overall"] = log[DAYS].mean(axis=1, skipna=False)
    for day in DAYS[1:]:
        log[day+"_vs_D4"] = log[day] - log.D4
    # Give preps equal weight within constructs, pools equal weight within preps.
    prep = log.groupby(["method","construct","prep_id"]).mean(numeric_only=True)
    unit = prep.groupby(["method","construct"]).mean()
    a, b = [unit.xs(m) for m in ["MIDI","mini"]]
    methods = pd.DataFrame([dict(day=d, test="paired" if paired else "Welch",
                                 **contrast(a[d], b[d], paired)) for d in ["overall",*DAYS]])
    methods.loc[1:, "p_Holm_days"] = holm(methods.p.iloc[1:])
    time = []
    for m, frame in [("MIDI",a),("mini",b)]:
        for d in DAYS[1:]:
            delta = frame[d+"_vs_D4"]
            time.append(dict(method=m, comparison=d+"/D4",
                             **contrast(delta, delta*0, True)))
    time = pd.DataFrame(time)
    time["p_Holm_8"] = holm(time.p)
    corr = []
    # Complete cases shared by both instruments for each comparison.
    for scope, frame in [("all",unit),("MIDI",a),("mini",b)]:
        for day in ["overall",*DAYS]:
            for family in [PRED[:2],PRED[2:4],PRED[4:]]:
                subset = frame[[*family,day]].dropna()
                for x in family:
                    rho = np.nan
                    if len(subset) >= 3 and subset[x].nunique() > 1 and subset[day].nunique() > 1:
                        if not np.allclose(subset[x], subset[x].iloc[0], rtol=1e-10, atol=0):
                            rho = stats.spearmanr(subset[x], subset[day]).statistic
                    corr.append(dict(group=scope,day=day,predictor=x,n=len(subset),rho=rho))
    out = Path(path).with_name(Path(path).stem+"_results.xlsx")
    with pd.ExcelWriter(out) as w:
        if paired:
            summary, pairs = paired_qubit(log)
            summary.to_excel(w, sheet_name="Paired_Qubit", index=False)
            pairs.to_excel(w, sheet_name="Paired_ratios", index=False)
        for name, table in [("Method",methods),("Day_vs_D4",time),("Spearman",pd.DataFrame(corr)),
                            ("Per_pool",data),("Construct_log2MFI",unit.reset_index())]:
            table.to_excel(w,sheet_name=name,index=False)
    print(out)


if __name__ == "__main__":
    analyze(sys.argv[1] if len(sys.argv)>1 else "pdna_input.xlsx")
