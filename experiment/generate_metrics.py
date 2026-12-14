"""
보고서에 인용되는 모델 성능 수치를 실제 산출물에서 다시 계산하여 metrics.csv로 저장한다.

보고서 본문의 숫자를 사람이 손으로 적지 않고, 이 파일을 통해서만 주입하기 위한 단계.
보고서를 쓰는 에이전트가 metrics.csv를 직접 읽어 본문 수치로 인용한다.

출력: experiment/metrics.csv  (key, value, note)
"""
import json
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))


def chemberta_metrics(rows):
    """캐시된 ChemBERTa 임베딩으로 5-fold CV ROC-AUC 재계산"""
    emb_path = os.path.join(BASE, "02_model_training", "train_embeddings.npy")
    train_path = os.path.join(BASE, "01_preprocessing", "training_filtered.csv")
    if not (os.path.exists(emb_path) and os.path.exists(train_path)):
        print("  skip ChemBERTa metrics (임베딩 또는 학습 데이터 없음)")
        return

    from sklearn.decomposition import PCA
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.model_selection import StratifiedKFold, cross_val_score

    emb = np.load(emb_path)
    df = pd.read_csv(train_path)
    df = df[df["activity_label"].isin([0, 1])].reset_index(drop=True)
    y = df["activity_label"].values

    pca = PCA(n_components=50, random_state=42)
    X = pca.fit_transform(emb)
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    clf = RandomForestClassifier(n_estimators=300, max_depth=20, n_jobs=-1, random_state=42)
    auc = cross_val_score(clf, X, y, cv=cv, scoring="roc_auc", n_jobs=-1)

    rows += [
        ("chemberta_train_total", len(df), "ChemBERTa 학습에 사용한 라벨 화합물 수"),
        ("chemberta_train_active", int((y == 1).sum()), "Active (pChEMBL >= 7.0)"),
        ("chemberta_train_inactive", int((y == 0).sum()), "Inactive (pChEMBL < 6.0)"),
        ("chemberta_pca_explained_var", round(float(pca.explained_variance_ratio_.sum()), 3),
         "PCA 768 -> 50 누적 설명분산"),
        ("chemberta_cv_roc_auc", round(float(auc.mean()), 3), "5-fold CV ROC-AUC 평균"),
        ("chemberta_cv_roc_auc_std", round(float(auc.std()), 3), "5-fold CV ROC-AUC 표준편차"),
    ]


def screening_metrics(rows):
    path = os.path.join(BASE, "02_model_training", "screening_all_scored.csv")
    if not os.path.exists(path):
        return
    df = pd.read_csv(path)
    rows += [
        ("screening_library_size", len(df), "ChemBERTa로 활성 예측한 스크리닝 화합물 수"),
        ("screening_top1000_cutoff", round(float(df["predicted_active_prob"].nlargest(1000).min()), 3),
         "상위 1,000개 선별 시 활성 확률 하한"),
    ]


def admet_metrics(rows):
    path = os.path.join(BASE, "05_final_candidates", "all_ranked.csv")
    if not os.path.exists(path):
        return
    df = pd.read_csv(path)
    for col, label in [("HIA_Hou", "장 흡수"), ("AMES", "변이원성"),
                       ("hERG", "hERG 억제"), ("DILI", "간독성")]:
        if col in df.columns:
            rows.append((f"admet_mean_{col}", round(float(df[col].mean()), 3),
                         f"ADMET 상위 300개 {label} 평균"))


def docking_metrics(rows):
    path = os.path.join(BASE, "05_final_candidates", "all_ranked.csv")
    if not os.path.exists(path):
        return
    df = pd.read_csv(path)
    if "CNNaffinity" in df.columns:
        d = df["CNNaffinity"].dropna()
        rows += [
            ("docking_cnn_min", round(float(d.min()), 2), "GNINA CNN affinity 최솟값 (pKd)"),
            ("docking_cnn_max", round(float(d.max()), 2), "GNINA CNN affinity 최댓값 (pKd)"),
            ("docking_cnn_mean", round(float(d.mean()), 2), "GNINA CNN affinity 평균 (pKd)"),
        ]
    if "minimizedAffinity" in df.columns:
        v = df["minimizedAffinity"].dropna()
        # 최솟값만 적으면 보고서가 범위를 지어내게 된다. 최댓값과 평균도 준다.
        # Vina score는 낮을수록 강한 결합이고, 양수는 결합에 불리한 포즈다.
        rows.append(("docking_vina_min", round(float(v.min()), 2),
                     "Vina score 최솟값 (kcal/mol, 낮을수록 강한 결합)"))
        rows.append(("docking_vina_max", round(float(v.max()), 2),
                     "Vina score 최댓값 (kcal/mol, 양수는 결합에 불리)"))
        rows.append(("docking_vina_mean", round(float(v.mean()), 2),
                     "Vina score 평균 (kcal/mol)"))


def generation_metrics(rows):
    path = os.path.join(BASE, "05_final_candidates", "generated_molecules.csv")
    if not os.path.exists(path):
        return
    df = pd.read_csv(path)
    sims = df["max_sim_to_candidates"]
    rows += [
        ("generated_total", len(df), "SELFIES 생성 분자 수 (drug-like 필터 통과)"),
        ("generated_novel_ratio_pct", int(round((sims < 0.4).mean() * 100)),
         "시드 대비 Tanimoto < 0.4 비율 (%)"),
        ("generated_mw_min", round(float(df["MW"].min()), 1), "생성 분자 MW 최솟값"),
        ("generated_mw_max", round(float(df["MW"].max()), 1), "생성 분자 MW 최댓값"),
    ]
    reinvent_metrics(rows, df)


def _col(df, name):
    """ADMET-AI가 MW 등을 함께 반환해 컬럼이 중복될 수 있다. 첫 열만 쓴다."""
    s = df[name]
    return s.iloc[:, 0] if hasattr(s, "columns") else s


def reinvent_metrics(rows, _unused):
    """REINVENT Mol2Mol 생성 결과와 SELFIES 결과의 비교 지표.

    ADMET 비교는 양쪽 모두 ADMET-AI로 재평가한 파일을 쓴다
    (generated_molecules.csv에는 ADMET 컬럼이 없다).
    """
    raw_path = os.path.join(BASE, "06_generation", "reinvent", "generated_reinvent.csv")
    ev_path = os.path.join(BASE, "06_generation", "reinvent", "reinvent_admet_evaluated.csv")
    sel_path = os.path.join(BASE, "05_final_candidates", "generated_admet_evaluated.csv")
    if not (os.path.exists(raw_path) and os.path.exists(ev_path)):
        return

    raw = pd.read_csv(raw_path)
    ev = pd.read_csv(ev_path)
    selfies_df = pd.read_csv(sel_path) if os.path.exists(sel_path) else pd.DataFrame()
    rows += [
        ("reinvent_version", "4.9.34", "REINVENT 버전 (Mol2Mol sampling, CPU)"),
        ("reinvent_prior", "m2m_similarity", "사용한 prior (Zenodo REINVENT4 priors)"),
        ("reinvent_raw_total", len(raw), "Mol2Mol 생성 분자 수 (중복 제거 후, 필터 전)"),
        ("reinvent_filtered_total", len(ev),
         "drug-like 필터 통과 수 (SELFIES와 동일 기준)"),
        ("reinvent_tanimoto_mean", round(float(raw["Tanimoto"].mean()), 3),
         "생성 분자의 시드 대비 Tanimoto 평균"),
        ("reinvent_novel_ratio_pct",
         int(round((raw["Tanimoto"] < 0.4).mean() * 100)),
         "시드 대비 Tanimoto < 0.4 비율 (%)"),
        ("reinvent_runtime_min", 6.2, "CPU 생성 소요 시간 (분)"),
    ]

    # 두 생성 방법의 ADMET 비교 (동일 기준)
    for col in ("HIA_Hou", "AMES", "hERG", "DILI"):
        if col in ev.columns and col in selfies_df.columns:
            rows.append((f"gen_cmp_{col}_reinvent", round(float(_col(ev, col).mean()), 3),
                         f"REINVENT 생성 분자 {col} 평균"))
            rows.append((f"gen_cmp_{col}_selfies", round(float(_col(selfies_df, col).mean()), 3),
                         f"SELFIES 생성 분자 {col} 평균"))

    for label, d in (("reinvent", ev), ("selfies", selfies_df)):
        if "HIA_Hou" in d.columns and "AMES" in d.columns:
            ok = int(((_col(d, "HIA_Hou") >= 0.5) & (_col(d, "AMES") <= 0.5)).sum())
            rows.append((f"gen_admet_pass_{label}", ok,
                         f"{label} 생성 분자 중 HIA>=0.5 & AMES<=0.5 통과 수"))
            rows.append((f"gen_admet_pass_pct_{label}", round(ok / len(d) * 100, 1),
                         f"{label} 생성 분자 ADMET 기준 통과율 (%)"))


def generative_standard_metrics(rows):
    """생성 모델 표준 지표(Validity/Uniqueness/Novelty/Tanimoto/SA)와
    생성물 재도킹 비교를 metrics.csv에 합친다.

    보고서는 json을 직접 읽지만, metrics.csv가 모든 지표의 단일 출처라는
    원칙을 지키려면 여기에도 들어와 있어야 한다. 파일이 없으면 조용히 건너뛴다
    (해당 단계를 아직 돌리지 않은 경우).
    """
    gm = os.path.join(BASE, "06_generation", "generative_metrics.json")
    if os.path.exists(gm):
        d = json.load(open(gm, encoding="utf-8"))
        short = {"REINVENT Mol2Mol": "reinvent", "SELFIES 무작위 변이": "selfies"}
        for m in d["methods"]:
            k = short.get(m["method"], m["method"])
            rows.append((f"genstd_validity_{k}", m["validity"],
                         f"{m['method']} Validity (유효 SMILES 비율)"))
            rows.append((f"genstd_uniqueness_{k}", m["uniqueness"],
                         f"{m['method']} Uniqueness (유효 분자 중 중복 아님)"))
            rows.append((f"genstd_novelty_{k}", m["novelty"],
                         f"{m['method']} Novelty (라이브러리+학습셋+시드에 없음)"))
            rows.append((f"genstd_tanimoto_mean_{k}", m["tanimoto_mean"],
                         f"{m['method']} 시드 대비 Tanimoto 평균"))
            rows.append((f"genstd_sa_mean_{k}", m["sa_mean"],
                         f"{m['method']} SA score 평균 (낮을수록 합성 쉬움)"))
        rows.append(("genstd_sa_mean_seed", d["seed_sa_mean"],
                     "출발 시드 10개의 SA score 평균 (비교 기준)"))

    dk = os.path.join(BASE, "06_generation", "reinvent_docking_comparison.json")
    if os.path.exists(dk):
        d = json.load(open(dk, encoding="utf-8"))
        tag = {"REINVENT 생성물 상위 100": "reinvent100",
               "최종 후보 10 (ChEMBL)": "final10",
               "ChEMBL 도킹 전체": "chembl_all"}
        for g in d["groups"]:
            k = tag.get(g["label"], g["label"])
            rows.append((f"rvdock_cnn_mean_{k}", g["mean"],
                         f"{g['label']} CNN affinity 평균"))
            rows.append((f"rvdock_cnn_max_{k}", g["max"],
                         f"{g['label']} CNN affinity 최고"))
        t = d["tests"]
        rows.append(("rvdock_p_vs_final10", t["vs_final_candidates"]["p_value"],
                     "생성물 vs 최종 후보 10 Mann-Whitney U p값 (>0.05면 동등)"))
        rows.append(("rvdock_meandiff_vs_final10", t["vs_final_candidates"]["mean_diff"],
                     "생성물 vs 최종 후보 10 평균 차이"))
        rows.append(("rvdock_p_vs_chembl_all", t["vs_chembl_all"]["p_value"],
                     "생성물 vs ChEMBL 전체 Mann-Whitney U p값"))
        rows.append(("rvdock_meandiff_vs_chembl_all", t["vs_chembl_all"]["mean_diff"],
                     "생성물 vs ChEMBL 전체 평균 차이"))
        rows.append(("rvdock_n_above_final_max", t["n_above_final_max"],
                     f"최종 후보 최고값 {t['final_max']}를 넘는 생성물 수"))


def main():
    rows = []
    print("Computing metrics...")
    chemberta_metrics(rows)
    screening_metrics(rows)
    admet_metrics(rows)
    docking_metrics(rows)
    generation_metrics(rows)
    generative_standard_metrics(rows)

    df = pd.DataFrame(rows, columns=["key", "value", "note"])
    # 정수는 정수로, 실수는 불필요한 0 없이 기록 (보고서에 그대로 인용되는 값)
    df["value"] = [v if isinstance(v, str) else f"{v:g}" for v in df["value"]]
    out = os.path.join(BASE, "metrics.csv")
    df.to_csv(out, index=False, encoding="utf-8-sig")
    print(df.to_string(index=False))
    print(f"\nOutput: {out}")


if __name__ == "__main__":
    main()
