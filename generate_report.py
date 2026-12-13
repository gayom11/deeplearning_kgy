"""
Solar Pro4 API로 skill 폴더를 읽어 보고서 본문을 생성하고, python-docx로 report/final.docx를 작성한다.

원칙 (skill/screening-report/SKILL.md와 동일):
  - 본문에 들어가는 모든 수치는 experiment/ 아래 CSV에서 읽어 프롬프트에 주입한다.
    모델이 숫자를 새로 만들지 않도록, 숫자가 필요한 섹션은 표를 통째로 넘긴다.
  - 각 모델의 결과를 하나의 점수로 임의 통합하지 않는다. 개별 기준 통과 방식으로 서술한다.
  - counts.csv / audit.csv / final_candidates.csv의 수가 어긋나면 생성하지 않고 중단한다.

사용법:
  set SOLAR_API_KEY=<your_key>
  python generate_report.py
"""
import os
import sys
import json
import time
import requests
import pandas as pd
from docx import Document
from docx.shared import Inches, Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

API_URL = "https://api.upstage.ai/v1/chat/completions"
MODEL = "solar-pro4"

PROJECT_DIR = os.path.dirname(os.path.abspath(__file__))
SKILL_DIR = os.path.join(PROJECT_DIR, "skill")
EXPERIMENT_DIR = os.path.join(PROJECT_DIR, "experiment")
FIGURES_DIR = os.path.join(EXPERIMENT_DIR, "figures")
FINAL_DIR = os.path.join(EXPERIMENT_DIR, "05_final_candidates")
REPORT_DIR = os.path.join(PROJECT_DIR, "report")

BODY_FONT = "맑은 고딕"
BODY_SIZE = Pt(11)          # 과제 요구사항: 본문 11pt 고정


# ----------------------------------------------------------------------------
# 1. 실측 데이터 로드 및 정합성 검증
# ----------------------------------------------------------------------------

def load_facts():
    """experiment/ 아래 CSV에서 보고서에 인용할 수치를 모두 읽는다."""
    facts = {}

    counts = pd.read_csv(os.path.join(EXPERIMENT_DIR, "counts.csv"))
    if "type" not in counts.columns:
        counts["type"] = "sequential"
    facts["counts"] = counts

    metrics_path = os.path.join(EXPERIMENT_DIR, "metrics.csv")
    if os.path.exists(metrics_path):
        metrics = pd.read_csv(metrics_path)
        # 3250.0 처럼 보이지 않도록 원래 표기대로 되돌린다
        metrics["value"] = [v if isinstance(v, str) else f"{v:g}" for v in metrics["value"]]
        facts["metrics"] = metrics
    else:
        facts["metrics"] = pd.DataFrame()

    facts["final"] = pd.read_csv(os.path.join(FINAL_DIR, "final_candidates.csv"))

    audit_path = os.path.join(EXPERIMENT_DIR, "audit.csv")
    facts["audit"] = pd.read_csv(audit_path) if os.path.exists(audit_path) else pd.DataFrame()
    return facts


def verify_consistency(facts):
    """SKILL.md의 중단 조건: counts / audit / final_candidates의 수가 일치해야 한다."""
    counts, audit, final = facts["counts"], facts["audit"], facts["final"]
    seq = counts[counts["type"] == "sequential"]
    if seq.empty:
        return False, "counts.csv에 sequential 단계가 없습니다."

    n_counts = int(seq.iloc[-1]["n"])
    n_final = len(final)
    if n_counts != n_final:
        return False, (f"counts.csv 마지막 순차 단계({n_counts})와 "
                       f"final_candidates.csv({n_final})의 수가 다릅니다.")

    if not audit.empty and "status" in audit.columns:
        n_audit = int((audit["status"] == "FINAL_CANDIDATE").sum())
        if n_audit != n_final:
            return False, (f"audit.csv FINAL_CANDIDATE({n_audit})와 "
                           f"final_candidates.csv({n_final})의 수가 다릅니다.")

    return True, f"정합성 확인: 최종 후보 {n_final}개 (counts / audit / final_candidates 일치)"


def md_table(df, headers=None):
    """DataFrame → 마크다운 표 문자열 (프롬프트 주입용)"""
    cols = list(df.columns)
    head = headers or cols
    lines = ["| " + " | ".join(str(h) for h in head) + " |",
             "|" + "|".join(["---"] * len(head)) + "|"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(lines)


def fact_block(facts):
    """모든 섹션 프롬프트 앞에 공통으로 붙는 '확정 수치' 블록"""
    counts = facts["counts"]
    seq = counts[counts["type"] == "sequential"]
    par = counts[counts["type"] == "parallel"]

    parts = ["## 확정 수치 (experiment/ 실측값 — 이 값만 사용할 것)", ""]
    parts.append("### 순차 축소 단계 (앞 단계의 출력이 다음 단계의 입력)")
    parts.append(md_table(seq[["stage", "n"]], ["단계", "화합물 수"]))
    parts.append("")
    if not par.empty:
        parts.append("### 병렬 독립 판정 기준 (ADMET 상위 300개에 동시 적용, 포함관계 아님)")
        parts.append(md_table(par[["stage", "n"]], ["기준", "통과 수"]))
        parts.append("")
        parts.append("주의: 병렬 기준의 수는 서로 포함관계가 아니므로 순차 funnel처럼 서술하지 말 것. "
                     "Bemis-Murcko 골격 선별은 ChemBERTa 입력으로 사용하지 않은 별도 다양성 분석임.")
        parts.append("")

    if not facts["metrics"].empty:
        parts.append("### 모델 성능 지표")
        parts.append(md_table(facts["metrics"][["key", "value", "note"]], ["항목", "값", "설명"]))
        parts.append("")
    return "\n".join(parts)


def candidates_table(facts):
    """final_candidates.csv의 실제 컬럼으로 최종 후보 표 생성"""
    df = facts["final"]
    col_map = [
        ("molecule_chembl_id", "ChEMBL ID", None),
        ("predicted_active_prob", "ChemBERTa 활성확률", 3),
        ("pred_pIC50", "예측 pIC50", 2),
        ("pred_logS", "예측 logS", 2),
        ("CNNaffinity", "CNN affinity (pKd)", 2),
        ("minimizedAffinity", "Vina (kcal/mol)", 2),
        ("max_sim_to_drugs", "기존약물 Tanimoto", 2),
        ("MW", "MW", 1),
        ("logP", "logP", 2),
    ]
    available = [(c, h, d) for c, h, d in col_map if c in df.columns]
    out = pd.DataFrame({
        h: (df[c] if d is None else df[c].astype(float).round(d))
        for c, h, d in available
    })
    return md_table(out)


# ----------------------------------------------------------------------------
# 2. Solar Pro4 호출
# ----------------------------------------------------------------------------

SYSTEM = """당신은 약학/신약개발 분야의 학술 보고서를 작성하는 전문가입니다.
규칙:
- 한국어로 작성
- 학술 보고서 문체 ("~하였다", "~이다")
- 간결하게 서술, 한 문단 최대 3줄
- 불필요한 수식어, 반복 설명 금지
- 글은 최소화하고 표와 그림 참조를 적극 활용
- AI 특유의 과잉 설명 하지 말 것
- 숫자는 반드시 제공된 '확정 수치'에서만 가져올 것. 제공되지 않은 수치는 쓰지 말 것
- 지시된 분량을 절대 초과하지 말 것"""


def call_solar(api_key, system_prompt, user_prompt, max_tokens=1200):
    headers = {"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"}
    payload = {
        "model": MODEL,
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_prompt},
        ],
        "max_tokens": max_tokens,
        "temperature": 0.3,
    }
    for attempt in range(3):
        try:
            resp = requests.post(API_URL, headers=headers, json=payload, timeout=120)
            resp.raise_for_status()
            return resp.json()["choices"][0]["message"]["content"].strip()
        except Exception as e:
            print(f"  API error (attempt {attempt+1}): {e}")
            time.sleep(5)
    return None


def read_skills():
    content = {}
    skill_path = os.path.join(SKILL_DIR, "screening-report", "SKILL.md")
    if os.path.exists(skill_path):
        with open(skill_path, "r", encoding="utf-8") as fh:
            content["SKILL.md"] = fh.read()
    else:
        for f in sorted(os.listdir(SKILL_DIR)):
            if f.endswith(".md"):
                with open(os.path.join(SKILL_DIR, f), "r", encoding="utf-8") as fh:
                    content[f] = fh.read()
    return content


def build_prompts(facts):
    """섹션별 (제목, 지시문, max_tokens)"""
    return {
        "intro": ("1. 서론",
                  "흑색종(cutaneous melanoma)과 BRAF V600E 돌연변이 개요, 타겟 선정 근거. "
                  "SKILL.md의 Open Targets 점수(BRAF 0.701 vs CDKN2A 0.787)와 CDKN2A 배제 이유를 포함. "
                  "기존 FDA 승인 BRAF 억제제 표(약물/세대/작용기전/승인연도)를 넣을 것. "
                  "분량: 본문 7줄 + 표 1개.", 1200),

        "target": ("2. 타겟 단백질 정보",
                   "BRAF(UniProt P15056, ChEMBL CHEMBL5145)의 기능과 RAS/MAPK 경로에서의 역할. "
                   "도킹 구조로 PDB 3OG7(V600E mutant, 2.45 Å, +Vemurafenib)을 선정한 근거를 "
                   "wild-type 구조와 대비하여 설명. 분량: 본문 5줄 + 표 1개.", 1000),

        "pipeline": ("3. Virtual Screening 파이프라인",
                     "fig10 참조. 순차 축소 단계와 병렬 판정 기준을 '구분하여' 서술할 것. "
                     "학습 데이터(BRAF 활성 데이터)와 스크리닝 라이브러리(BRAF 미검증 화합물)가 "
                     "분리되어 있다는 점을 명시. 확정 수치의 두 표를 각각 표로 옮길 것. "
                     "분량: 본문 8줄 + 표 2개.", 1400),

        "models": ("4. 모델 선정",
                   "SKILL.md의 모델 표(7종)를 그대로 표로 작성(모델/유형/입력/출력/판정기준). "
                   "CPU + Docker 환경 제약을 고려한 선정 근거를 2줄로 요약. "
                   "SKILL.md '시도와 실패' 4건을 표 또는 번호 목록으로 간단히 기록. "
                   "GNN pIC50 모델은 Chemprop MPNN이 아니라 Morgan fingerprint + "
                   "GradientBoosting 회귀로 구현했음을 명시할 것. 분량: 표 2개 + 본문 4줄.", 1600),

        "results_preprocess": ("5.1 전처리 및 골격 다양성",
                               "fig01, fig01b 참조. Lipinski Ro5(1회 위반 허용) + PAINS 필터 결과를 "
                               "확정 수치로 서술. Bemis-Murcko 골격 선별은 화학 공간 다양성 분석으로 "
                               "수행했으며 ChemBERTa 입력으로는 사용하지 않았음을 1줄로 명시. 분량: 4줄.", 700),

        "results_chemberta": ("5.2 ChemBERTa 활성 분류 모델",
                              "fig02 참조. 학습 데이터 구성(Active/Inactive 수), PCA 설명분산, "
                              "5-fold CV ROC-AUC를 확정 수치로 인용. Out-of-fold 예측으로 누수를 "
                              "방지했음을 명시. Inactive가 Active보다 훨씬 적은 불균형이 성능 해석의 "
                              "한계라는 점을 1줄 덧붙일 것. 분량: 5줄.", 800),

        "results_screening": ("5.3 Virtual Screening 결과",
                              "fig03 참조. 스크리닝 라이브러리 규모와 상위 1,000개 선별 시 "
                              "활성 확률 하한을 확정 수치로 인용. 분량: 4줄.", 700),

        "results_admet": ("5.4 ADMET 프로파일",
                          "fig04, fig05, fig06 참조. ADMET-AI 16속성 평가 결과. HIA/AMES/hERG/DILI "
                          "평균을 확정 수치로 인용. 항암제이므로 BBB 투과는 필수 요건이 아님을 1줄. "
                          "분량: 5줄.", 800),

        "results_physchem": ("5.5 용해도 및 타겟 활성 예측",
                             "fig_solubility, fig_gnn_activity 참조. ESOL 학습 MLP의 logS 예측과 "
                             "Morgan FP + GradientBoosting 기반 pIC50 회귀 결과를 서술. "
                             "두 기준(logS ≥ -4, pIC50 ≥ 6.0)의 통과 수는 확정 수치의 병렬 기준 표에서 "
                             "인용할 것. 분량: 5줄.", 800),

        "results_docking": ("5.6 GNINA 도킹",
                            "fig07 참조. PDB 3OG7 수용체, Vemurafenib(리간드 032) autobox 기준으로 "
                            "도킹했음을 명시. CNN affinity 범위/평균과 Vina 최솟값을 확정 수치로 인용. "
                            "분량: 5줄.", 800),

        "results_generation": ("5.7 SELFIES 기반 분자 생성",
                               "fig11, fig12 참조. 최종 후보 10개를 시드로 SELFIES 토큰 돌연변이를 "
                               "수행하여 생성한 분자 수와 신규성 비율을 확정 수치로 인용. "
                               "GPU가 필요한 REINVENT 대신 학습이 불필요한 SELFIES를 사용했음을 명시. "
                               "생성 분자의 ADMET 점수가 시드보다 낮았고 비정상 구조(긴 사슬, 라디칼)가 "
                               "포함되어 추가 검증이 필요하다는 한계를 1~2줄로 기록. 분량: 5줄.", 800),

        "candidates": ("6. 최종 후보 물질", None, 2200),   # candidates_instruction()으로 채움

        "conclusion": ("7. 결론",
                       "7종 모델을 단일 점수로 통합하지 않고 개별 기준 통과 방식으로 적용한 의의, "
                       "학습 데이터와 스크리닝 라이브러리 분리, CPU + Docker 환경에서 GNINA 도킹 수행. "
                       "한계: 실험 검증 부재, 예측은 실험적 증명이 아님. 향후 과제 1줄. 분량: 6줄.", 800),
    }


def candidates_instruction(facts):
    n = len(facts["final"])
    return (
        f"fig08, fig09 참조. 최종 후보 {n}개는 ChemBERTa 활성확률 ≥ 0.8, 예측 logS ≥ -4, "
        "예측 pIC50 ≥ 6.0, GNINA CNN affinity > 5.0, ADMET 개별 항목(HIA ≥ 0.5, AMES ≤ 0.5)을 "
        "'모두 개별적으로' 통과하고, 기존 BRAF 약물과의 Tanimoto < 0.7인 화합물이다. "
        "가중 합산 점수나 종합 점수는 사용하지 않았으므로 가중치를 언급하지 말 것. "
        "표는 CNN affinity 내림차순이다.\n\n"
        "아래 표의 ChEMBL ID와 숫자를 그대로 사용하고, 숫자를 바꾸거나 새로 만들지 말 것.\n\n"
        + candidates_table(facts) +
        "\n\n상위 2~3개 화합물의 구조적 특징(골격 유형, 치환기)을 2~3줄로 언급할 것. "
        "분량: 본문 6줄 + 위 표 1개."
    )


def generate_sections(api_key, skills, facts):
    full_skill = "\n\n---\n\n".join(f"## {k}\n{v}" for k, v in skills.items())
    facts_text = fact_block(facts)
    prompts = build_prompts(facts)
    prompts["candidates"] = ("6. 최종 후보 물질", candidates_instruction(facts), 2200)

    sections = {}
    for key, (title, instruction, tokens) in prompts.items():
        print(f"Generating: {title}...")
        user = (f'아래 자료를 참고하여 보고서의 "{title}" 섹션을 작성하세요.\n\n'
                f"내용 지시:\n{instruction}\n\n{facts_text}\n\n"
                f"## 참고 skill 자료\n{full_skill}")
        sections[key] = call_solar(api_key, SYSTEM, user, max_tokens=tokens)
    return sections


# ----------------------------------------------------------------------------
# 3. docx 작성
# ----------------------------------------------------------------------------

# (제목, 섹션 키, [(그림 파일, 캡션)])
DOC_CONFIG = [
    ("1. 서론", "intro", []),
    ("2. 타겟 단백질 정보", "target", []),
    ("3. Virtual Screening 파이프라인", "pipeline", [
        ("fig10_pipeline_funnel.png", "파이프라인 단계별 후보 수 (순차 축소 / 병렬 판정)")]),
    ("4. 모델 선정", "models", []),
    ("5.1 전처리 및 골격 다양성", "results_preprocess", [
        ("fig01_preprocessing.png", "전처리 전후 물성 분포 (학습 데이터 vs 스크리닝 라이브러리)"),
        ("fig01b_scaffold_selection.png", "Bemis-Murcko 골격 선별 결과")]),
    ("5.2 ChemBERTa 활성 분류 모델", "results_chemberta", [
        ("fig02_chemberta_training.png", "ChemBERTa 임베딩 기반 활성 분류 모델 학습 결과")]),
    ("5.3 Virtual Screening 결과", "results_screening", [
        ("fig03_screening_results.png", "스크리닝 라이브러리 활성 예측 분포 및 상위 후보 물성")]),
    ("5.4 ADMET 프로파일", "results_admet", [
        ("fig04_admet_heatmap.png", "상위 후보 ADMET 속성 히트맵"),
        ("fig05_admet_radar.png", "상위 5개 후보 ADMET 레이더 차트"),
        ("fig06_admet_distributions.png", "주요 ADMET 속성 분포")]),
    ("5.5 용해도 및 타겟 활성 예측", "results_physchem", [
        ("fig_solubility.png", "ESOL 학습 MLP 기반 logS 예측"),
        ("fig_gnn_activity.png", "Morgan FP + GradientBoosting 기반 pIC50 예측")]),
    ("5.6 GNINA 도킹", "results_docking", [
        ("fig07_docking_results.png", "GNINA 도킹 결과 (CNN affinity, Vina score)")]),
    ("5.7 SELFIES 기반 분자 생성", "results_generation", [
        ("fig11_generated_molecules.png", "생성 분자의 화학 공간 및 신규성 분포"),
        ("fig12_novel_generated.png", "시드 대비 신규성이 높은 생성 분자 구조")]),
    ("6. 최종 후보 물질", "candidates", [
        ("fig08_candidate_structures.png", "최종 후보 화합물 구조"),
        ("fig09_scatter_analysis.png", "최종 후보의 개별 모델 판정 결과")]),
    ("7. 결론", "conclusion", []),
]


def parse_md_table(text):
    rows = []
    for line in text.strip().split("\n"):
        line = line.strip()
        if not line.startswith("|") or "---" in line:
            continue
        cells = [c.strip() for c in line.split("|")[1:-1]]
        if cells:
            rows.append(cells)
    return rows


def add_table(doc, table_data):
    if len(table_data) < 2:
        return
    n_cols = len(table_data[0])
    table = doc.add_table(rows=len(table_data), cols=n_cols)
    table.style = "Light Grid Accent 1"
    table.alignment = WD_ALIGN_PARAGRAPH.CENTER
    for i, row_data in enumerate(table_data):
        for j, cell_text in enumerate(row_data):
            if j >= n_cols:
                continue
            cell = table.cell(i, j)
            cell.text = cell_text
            for p in cell.paragraphs:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                for run in p.runs:
                    run.font.size = Pt(9)
                    run.font.name = BODY_FONT
                    run.bold = (i == 0)


def add_section_text(doc, text):
    if not text:
        return
    table_buf, in_table = [], False
    for line in text.split("\n"):
        s = line.strip()
        if not s:
            if in_table and table_buf:
                add_table(doc, parse_md_table("\n".join(table_buf)))
                table_buf, in_table = [], False
            continue
        if s.startswith("|"):
            in_table = True
            table_buf.append(s)
            continue
        if in_table and table_buf:
            add_table(doc, parse_md_table("\n".join(table_buf)))
            table_buf, in_table = [], False
        if s.startswith("#"):
            continue
        p = doc.add_paragraph()
        for idx, part in enumerate(s.split("**")):
            if not part:
                continue
            run = p.add_run(part)
            run.font.size = BODY_SIZE
            run.font.name = BODY_FONT
            run.bold = (idx % 2 == 1)
    if table_buf:
        add_table(doc, parse_md_table("\n".join(table_buf)))


def add_figure(doc, fig_name, caption, index):
    path = os.path.join(FIGURES_DIR, fig_name)
    if not os.path.exists(path):
        print(f"  WARNING: 그림 없음 — {path}")
        return index
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(path, width=Inches(5.6))

    cap = doc.add_paragraph()
    cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = cap.add_run(f"Figure {index}. {caption}  (experiment/figures/{fig_name})")
    run.font.size = Pt(9)
    run.font.name = BODY_FONT
    run.font.color.rgb = RGBColor(100, 100, 100)
    run.italic = True
    return index + 1


def build_docx(sections, facts):
    os.makedirs(REPORT_DIR, exist_ok=True)
    doc = Document()

    style = doc.styles["Normal"]
    style.font.name = BODY_FONT
    style.font.size = BODY_SIZE
    style.element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)
    for sec in doc.sections:
        sec.top_margin = sec.bottom_margin = Cm(2.2)
        sec.left_margin = sec.right_margin = Cm(2.2)

    # 표지
    for _ in range(6):
        doc.add_paragraph()
    t = doc.add_heading("딥러닝 기반 BRAF V600E 타겟 흑색종\n신약 후보 물질 Virtual Screening", level=0)
    t.alignment = WD_ALIGN_PARAGRAPH.CENTER
    for r in t.runs:
        r.font.size = Pt(20)
        r.font.name = BODY_FONT
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run("\nDeep Learning Final Project\n")
    r.font.size = Pt(13)
    r.font.name = BODY_FONT
    r.font.color.rgb = RGBColor(80, 80, 80)
    doc.add_page_break()

    fig_index = 1
    for heading, key, figs in DOC_CONFIG:
        level = 2 if heading.startswith("5.") else 1
        h = doc.add_heading(heading, level=level)
        for r in h.runs:
            r.font.size = Pt(14) if level == 1 else Pt(12)
            r.font.name = BODY_FONT

        add_section_text(doc, sections.get(key))
        for fig_name, caption in figs:
            fig_index = add_figure(doc, fig_name, caption, fig_index)

    out = os.path.join(REPORT_DIR, "final.docx")
    doc.save(out)
    return out, fig_index - 1


# ----------------------------------------------------------------------------

def main():
    # Windows 콘솔(cp949)에서 '—' 등 출력 시 깨지지 않도록
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass

    api_key = os.environ.get("SOLAR_API_KEY", "")
    if not api_key:
        print("ERROR: SOLAR_API_KEY 환경변수를 설정하세요. (예: set SOLAR_API_KEY=your_key)")
        sys.exit(1)

    print("=" * 56)
    print("Solar Pro4 보고서 생성 — BRAF V600E Virtual Screening")
    print("=" * 56)

    facts = load_facts()
    ok, msg = verify_consistency(facts)
    print(msg)
    if not ok:
        print("중단: experiment/ 산출물의 수가 일치하지 않습니다. 보고서를 생성하지 않습니다.")
        sys.exit(2)

    skills = read_skills()
    if not skills:
        print("중단: skill/screening-report/SKILL.md 를 찾을 수 없습니다.")
        sys.exit(2)
    for name, content in skills.items():
        print(f"  {name}: {len(content)} chars")

    sections = generate_sections(api_key, skills, facts)

    os.makedirs(REPORT_DIR, exist_ok=True)
    with open(os.path.join(REPORT_DIR, "raw_sections.json"), "w", encoding="utf-8") as f:
        json.dump(sections, f, ensure_ascii=False, indent=2)

    failed = [k for k, v in sections.items() if not v]
    for k, v in sections.items():
        print(f"  {k}: {'OK' if v else 'FAILED'} ({len(v) if v else 0} chars)")
    if failed:
        print(f"중단: 생성 실패 섹션 {failed}. API 키/네트워크를 확인하세요.")
        sys.exit(3)

    out, n_figs = build_docx(sections, facts)
    seq = facts["counts"][facts["counts"]["type"] == "sequential"]
    total_chars = sum(len(v) for v in sections.values() if v)

    print(f"\n보고서: {out}")
    print(f"  본문 글자 수: {total_chars:,} / 그림 {n_figs}장 / 본문 {BODY_SIZE.pt:.0f}pt")
    print(f"  counts.csv 마지막 순차 단계: {seq.iloc[-1]['stage']} = {int(seq.iloc[-1]['n'])}")
    print(f"  final_candidates.csv: {len(facts['final'])}개")
    print("완료!")


if __name__ == "__main__":
    main()
