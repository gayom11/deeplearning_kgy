#!/usr/bin/env python
"""report.md(마크다운 일부)를 report.docx 로 바꾼다. python-docx 가 필요하다: pip install python-docx

지원하는 문법
  # 제목        ## 절        ### 소절
  문단(빈 줄로 구분)        - 목록        1. 번호 목록
  | 파이프 | 표 |           ![그림 캡션](경로){width=13}     (width 는 cm, 생략하면 13)
  **굵게**   `코드`
  그림은 너비 14cm, 높이 8cm 안으로 자동으로 줄인다.
  <!-- pagebreak --> 는 읽어서 버린다. 쪽을 나누면 앞 쪽 남은 자리가 버려진다.

사용: python md_to_docx.py report/report.md report/report.docx
이미지 경로는 report.md 가 있는 폴더를 기준으로 읽는다.
"""
import os
import re
import sys
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

FONT = "맑은 고딕"
TEAL = RGBColor(0x00, 0x6D, 0x70)
NAVY = RGBColor(0x16, 0x2B, 0x48)
GRAY = RGBColor(0x47, 0x59, 0x6B)


def set_font(style_or_run, name=FONT):
    style_or_run.font.name = name
    rpr = style_or_run.element.get_or_add_rPr() if hasattr(style_or_run.element, "get_or_add_rPr") else style_or_run._element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    for attr in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"):
        rfonts.set(qn(attr), name)


def setup(doc):
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21), Cm(29.7)
    sec.left_margin = sec.right_margin = Cm(2.2)
    sec.top_margin = sec.bottom_margin = Cm(1.8)
    normal = doc.styles["Normal"]
    normal.font.size = Pt(11)   # 과제 요구사항: 본문 11pt 고정
    set_font(normal)
    normal.paragraph_format.space_after = Pt(5)
    normal.paragraph_format.line_spacing = 1.15
    for name, size, color in (("Title", 20, NAVY), ("Heading 1", 14, TEAL), ("Heading 2", 11.5, NAVY)):
        st = doc.styles[name]
        st.font.size, st.font.bold = Pt(size), True
        st.font.color.rgb = color
        set_font(st)
        st.paragraph_format.space_before = Pt(14 if name != "Title" else 0)
        st.paragraph_format.space_after = Pt(6)
        st.paragraph_format.keep_with_next = True
    for name in ("List Bullet", "List Number"):
        set_font(doc.styles[name])


def add_runs(par, text, size=None, color=None, bold=None):
    for part in re.split(r"(\*\*[^*]+\*\*|`[^`]+`)", text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**"):
            run, is_bold = par.add_run(part[2:-2]), True
        elif part.startswith("`") and part.endswith("`"):
            run, is_bold = par.add_run(part[1:-1]), False
            set_font(run, "Consolas")
            run._element.get_or_add_rPr().find(qn("w:rFonts")).set(qn("w:eastAsia"), FONT)
        else:
            run, is_bold = par.add_run(part), False
        if is_bold or bold:
            run.bold = True
        if size:
            run.font.size = Pt(size)
        if color is not None:
            run.font.color.rgb = color
    return par


def shade(cell, hex_fill):
    tcpr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), hex_fill)
    tcpr.append(shd)


MAX_FIG_H = 8.0     # cm. 쪽 높이 26.1cm의 31%. 한 쪽에 그림 둘과 본문 여러 줄이 함께 들어간다.
MAX_FIG_W = 14.0    # cm. 본문 너비는 16.6cm지만 꽉 채우면 세로도 같이 커진다.


def fit_width(img_path, want_cm):
    """그림 너비를 정한다. 높이가 MAX_FIG_H를 넘으면 너비를 줄여 맞춘다.

    너비만 지정하면 세로는 원본 비율대로 따라온다. 세로로 긴 그림을 본문
    너비까지 키우면 쪽의 절반을 먹고, 남은 자리에 다음 그림이 들어가지 못해
    통째로 다음 쪽으로 밀린다. 그렇게 생긴 빈 자리가 쪽수를 늘린다.
    내용을 지우지 않고 쪽수를 줄이려면 여기서 막는 편이 확실하다.
    """
    w = min(want_cm, MAX_FIG_W)
    try:
        from PIL import Image
        px_w, px_h = Image.open(img_path).size
    except Exception:
        return w
    ratio = px_h / px_w
    if w * ratio > MAX_FIG_H:
        w = MAX_FIG_H / ratio
    return round(w, 2)


def line_width(text):
    """9pt 기준으로 한 줄의 폭(cm)을 근사한다."""
    total = 0.0
    for ch in text:
        if ord(ch) >= 0x1100:
            total += 0.33
        elif ch in "il.,:;|'!() ":
            total += 0.11
        elif ch.isupper() or ch in "mw@":
            total += 0.21
        else:
            total += 0.17
    return total


def column_widths(rows, total_cm=16.6):
    """내용 길이에 맞춰 열 너비(cm)를 정한다. 가장 긴 낱말은 줄바꿈 없이 들어가게 한다."""
    ideal, minimum = [], []
    for j in range(len(rows[0])):
        want = need = 0.0
        for r in rows:
            for line in re.sub(r"\*\*|`", "", r[j]).split("<br>"):
                want = max(want, line_width(line))
                for token in line.split():
                    need = max(need, min(line_width(token), 3.2))
        ideal.append(want + 0.4)
        minimum.append(need + 0.4)
    if sum(ideal) <= total_cm:
        return [w * total_cm / sum(ideal) for w in ideal]
    if sum(minimum) >= total_cm:
        return [w * total_cm / sum(minimum) for w in minimum]
    extra = total_cm - sum(minimum)
    spare = [max(i - m, 0.0) for i, m in zip(ideal, minimum)]
    return [m + extra * s / sum(spare) for m, s in zip(minimum, spare)]


def add_table(doc, rows):
    header, body = rows[0], rows[1:]
    table = doc.add_table(rows=1, cols=len(header))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    for i, h in enumerate(header):
        cell = table.rows[0].cells[i]
        cell.text = ""
        add_runs(cell.paragraphs[0], h, size=9, bold=True)
        shade(cell, "D9EBEB")
    for r in body:
        cells = table.add_row().cells
        for i, v in enumerate(r):
            cells[i].text = ""
            lines = v.split("<br>")
            for k, line in enumerate(lines):
                par = cells[i].paragraphs[0] if k == 0 else cells[i].add_paragraph()
                add_runs(par, line.strip(), size=9)
    widths = column_widths(rows)
    for j, w in enumerate(widths):
        table.columns[j].width = Cm(w)
    # 행 하나가 쪽 경계에서 반으로 갈리는 것만 막는다. 표 전체를 묶으면
    # 남은 자리에 못 들어간 표가 통째로 다음 쪽으로 밀려 그 쪽 아래가 빈다.
    # 표 11개면 그렇게 버려지는 자리가 여러 쪽이 된다. 머리글만 첫 행에
    # 붙여 두고, 쪽을 넘어가면 머리글을 다시 찍는다.
    for ri, row in enumerate(table.rows):
        trPr = row._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if ri == 0:
            trPr.append(OxmlElement("w:tblHeader"))   # 쪽을 넘으면 머리글을 되풀이한다
        for j, cell in enumerate(row.cells):
            cell.width = Cm(widths[j])
            for par in cell.paragraphs:
                par.paragraph_format.space_after = Pt(1)
                par.paragraph_format.line_spacing = 1.1
                par.paragraph_format.keep_with_next = (ri == 0)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)


def keep_intro_with_next(doc):
    """표·그림 바로 앞의 문단이 다음 쪽에 혼자 남지 않도록 표·그림과 같은 쪽에 둔다."""
    for par in doc.paragraphs:
        nxt = par._p.getnext()
        if nxt is None or par.style.name.startswith(("Title", "Heading")):
            continue
        if nxt.tag == qn("w:tbl") or nxt.xpath(".//w:drawing") or (
                nxt.tag == qn("w:p") and nxt.xpath("./w:pPr/w:keepNext") and re.match(r"^(표) ?\d+[.:]", "".join(nxt.itertext()).strip())):
            par.paragraph_format.keep_with_next = True


def split_row(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def convert(md_path, out_path):
    base = Path(md_path).parent
    lines = Path(md_path).read_text(encoding="utf-8").splitlines()
    doc = Document()
    setup(doc)
    i, buf = 0, []

    def flush():
        if buf:
            par = doc.add_paragraph()
            add_runs(par, " ".join(s.strip() for s in buf))
            if re.match(r"^(표|그림) ?\d+[.:]", buf[0].strip()):
                par.paragraph_format.keep_with_next = buf[0].strip().startswith("표")
                for r in par.runs:
                    r.font.size, r.bold = Pt(9.5), True
            buf.clear()

    while i < len(lines):
        line = lines[i]
        s = line.strip()
        if not s:
            flush(); i += 1; continue
        if s == "<!-- pagebreak -->":
            # 쪽 나눔은 넣지 않는다. 앞 쪽의 남은 자리가 통째로 버려지고,
            # 앞 내용이 마침 쪽을 가득 채웠으면 백지 한 장이 끼어든다.
            # 20쪽 안에 담아야 하는 글에 그만한 여유는 없다.
            # 절 제목은 위 여백 14pt 와 keep_with_next 로 이미 구분된다.
            flush(); i += 1; continue
        m = re.match(r"^(#{1,3})\s+(.*)$", s)
        if m:
            flush()
            level = len(m.group(1))
            style = {1: "Title", 2: "Heading 1", 3: "Heading 2"}[level]
            par = doc.add_paragraph(style=style)
            add_runs(par, m.group(2))
            i += 1; continue
        m = re.match(r"^!\[(.*?)\]\((.*?)\)(\{width=([\d.]+)\})?$", s)
        if m:
            flush()
            width = float(m.group(4)) if m.group(4) else 13.0
            width = fit_width(str(base / m.group(2)), width)
            doc.add_picture(str(base / m.group(2)), width=Cm(width))
            doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
            doc.paragraphs[-1].paragraph_format.keep_with_next = True
            doc.paragraphs[-1].paragraph_format.line_spacing = 1.0   # 배수 줄간격이 그림 높이를 늘리지 않게 한다
            cap = doc.add_paragraph()
            add_runs(cap, m.group(1), size=9.5, color=GRAY)
            cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
            i += 1; continue
        if s.startswith("|"):
            flush()
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                if not re.match(r"^\|[\s:|-]+\|$", lines[i].strip()):
                    rows.append(split_row(lines[i]))
                i += 1
            add_table(doc, rows); continue
        m = re.match(r"^(-|\d+\.)\s+(.*)$", s)
        if m:
            flush()
            par = doc.add_paragraph(style="List Bullet" if m.group(1) == "-" else "List Number")
            add_runs(par, m.group(2))
            par.paragraph_format.space_after = Pt(2)
            i += 1; continue
        buf.append(line); i += 1
    flush()
    keep_intro_with_next(doc)
    doc.save(out_path)



# ---------------------------------------------------------------------------
# 지시문 검사
#
# 스킬 지침(SKILL.md)의 작성 규칙이 보고서 본문에 그대로 실리는 일이 반복됐다.
# "~쓰지 않는다", "조회일을 함께 적는다" 같은 문장은 독자에게 줄 정보가 아니라
# 작성자에게 주는 지시다. 지침에 적어 두는 것만으로는 막히지 않아, 변환 단계에서
# 걸러낸다. 걸리면 docx를 만들지 않는다.
#
# 넓은 어미(예: 단순한 "않는다")는 쓰지 않는다. "이어지지 않는다"처럼 정상적인
# 서술까지 막기 때문이다. 실제로 유출된 표현만 좁게 나열한다.
# ---------------------------------------------------------------------------
INSTRUCTION_PATTERNS = [
    "쓰지 않는다", "적지 않는다", "넣지 않는다", "쓰면 안 된다",
    "서술하지 않는다", "단정하지 않는다", "단정하지 않고",
    "언급하지 않는다", "나열하지 않는다", "혼동하지 않는다",
    "함께 적는다", "함께 쓴다", "반올림한다",
    "있었던 것처럼", "것처럼 쓰지", "것처럼 서술",
    "빠뜨리지 않는다", "지어내지 않는다", "추측하지 않는다",
    "부르지 않는다", "보이면 안 된다",
    # 아래는 "~한다"로 끝나 눈에 덜 띄지만 모두 작성 지시다.
    "함께 보고한다", "반드시 싣는다", "빼지 않는다", "줄이지 않는다",
    "유리한 지표만",
    # 아래는 지침서의 설명문이 그대로 본문에 실렸던 문장들이다. 모두 "~한다"로
    # 끝나 지시문처럼 보이지 않아 앞의 검사를 빠져나갔다.
    "서술한다", "밝힌다", "수준으로만", "쓸 수 있고", "고 쓴다",
    "까지만 쓴다", "보태지 않는다", "어림하지",
    # 이것은 지시문이 아니라 틀린 이름이다. HIA_Hou 와 AMES 둘만 본 비율이라
    # ADMET 16속성을 모두 통과한 비율처럼 읽히면 과장이 된다.
    "ADMET 통과율",
    # CNNscore 와 CNNaffinity 는 다른 지표다. 줄여 쓰면 어느 쪽인지 알 수 없다.
    "CNN > 5.0", "CNN >5.0", "CNN>5.0",
    # 지침서의 항목을 과거형 문장으로 바꿔 적은 것들이다. 내용이 없고 아래에
    # 같은 자리를 채우는 제대로 된 문단이 따로 있어 두 번 말하게 된다.
    "선정 이유를 서술하", "모델별로 연결하", "로 확인한다", "구조 비교다",
    # 실험으로 확인하지 않은 인과를 단정하는 말들.
    "이번 비교의 핵심", "대가를 치", "결과로 해석된다",
    "※",
]


# 본문에 노출되면 안 되는 자료 파일. 근거 URL 표와 참고문헌 절은 예외다
# (그곳은 출처를 밝히는 것이 목적이므로 링크와 도구명이 들어간다).
# \b를 쓰면 안 된다. "....json의"처럼 한글이 바로 뒤에 오면 양쪽 모두
# 단어 문자라 경계가 성립하지 않아 매치되지 않는다.
DATA_FILE_RE = re.compile(r"[A-Za-z0-9_]+\.(?:json|csv|smi|npy|pkl|sdf)(?![A-Za-z0-9])")


DUP_MIN = 30   # 자. 이보다 길게 겹치면 같은 말을 두 번 쓴 것으로 본다.


def lint_duplicates(md_path):
    """본문에서 같은 말을 되풀이한 문장 쌍을 찾는다.

    절을 나눠 쓰다 보면 같은 사실을 두 절에서 거의 같은 문장으로 쓰게 된다.
    쪽수만 늘고 읽는 사람은 같은 내용을 두 번 읽는다. 표와 그림 캡션, 제목,
    URL, 참고문헌은 되풀이가 자연스러우므로 보지 않는다.

    겹친다고 해서 사실을 지우라는 뜻은 아니다. 한쪽을 지우거나, 뒤에 나오는
    쪽은 앞을 가리키며 새로 더할 내용만 쓰면 된다.
    """
    from difflib import SequenceMatcher

    sents, in_refs = [], False
    with open(md_path, encoding="utf-8") as fh:
        for i, line in enumerate(fh, 1):
            t = line.strip()
            if t.startswith("#") and "참고문헌" in t:
                in_refs = True
            elif t.startswith("# "):
                in_refs = False
            if in_refs or not t or "http" in t:
                continue
            if t.startswith(("|", "!", ">", "#")):
                continue
            for piece in re.split(r"(?<=다[.])\s*", t):
                piece = piece.strip()
                if len(piece) >= 25:
                    sents.append((i, piece))

    strip = lambda t: re.sub(r"[\s\u00b7,.()\"'\u2014-]", "", t)
    hits, seen = [], set()
    for a in range(len(sents)):
        for b in range(a + 1, len(sents)):
            x, y = strip(sents[a][1]), strip(sents[b][1])
            m = SequenceMatcher(None, x, y, autojunk=False).find_longest_match(
                0, len(x), 0, len(y))
            if m.size < DUP_MIN:
                continue
            key = x[m.a:m.a + m.size]
            if key in seen:
                continue
            seen.add(key)
            hits.append((sents[a][0], sents[b][0], m.size,
                         sents[a][1][:90], sents[b][1][:90]))
    return hits


def lint_instructions(md_path):
    """본문에 남은 지시문과 파일명을 찾아 목록으로 돌려준다."""
    hits = []
    in_references = False
    with open(md_path, encoding="utf-8") as fh:
        for i, line in enumerate(fh, 1):
            if line.lstrip().startswith("#") and "참고문헌" in line:
                in_references = True
            elif line.lstrip().startswith("# "):
                in_references = False

            for pat in INSTRUCTION_PATTERNS:
                if pat in line:
                    hits.append((i, pat, line.strip()[:110]))
                    break
            else:
                if in_references or "http" in line:
                    continue
                m = DATA_FILE_RE.search(line)
                if m:
                    hits.append((i, m.group(0) + " (파일명 노출)",
                                 line.strip()[:110]))
    return hits



# ---------------------------------------------------------------------------
# 쪽수 검사
#
# 분량 원칙은 13~15쪽이고 상한은 20쪽이다. 사람이 Word로 열어 보기 전에는
# 알 수 없어 매번 넘겼다. Word COM으로 직접 센다. Word나 pywin32가 없으면
# 세지 못하므로 경고만 남기고 넘어간다.
# ---------------------------------------------------------------------------
# 과제 공지의 상한이 20쪽이다. 넘으면 저장하지 않는다.
# 넘었을 때 지울 것은 겹친 설명이지 결과가 아니다. 같은 사실을 두 절에서
# 되풀이한 곳부터 합친다. 그림은 이미 너비 14cm, 높이 8cm 안으로 줄어 있다.
SOFT_PAGES = 20
HARD_PAGES = 20   # 과제 공지가 20쪽이다. 넘으면 저장하지 않는다.


def count_pages(docx_path):
    """Word로 쪽수를 센다. 셀 수 없으면 None을 돌려준다."""
    try:
        import win32com.client
    except ImportError:
        return None
    word = None
    try:
        word = win32com.client.Dispatch("Word.Application")
        word.Visible = False
        word.DisplayAlerts = 0
        doc = word.Documents.Open(os.path.abspath(docx_path),
                                  ReadOnly=True, AddToRecentFiles=False)
        doc.Repaginate()
        pages = doc.ComputeStatistics(2)   # wdStatisticPages
        doc.Close(False)
        return int(pages)
    except Exception:
        return None
    finally:
        if word is not None:
            try:
                word.Quit()
            except Exception:
                pass


# ---------------------------------------------------------------------------
# 실험 데이터 보호
#
# 보고서를 쓰던 에이전트가 final_candidates.csv의 열 이름과 ID 대소문자를
# 바꾸려 한 적이 있다. 보고서 본문의 표기를 데이터에까지 적용하려 한 것이다.
# 원본이 바뀌면 보고서 수치의 근거가 사라지고, 읽어 들이는 스크립트가 깨진다.
# 변환 전에 핵심 파일이 그대로인지 본다.
# ---------------------------------------------------------------------------
DATA_GUARD = [
    ("experiment/05_final_candidates/final_candidates.csv",
     "molecule_chembl_id,canonical_smiles"),
    ("experiment/metrics.csv", "key,value,note"),
    ("experiment/counts.csv", "stage,n,type"),
]


def check_data_untouched(repo_root):
    """실험 데이터의 머리글이 그대로인지 본다. 어긋난 파일 목록을 돌려준다."""
    broken = []
    for rel, expect in DATA_GUARD:
        path = os.path.join(repo_root, rel)
        if not os.path.exists(path):
            broken.append((rel, "파일이 없다"))
            continue
        with open(path, encoding="utf-8-sig") as fh:
            head = fh.readline().strip()
        if not head.startswith(expect):
            broken.append((rel, f"머리글이 바뀌었다: {head[:60]}"))
    return broken

if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("사용: python md_to_docx.py report/report.md report/report.docx")
    repo_root = os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.dirname(os.path.abspath(__file__)))))
    broken = check_data_untouched(repo_root)
    if broken:
        print("변환을 중단했습니다. 실험 데이터가 바뀌었습니다.\n")
        for rel, why in broken:
            print(f"  {rel}\n    {why}")
        print("\n실험 데이터는 고치지 않습니다. 아래로 되돌리고 다시 실행하십시오.")
        print("  git checkout -- experiment/")
        sys.exit(1)

    problems = lint_instructions(sys.argv[1])
    if problems and "--skip-lint" not in sys.argv:
        print("변환을 중단했습니다. 본문에 보고서에 들어가면 안 되는 문장이 있습니다.\n")
        for ln, pat, text in problems:
            print(f"  {sys.argv[1]}:{ln}  [{pat}]")
            print(f"    {text}")
        print(f"\n{len(problems)}곳입니다. 아래대로 고치고 다시 실행하십시오.")
        print("  지시문   - 독자에게 줄 정보가 아니라 작성자에게 주는 지시다. 문장을 지운다.")
        print("  파일명   - 수치만 본문에 남기고 파일명은 뺀다.")
        print("             예: 'metrics.csv에서 인용한 0.913' -> '0.913'")
        print("             근거 URL 표와 참고문헌 절은 검사하지 않는다.")
        sys.exit(1)

    dups = lint_duplicates(sys.argv[1])
    if dups and "--skip-lint" not in sys.argv:
        print("변환을 중단했습니다. 같은 말을 두 번 쓴 곳이 있습니다.\n")
        for la, lb, size, ta, tb in dups:
            print(f"  {sys.argv[1]}:{la} 와 :{lb}  ({size}자 겹침)")
            print(f"    {la}: {ta}")
            print(f"    {lb}: {tb}\n")
        print(f"{len(dups)}쌍입니다.")
        print("  사실을 지우라는 뜻이 아닙니다. 둘 중 한 곳만 남기거나,")
        print("  뒤에 오는 쪽은 앞 절을 가리키고 새로 더할 내용만 쓰십시오.")
        print("  예: '앞서 본 대로 3OG7은 표면 잔기가 치환돼 있다. 이 과제에서는")
        print("       그 영향을 평가하지 않았다.'")
        sys.exit(1)

    convert(sys.argv[1], sys.argv[2])
    print("저장:", sys.argv[2])

    pages = count_pages(sys.argv[2])
    if pages is None:
        print(f"쪽수를 세지 못했습니다. Word로 열어 {HARD_PAGES}쪽 이하인지 확인하십시오.")
    elif pages > HARD_PAGES:
        print(f"\n쪽수 {pages}쪽. {HARD_PAGES}쪽을 넘어 변환을 중단했습니다.")
        print("줄이는 순서는 아래와 같습니다.")
        print("  1. 여러 절에 같은 사실이 들어간 곳을 한 절로 모은다.")
        print("  2. 그림 앞뒤의 같은 설명을 한 번만 남긴다.")
        print("  3. 표로 보인 수치를 본문에서 다시 읊지 않는다.")
        print("실험 결과, 모델 선정 근거, 분석, 한계는 지우지 않습니다.")
        os.remove(sys.argv[2])
        print(f"{sys.argv[2]}를 지웠습니다.")
        sys.exit(1)
    elif pages > SOFT_PAGES:
        print(f"쪽수 {pages}쪽. 목표 {SOFT_PAGES}쪽보다 길지만 그대로 저장했습니다.")
        print("내용을 지우면서까지 줄이지 않아도 됩니다. 이대로 끝내도 됩니다.")
    else:
        print(f"쪽수 {pages}쪽 (목표 {SOFT_PAGES}쪽 이내)")
