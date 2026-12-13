"""
Step 0-0: 질병 · 타겟 단백질 · PDB 구조 선정 근거 수집

보고서 1~2절의 선정 근거를 말이 아니라 조회 결과로 남긴다.
Open Targets와 RCSB를 직접 조회하므로, 다시 실행하면 그 시점의 값으로 갱신된다.
점수는 DB 갱신에 따라 변할 수 있으므로 조회일을 함께 기록한다.

출력
  target_selection.csv     질병별 연관 타겟 순위 (하위유형 선택 근거)
  structure_selection.csv  BRAF X-ray 구조 목록과 선별 기준 통과 여부
  selection_summary.json   보고서에 인용할 확정 수치
"""
import json
import os
import time
import urllib.parse
import urllib.request
from datetime import date

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_GRAPHQL = "https://data.rcsb.org/graphql"

UNIPROT = "P15056"          # BRAF
DISEASES = {
    "MONDO_0005105": "melanoma (상위 개념)",
    "MONDO_0005012": "cutaneous melanoma (선택한 하위유형)",
}
# 결정화를 위한 표면 변이 등으로 mutation 주석에 V600E가 없는 구조가 있어 제목도 함께 본다
APPROVED_LIGANDS = {"032": "Vemurafenib", "P06": "Dabrafenib"}
NON_DRUG = {"HOH", "SO4", "PO4", "CL", "NA", "MG", "ZN", "CA", "EDO", "GOL",
            "DMS", "ACT", "MPD", "PEG", "TRS", "IOD", "K", "BR", "NO3",
            "FMT", "CIT", "PG4", "1PE", "EPE"}


def post_json(url, payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=90))


def disease_targets(efo_id, size=12):
    q = """query($id:String!,$n:Int!){disease(efoId:$id){name
      associatedTargets(page:{index:0,size:$n}){count rows{score target{approvedSymbol}}}}}"""
    d = post_json(OT_URL, {"query": q, "variables": {"id": efo_id, "n": size}})["data"]["disease"]
    rows = [{"disease_id": efo_id, "disease": d["name"], "rank": i,
             "target": r["target"]["approvedSymbol"], "score": r["score"],
             "total_targets": d["associatedTargets"]["count"]}
            for i, r in enumerate(d["associatedTargets"]["rows"], 1)]
    return rows


def braf_structures():
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers."
                             "reference_sequence_identifiers.database_accession",
                "operator": "exact_match", "value": UNIPROT}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.experimental_method",
                "operator": "exact_match", "value": "X-ray"}}]},
         "return_type": "entry",
         "request_options": {"paginate": {"start": 0, "rows": 500},
                             "results_content_type": ["experimental"]}}
    url = RCSB_SEARCH + "?json=" + urllib.parse.quote(json.dumps(q))
    res = json.load(urllib.request.urlopen(url, timeout=90))
    ids = [r["identifier"] for r in res["result_set"]]

    gq = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id struct{title}
      rcsb_entry_info{resolution_combined}
      polymer_entities{rcsb_polymer_entity{pdbx_mutation}}
      nonpolymer_entities{nonpolymer_comp{chem_comp{id formula_weight}}}}}"""
    entries = []
    for i in range(0, len(ids), 40):
        entries += post_json(RCSB_GRAPHQL,
                             {"query": gq, "variables": {"ids": ids[i:i + 40]}})["data"]["entries"]
        time.sleep(0.4)

    rows = []
    for e in entries:
        res_a = (e["rcsb_entry_info"].get("resolution_combined") or [None])[0]
        muts = " ".join((pe["rcsb_polymer_entity"].get("pdbx_mutation") or "")
                        for pe in e["polymer_entities"] or [])
        title = e["struct"]["title"]
        ligs = [c["nonpolymer_comp"]["chem_comp"]["id"]
                for c in e.get("nonpolymer_entities") or []
                if c["nonpolymer_comp"]["chem_comp"]["id"] not in NON_DRUG
                and (c["nonpolymer_comp"]["chem_comp"].get("formula_weight") or 0) >= 250]
        approved = [APPROVED_LIGANDS[l] for l in ligs if l in APPROVED_LIGANDS]
        rows.append({
            "pdb_id": e["rcsb_id"],
            "resolution_A": res_a,
            "is_v600e": ("V600E" in muts) or ("V600E" in title.upper()),
            "has_drug_ligand": len(ligs) > 0,
            "approved_drug": ",".join(approved),
            "ligands": ",".join(ligs),
            "title": title,
        })
    return pd.DataFrame(rows)


def main():
    today = date.today().isoformat()
    print(f"조회일 {today}")

    print("\n[1] Open Targets 질병별 연관 타겟")
    rows = []
    for efo in DISEASES:
        rows += disease_targets(efo)
        time.sleep(0.3)
    tdf = pd.DataFrame(rows)
    tdf["queried_on"] = today
    tdf.to_csv(os.path.join(HERE, "target_selection.csv"), index=False)
    for efo, label in DISEASES.items():
        sub = tdf[tdf.disease_id == efo]
        braf = sub[sub.target == "BRAF"]
        n = int(sub.iloc[0]["total_targets"])
        if len(braf):
            r = braf.iloc[0]
            print(f"  {label}: BRAF {r['rank']}위 score {r['score']:.3f} / 타겟 {n:,}개")

    print("\n[2] RCSB BRAF 구조")
    sdf = braf_structures()
    sdf["queried_on"] = today
    sdf.to_csv(os.path.join(HERE, "structure_selection.csv"), index=False)
    print(f"  X-ray 구조 {len(sdf)}건")
    sel = sdf[sdf.is_v600e & sdf.has_drug_ligand & sdf.resolution_A.notna()]
    print(f"  V600E + 리간드 보유: {len(sel)}건")
    appr = sel[sel.approved_drug != ""].sort_values("resolution_A")
    print("  FDA 승인약 공결정 구조:")
    for _, r in appr.iterrows():
        print(f"    {r['pdb_id']}  {r['resolution_A']:.2f} A  {r['approved_drug']}")

    chosen = sdf[sdf.pdb_id == "3OG7"].iloc[0]
    summary = {
        "queried_on": today,
        "braf_rank_cutaneous": int(tdf[(tdf.disease_id == "MONDO_0005012") &
                                       (tdf.target == "BRAF")].iloc[0]["rank"]),
        "braf_score_cutaneous": float(tdf[(tdf.disease_id == "MONDO_0005012") &
                                          (tdf.target == "BRAF")].iloc[0]["score"]),
        "cdkn2a_score_cutaneous": float(tdf[(tdf.disease_id == "MONDO_0005012") &
                                            (tdf.target == "CDKN2A")].iloc[0]["score"]),
        "total_targets_cutaneous": int(tdf[tdf.disease_id == "MONDO_0005012"].iloc[0]["total_targets"]),
        "total_targets_melanoma": int(tdf[tdf.disease_id == "MONDO_0005105"].iloc[0]["total_targets"]),
        "braf_xray_total": int(len(sdf)),
        "v600e_with_ligand": int(len(sel)),
        "approved_drug_structures": appr[["pdb_id", "resolution_A", "approved_drug"]].to_dict("records"),
        "chosen_pdb": "3OG7",
        "chosen_resolution_A": float(chosen["resolution_A"]),
    }
    with open(os.path.join(HERE, "selection_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=1)
    print(f"\n저장: target_selection.csv, structure_selection.csv, selection_summary.json")


if __name__ == "__main__":
    main()
