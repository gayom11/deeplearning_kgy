import re
with open('report/report.md', 'r', encoding='utf-8') as f:
    s = f.read()

fmap = {
    'fig10_pipeline_funnel.png': '그림 1',
    'fig_deeppurpose_failure.png': '그림 2',
    'fig01_preprocessing.png': '그림 3',
    'fig01b_scaffold_selection.png': '그림 4',
    'fig02_chemberta_training.png': '그림 5',
    'fig03_screening_results.png': '그림 6',
    'fig04_admet_heatmap.png': '그림 7',
    'fig06_admet_distributions.png': '그림 8',
    'fig_solubility.png': '그림 9',
    'fig_activity_regression.png': '그림 10',
    'fig07_docking_results.png': '그림 11',
    'fig11_generated_molecules.png': '그림 12',
    'fig12_novel_generated.png': '그림 13',
    'fig13_reinvent_vs_selfies.png': '그림 14',
    'fig14_generative_metrics.png': '그림 15',
    'fig15_reinvent_docking.png': '그림 16',
    'fig08_candidate_structures.png': '그림 17',
    'fig09_scatter_analysis.png': '그림 18',
    'fig16_structure_comparison.png': '그림 19',
}

lines = s.split('\n')
out = []
for line in lines:
    if line.strip().startswith('!['):
        out.append(line)
        continue
    new_line = re.sub(r'그림 (fig\w+\.png)', lambda m: fmap.get(m.group(1), m.group(0)), line)
    out.append(new_line)

s2 = '\n'.join(out)
remaining = re.findall(r'그림 (fig\w+\.png)', s2)
print('남은 파일명 참조 (없어야 함):', remaining)
with open('report/report.md', 'w', encoding='utf-8') as f:
    f.write(s2)
print('저장 완료')
