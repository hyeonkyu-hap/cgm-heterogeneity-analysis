# Used by manuscript/response entries: Response06_03
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Response06_03 | Drug-naive sensitivity
# Response: 6-3
# Shared execution group: revision:6-3 (same run may contain DIFFERENT panels)
# Input keys: ref, cmc
# Edit / trace: session.trace("Response06_03")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Response06_03: Drug-naive sensitivity
원본 셀: 별도 스크립트 / 아래 주석 참조
필요 입력: ['ref', 'cmc']
상태: source_available
계산 본문: engine/code/analyses 및 해당 R 파일; main/supp와 같은 분석은 한 번 실행하여 공유.

실행: Workbench의 session.run("Response06_03")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

SESSION.run_revision('6-3')

# REVIEWER_SCOPE_V2: use the same full-cohort Models 1-3 as Response 1-4.
from pathlib import Path
import shutil, json
model_files=SESSION.run_revision('1-4')
destination=Path(OUTDIR)/'medication_sensitivity_from_Response01_04'
destination.mkdir(parents=True,exist_ok=True)
for item in model_files.itertuples(index=False):
    source=Path(item.file)
    if source.is_file():shutil.copy2(source,destination/source.name)
(destination/'SCOPE_NOTE.txt').write_text('These are the same full-cohort outcome-specific Models 1-3 reported in Response 1-4, not drug-naive subgroup fits. Drug-naive occupancy and metabolic-association adjustment address different questions; neither proves the phenotype landscape independent of treatment.')
