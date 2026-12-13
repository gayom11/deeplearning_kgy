"""
REINVENT Mol2Mol 샘플링 실행 래퍼.

mol2mol_sampling.toml 의 model_file 은 기계마다 경로가 다르므로 이 스크립트가
환경변수 REINVENT_PRIOR_BASE(없으면 ./priors)로 해석해 임시 설정을 만들어 실행한다.
TOML 자체는 환경변수를 확장하지 못하고, REINVENT 설정 검증기는 '.m2m_similarity'
같은 점 표기를 파일 경로로만 취급하므로 이 단계가 필요하다.

준비:
  Zenodo에서 prior를 받아 한 폴더에 둔다 (저장소에 포함하지 않는다, 81 MB).
    https://zenodo.org/records/20701824   REINVENT4 priors, Apache-2.0
    필요한 파일: pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior

사용:
  set REINVENT_PRIOR_BASE=C:/path/to/priors      (Windows)
  export REINVENT_PRIOR_BASE=/path/to/priors     (Linux/macOS)
  python run_mol2mol.py

출력: generated_reinvent.csv, mol2mol.log
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CONFIG = os.path.join(HERE, "mol2mol_sampling.toml")
PRIOR_NAME = "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior"
SEED = 42


def resolve_prior():
    base = os.environ.get("REINVENT_PRIOR_BASE", os.path.join(HERE, "priors"))
    path = os.path.join(base, PRIOR_NAME)
    if not os.path.exists(path):
        sys.exit(
            f"중단: prior를 찾지 못했습니다.\n"
            f"  찾은 위치 : {path}\n"
            f"  해결      : https://zenodo.org/records/20701824 에서 {PRIOR_NAME} 를 받아\n"
            f"              그 폴더를 REINVENT_PRIOR_BASE 로 지정하십시오."
        )
    return path


def main():
    if shutil.which("reinvent") is None:
        sys.exit("중단: reinvent 명령을 찾을 수 없습니다. REINVENT4를 먼저 설치하십시오.")

    prior = resolve_prior().replace("\\", "/")
    with open(CONFIG, encoding="utf-8") as fh:
        text = fh.read()

    out_lines = []
    for line in text.splitlines():
        if line.startswith("model_file"):
            out_lines.append(f'model_file = "{prior}"')
        else:
            out_lines.append(line)
    resolved = "\n".join(out_lines) + "\n"

    tmp = tempfile.NamedTemporaryFile("w", suffix=".toml", delete=False,
                                      dir=HERE, encoding="utf-8")
    tmp.write(resolved)
    tmp.close()

    print(f"prior : {prior}")
    print(f"설정  : {CONFIG}")
    try:
        rc = subprocess.run(
            ["reinvent", "-l", "mol2mol.log", "-s", str(SEED), tmp.name],
            cwd=HERE,
        ).returncode
    finally:
        os.unlink(tmp.name)

    if rc != 0:
        sys.exit(f"중단: reinvent 실행 실패 (exit {rc}). mol2mol.log 를 확인하십시오.")
    print("완료: generated_reinvent.csv")


if __name__ == "__main__":
    main()
