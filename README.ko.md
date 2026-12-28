# eukgene

[English](README.md) | **한국어**

> [!WARNING]
> **개발 중입니다.** 아직 내려받을 수 있는 릴리스나 설치 파일이 없습니다. 설정, 출력 형식,
> 결과가 바뀔 수 있으니 아직 연구 결과에 사용하지 마세요.

GUI로 쓰는 진핵생물 유전자 예측 도구입니다. 라이선스가 깨끗하고, 정확도가 기존 도구에
뒤지지 않는 것을 목표로 합니다.

> **임시 이름입니다.** `eukgene`은 작업용 이름이고, 제품 이름은 아직 정하지 않았습니다.

이 프로젝트의 목적은 더 정확한 파이프라인이 아닙니다. 터미널을 쓰지 않는 생물학자도 Windows와
macOS에 설치해서 쓸 수 있는 도구를 만드는 것입니다. RNA-seq을 넣은 BRAKER2가 이미 BRAKER3의
공개 수치에 가까우므로, 정확도를 장점으로 내세우지 않습니다. 장점은 쉬운 설치와 라이선스이고,
정확도의 기준은 "기존 도구보다 나쁘지 않을 것"입니다.

[Tiberius 2.0](https://github.com/Gaius-Augustus/Tiberius)(MIT)의 포크를 Snakemake로 감싼
구조입니다. BRAKER3를 다시 구현하지는 않습니다.

## 개발 현황

| 부분 | 상태 |
|---|---|
| 유전자 예측(Tiberius) | Windows에서 WSL 없이 동작. 작은 시험 게놈 10개 중 9개를 공개 수치와 비교함 |
| RNA-seq·단백질 증거 결합 | 동작함. 세 종에서 측정함([결과](docs/combine.md)) |
| Windows 앱 | 시험 중, 아직 배포하지 않음 |
| macOS 앱 | 시작 전. Windows 버전 다음에 진행 |
| 첫 릴리스 전 시험 | 실제 Windows PC에서 더 큰 게놈으로 시험 예정 |

메모리 16GB 이상인 컴퓨터를 대상으로 합니다. 전체 계획은
[docs/roadmap.md](docs/roadmap.md)에 있습니다. `docs/`의 문서는 영어로만 제공합니다.

## 워크플로

![eukgene 워크플로: 게놈, RNA-seq, 단백질 입력을 받아 학습된 선택기로 증거를 결합하고 최종 유전자 주석을 만드는 과정](docs/images/workflow.svg)

첫 릴리스에 넣을 워크플로입니다. RNA-seq이 있으면 두 번째 예측기인
[Vipsania](docs/predictors.md)도 후보 유전자를 제공하는데, 도표에는 아직 없습니다. 단백질 증거는
RNA-seq과 함께 넣을 때만 사용합니다. RNA-seq이 없으면 Tiberius의 예측이 최종 결과입니다.

## 폴더 구성

```
config/            실행 설정, 하드웨어별 자원 프로파일, 벤치마크 시험 게놈
workflow/
  Snakefile        규칙 그래프. 와일드카드는 {sample}과 {predictor}
  rules/           설계 문서의 모듈마다 규칙 파일 하나
  scripts/         규칙의 구현
  envs/            규칙별 conda 환경
benchmarks/        재현 기준이 되는 Tiberius·BRAKER3 공개 수치
resources/         Tiberius 원본 모델 설정(출처 기록을 위해 포함)
gui/               Windows 앱
windows/           네이티브 Windows 설치와 도구 빌드
docs/              평가, 마스킹, 플랫폼별 한계, 로드맵
tests/             파서 테스트. 생물정보학 도구 없이 실행 가능
```

## 빠른 시작(개발자용)

```bash
pytest tests/                                   # 테스트, 별도 도구 불필요
snakemake -n --profile config/profiles/laptop   # 실행 계획만 확인
snakemake baseline --profile config/profiles/laptop --use-conda
```

`snakemake baseline`은 1단계 통과 기준입니다. 작은 시험 게놈 10개에서 Tiberius의 공개 수치를
재현하고, 한 종이라도 F1이 2점 넘게 낮으면 실패로 처리합니다. 자세한 내용은
[docs/evaluation.md](docs/evaluation.md)에 있습니다.

## 코드를 읽기 전에 알아 둘 설계 결정

* **진핵생물만 다룹니다.** 원핵생물에는 스플라이싱 모델이 필요한 인트론이 거의 없고,
  Prodigal이 이미 충분히 잘합니다.
* **앱은 모든 플랫폼에서 추론만 합니다.** 학습은 별도 배포본으로 나누어, 사용자가 CUDA를
  설치할 일이 없게 합니다.
* **고성능 노트북부터 게이밍 데스크톱까지 지원합니다.** 클러스터는 대상이 아닙니다. CPU만으로도
  반드시 동작해야 하고, NVIDIA GPU는 있으면 사용합니다. AMD와 Intel GPU는 가속하지 않으며,
  이유는 [docs/hardware.md](docs/hardware.md)에 있습니다.
* **macOS에서는 다른 곳에서 학습한 모델을 가져와 씁니다.** 별도 기능이 아니라 2층(tier 2)의
  이식 가능한 모델 꾸러미를 그대로 사용합니다.
* **마스킹은 기본으로 꺼져 있습니다.** 처음 설계와 달라진 이유는
  [docs/masking.md](docs/masking.md)에 있습니다.
* **실행 상태는 모두 Snakemake가 관리합니다.** GUI는 상태를 읽기만 합니다.
* **와일드카드는 {sample}과 {predictor} 둘뿐입니다.** 분류군(clade)과 증거 유무는 설정과 입력 함수에서
  정해지므로, RNA-seq이 없으면 실행 그래프가 그만큼 작아집니다.
* **로그와 보고서는 항상 영어입니다.** 화면 언어와 관계없습니다.

## 라이선스

코드는 Tiberius와 같은 MIT입니다. 함께 배포하는 도구는 각자의 라이선스를 따르며, 그중 DIAMOND는
GPL-3.0입니다. 자세한 내용은 [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md)에 있습니다.
모든 것을 공개하고 후원으로 운영합니다. 학술 도구에는 후원보다 인용이 더 도움이 되므로 Zenodo DOI도
발급할 계획입니다.
