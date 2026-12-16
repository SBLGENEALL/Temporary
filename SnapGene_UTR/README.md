# SnapGene 원형 플라스미드 UTR 일괄 교체

Windows에서 Python 3.9 이상을 사용합니다. 실행용 추가 패키지와 네트워크 연결은 필요 없습니다.
저장소의 Code → Download ZIP으로 압축을 풀고 이 폴더에서 작업합니다.

1. run.bat을 처음 실행하면 입력용 폴더와 빈 텍스트 파일이 생깁니다.
2. Plasmid 폴더에 원형 .dna 9개, UTR 폴더에 선형 SnapGene .dna 또는 FASTA 총 5개를 넣습니다. FASTA 파일은 하나당 한 레코드입니다. FASTA 확장자는 .fa, .fasta, .fas, .fna를 지원합니다.
3. UTR_placeholder.txt에 기존 placeholder의 실제 DNA 서열을 붙여 넣고 UTF-8로 저장합니다. 공백과 대소문자는 무시하며 N 등은 문자 그대로 비교합니다.
4. run.bat을 다시 실행합니다. Mac/Linux는 python3 combine.py로 실행합니다.
5. Results_날짜_시간 폴더의 individual에 전체 .dna 45개가 생성됩니다. all_45.fasta는 서열 대조용입니다. summary.csv에서 1부터 시작하는 위치와 Review 열을 확인하세요.

원본 파일은 변경하지 않습니다. 공개 저장소이므로 입력과 결과는 로컬에만 두세요.

## UTR 입력

UTR 폴더에는 UTR 서열만 담긴 선형 .dna 파일을 그대로 넣을 수 있습니다. FASTA와 혼용해도 됩니다. 파일의 전체 염기서열을 저장된 방향 그대로 사용하며 특정 feature를 추출하지 않습니다. UTR 파일 자체의 주석과 primer는 가져오지 않습니다. 원형 UTR 파일은 전체 플라스미드가 삽입되지 않도록 중단합니다. 같은 번호의 변환본과 원본을 함께 넣지 마세요.

## 입력과 결과 파일명

Plasmid는 1~9번, UTR은 1~5번으로 지정합니다. 번호 뒤에 마침표를 붙이세요. 공백은 선택 사항입니다. 폴더 안에서 번호가 중복되거나 일부만 있으면 중단합니다. 번호가 전혀 없는 폴더는 기존처럼 파일명 순서로 처리합니다.

| Plasmid | UTR | 결과 |
|---|---|---|
| 1. EF1A.dna | 1. Alpha.dna | 1. EF1A_Alpha.dna |
| 1. EF1A.dna | 5. Beta 2.fasta | 5. EF1A_Beta 2.dna |
| 2. CMV.dna | 1. Alpha.dna | 6. CMV_Alpha.dna |

조합 번호는 (Plasmid 번호 − 1) × 5 + UTR 번호입니다. summary.csv는 1~45번 순서로 저장하고 원본 파일명도 별도 열에 기록합니다. 통합 FASTA의 ID는 공백을 밑줄로 바꿉니다.

## 동작과 한계

- 정방향 한 위치에만 일치해야 합니다. 역상보 방향의 별도 일치, 중복, 누락은 작업을 중단합니다. 회문인 경우 입력 방향을 직접 확인하세요. 원형 경계를 넘으면 새 UTR의 첫 염기가 1번이 됩니다.
- 기존 feature의 색상, 방향, qualifier, 메모를 유지하고 좌표를 보정합니다. 정확히 일치하는 단일 구간의 UTR_placeholder feature는 UTR 파일명으로 바꿉니다. 새 feature 자동 생성은 하지 않습니다. 교체 영역을 포함하는 feature는 Review에 표시합니다. 일부만 겹쳐 경계를 확정할 수 없으면 전체 생성을 중단합니다.
- primer 이름과 서열을 유지합니다. 교체 구간에 겹치는 기존 결합 위치는 제거하고 Review에 표시합니다. 새 결합 위치나 번역 주석은 계산하지 않습니다.
- 원본 history와 기존 분석 캐시(패킷 2, 3)는 제외합니다. 기존 UUID는 새 값으로 바꾸고 실험 확인 표시는 초기화합니다. 기존 정렬 서열과 크로마토그램 및 그 연결 정보(패킷 16~18)는 원본에 남겨두고 결과에서 제외합니다. 해당 결과의 Review 열에 original alignments/traces omitted가 표시됩니다. 원본의 정렬 결과는 새 조합의 검증 자료로 사용할 수 없습니다. 알려지지 않은 패킷은 원본 그대로 복사하고 Review에 표시하므로 위치 정보가 맞지 않을 수 있습니다.
- SnapGene 자체 저장 엔진을 사용하지 않습니다. 먼저 대표 결과를 SnapGene에서 열어 지도, 교체 경계, primer, 메모를 원본과 대조하세요. 앱 버전에 따른 완전한 호환성은 보장하지 않습니다.

## 개발 검증

선택 사항으로 Biopython 1.88과 해당 소스의 Tests/SnapGene/sample-f.dna를 사용해 아래 명령을 실행할 수 있습니다. 예제 파일은 포함하지 않습니다.

    python test_snap.py 경로/sample-f.dna
