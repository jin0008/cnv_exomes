# cnv_exomes 사용 설명서

생식세포 exome에서 **ExomeDepth**, **GATK gCNV**, **cn.mops**로 CNV를 찾는 pipeline입니다. 세 가지 중
원하는 것만 골라 돌릴 수 있습니다. 샘플의 exome kit과 성별을 자동으로 구분해 묶고, caller를 돌린 뒤,
결과를 하나의 표로 합쳐 순위를 매깁니다. hg38 전용이며 연구용입니다. 자세한 내용은
[영어 설명서](README.md)에 있습니다.

## 준비물

- conda가 설치된 Linux. gCNV를 쓰려면 메모리 32 GB 이상
- hg38(`chr` 이름)에 정렬된 BAM 또는 CRAM. duplicate 표시와 index가 되어 있고, 파일 하나에 샘플 하나
- 사용한 exome kit의 target BED(hg38). 제조사에서 받습니다
- **같은 kit으로 만든 샘플 5개 이상.** 샘플끼리 비교하는 방법이라 exome 하나만으로는 돌릴 수 없습니다.
  같은 기관에서 비슷한 시기에 만든 샘플이 가장 좋습니다

## 설치

```bash
git clone https://github.com/jin0008/cnv_exomes.git
cd cnv_exomes
cp config.example.sh config.local.sh     # REF를 적고, gCNV를 쓰려면 GATK도 적습니다
bash setup_env.sh tools r                # samtools, bedtools, Python, ExomeDepth, cn.mops
bash get_resources.sh                    # 공개 annotation 파일, 약 15 MB
```

gCNV를 쓰려면 [GATK release](https://github.com/broadinstitute/gatk/releases)를 받아 압축을 풀고,
`config.local.sh`에 `GATK` 경로를 적은 뒤 `bash setup_env.sh gcnv`를 실행합니다.
`REF`는 BAM을 정렬할 때 쓴 FASTA이고, `.fai`와 `.dict` 파일이 있어야 합니다.

## 실행

모든 샘플이 같은 kit이고 BAM이 한 폴더에 있을 때:

```bash
bash run_cnv.sh --input bam_folder --bed my_kit.hg38.bed --out results
```

시작하면 어떤 caller를 돌릴지 묻습니다. 명령에서 바로 고를 수도 있습니다.

```bash
bash run_cnv.sh --input samples.tsv --kits kits.tsv --out results --callers exomedepth,gcnv
```

먼저 kit, 성별, 배치만 확인하려면 `--check`를 붙입니다.

```bash
bash run_cnv.sh --input samples.tsv --kits kits.tsv --out results --check
```

중간에 멈추면 같은 명령을 다시 실행하면 이어서 돌아갑니다. 샘플 목록이나 BED, 설정을 바꿀 때는 새
`--out` 폴더를 쓰세요.

### 샘플 표 (`examples/samples.tsv`)

탭으로 구분하고 첫 줄은 열 이름입니다. **`bam` 열만 있으면 됩니다.**

| 열 | 뜻 | 비워 두면 |
|---|---|---|
| `bam` | BAM/CRAM 경로 | |
| `sample` | 샘플 이름 | 파일 이름의 첫 점 앞부분 |
| `kit` | kit 표에 적은 이름 | coverage로 찾음 |
| `sex` | F 또는 M | coverage로 찾음 |
| `family` | 가족끼리 같은 값 | 모두 혈연이 아닌 것으로 봄 |
| `call` | `yes`, `reference`(비교용, 결과에는 없음), `no` | `yes` |
| `gvcf` | 샘플 하나짜리 VCF/gVCF. heterozygous SNV로 call을 검증 | 검증 생략 |

가족이 섞여 있으면 `family`를 꼭 적어 주세요. 가족은 같은 CNV를 가질 수 있어 서로의 CNV를 가립니다.

### kit 표 (`examples/kits.tsv`)

`kit`과 `bed` 두 열입니다. kit마다 한 줄씩 적습니다. 자동 구분은 이 표에 있는 kit 중에서만 고릅니다.

## 샘플 수에 따른 caller

| 같은 kit 샘플 수 | ExomeDepth | cn.mops | GATK gCNV |
|---|---|---|---|
| 5개 미만 | 안 됨 | 안 됨 | 안 됨 |
| 5개 | 가능 | 안 됨 | 안 됨 |
| 6~9개 | 가능 | 가능 | 안 됨 |
| 10~29개 | 가능 | 가능 | 가능하지만 놓치는 것이 많고 덜 확실함 |
| 30개 이상 | 가능 | 가능 | 가능 |

이 기준은 실용적으로 정한 값이며 논문의 기준은 아닙니다(`config.sh`에서 변경). 샘플이 부족한 caller는
그 kit에서 자동으로 빠지고, 실행 전에 나오는 Plan에 표시됩니다.

### 샘플이 적을 때 예상되는 결과

Twist 코호트 일부만 다시 돌려 전체 코호트(566개, 29개) 결과와 비교했습니다. 이 pipeline의 결과끼리 비교한
것이며, 실험으로 검증한 결과는 아닙니다.

| 일부 샘플 | Caller | 전체 코호트의 HIGH 중 HIGH나 MEDIUM으로 다시 찾은 수 |
|---|---|---|
| 같은 배치 10개 | 셋 다 | 12개 중 12개 |
| 다른 배치 12개 | 셋 다 | 8개 중 7개 |
| 8개 | ExomeDepth, cn.mops | 12개 중 3개, LOW로 5개 더 |

샘플이 적으면 흔한 CNV를 걸러내지 못합니다. 12개를 돌렸을 때 HIGH 13개 중 6개는 전체 코호트에서 흔한
CNV로 빠진 것이었습니다. 후보는 gnomAD SV, DGV나 자체 대조군에서 빈도를 확인하세요.

## 샘플을 묶는 방법

1. **Kit:** 두 kit 중 한쪽만 target으로 삼는 영역의 coverage를 비교합니다. 애매하면 멈추고
   `kit_check.tsv`에 보여 주며, 표에 kit을 직접 적으면 됩니다.
2. **성별:** chrY 유전자와 chrX의 coverage로 정합니다. XX나 XY에 맞지 않는 샘플은 상염색체만 분석합니다.
   적어 준 성별과 다르면 coverage를 따르고 `qc_note`에 남깁니다. 샘플이 바뀌었을 수 있으니 확인하세요.
3. **배치:** 같은 kit은 200개까지 한 배치입니다. 더 많으면 coverage가 비슷한 샘플끼리 나눕니다.

ExomeDepth와 cn.mops는 chrX, chrY를 같은 성별끼리만 비교합니다(그 성별이 각각 5개, 6개 이상 필요).
서로 다른 kit은 섞지 않습니다.

## 결과

`results/results/` 폴더에 있습니다.

| 파일 | 내용 |
|---|---|
| `cnv_results.xlsx` | 순위를 매긴 결과와 샘플 QC |
| `cnv_filtered.tsv` | HIGH, MEDIUM |
| `cnv_all.tsv` | 모든 call과 flag. 지운 것은 없습니다 |
| `raw_calls.tsv` | 합치기 전 caller별 결과 |
| `sample_qc.tsv` | 샘플별 call 수와 reference 상관 |

- **HIGH:** 두 caller 이상이 기준을 넘고 bin이 3개 이상
- **MEDIUM:** 두 caller지만 bin이 적거나, 한 caller의 근거가 강함
- **LOW:** 나머지
- **FILTERED:** 흔한 CNV, 신뢰하기 어려운 영역, SNV와 맞지 않는 call 등. 이유는 `flags` 열에 있습니다

gCNV를 돌리지 않으면 HIGH가 나오지 않으므로 MEDIUM과 LOW도 보세요. 같은 질환 환자만 모은 경우 반복되는
원인 CNV가 COMMON_COHORT로 빠질 수 있으니, 관심 유전자는 `cnv_all.tsv`에서 직접 찾아보세요.
관심 유전자 BED를 `config.local.sh`의 `GENE_PANEL_BED`에 적으면 따로 시트가 만들어집니다.

### Annotation 열

유전자 열 옆에 네 열이 붙습니다. 유전자가 여러 개여도 CNV 하나는 항상 한 줄입니다.

| 열 | 내용 | 필요한 것 |
|---|---|---|
| `exons` | call에 들어가는 MANE Select transcript의 exon. `GENE:ex2-5/12`는 전체 12개 중 2번부터 5번 | 없음 |
| `OMIM` | call이 coding 영역에 걸치는 유전자의 OMIM 질환과 유전 양식 | AnnotSV |
| `gnomad_af` | 맞는 gnomAD v4.1 SV의 전체 빈도(total AF). 빈칸은 맞는 것이 없다는 뜻 | `bash get_resources.sh gnomad` (1.35 GB 다운로드) |
| `ACMG_class` | 1 benign, 2 likely benign, 3 uncertain, 4 likely pathogenic, 5 pathogenic | AnnotSV |

- gnomAD는 종류(DEL, DUP)가 같고 capture bin이 서로 절반 이상 겹치는 variant 중 가장 높은 빈도를 적습니다.
  Multiallelic CNV는 들어 있지 않습니다.
- 실제 절단점은 capture된 exon 사이 어딘가에 있고, target이 없는 exon은 볼 수 없습니다. 번호에는 UTR exon도 포함됩니다.
- `ACMG_class`는 AnnotSV가 위치와 종류만 보고 자동으로 계산합니다. call이 진짜인지(그것은 tier)나 환자의
  표현형은 반영하지 않습니다. 4와 5는 직접 확인하세요. 특히 한 유전자 안의 duplication은 주의가 필요합니다.
- gnomAD 원본은 표(10 MB)를 만든 뒤 지웁니다. 보관하려면 `config.local.sh`의 `GNOMAD_SITES`에 저장할 파일 경로를 적으세요.
- 이 열들은 tier를 바꾸지 않습니다.
- [AnnotSV](https://github.com/lgmgeo/AnnotSV)는 따로 설치하고, 폴더를 `config.local.sh`의 `ANNOTSV`에 적습니다.

## 주의

- bin이 3개보다 적은 CNV는 신뢰하기 어렵고, 실제 단일 exon 결실도 자주 놓칩니다.
- segmental duplication 영역의 유전자(OPN1LW/OPN1MW, SMN1/SMN2 등)는 전용 도구가 필요합니다.
- 보고하기 전에 read를 직접 보고 MLPA, qPCR, array 등으로 확인하세요.
- 결과 폴더에는 환자 데이터가 있으므로 저장소 밖에 두세요.
