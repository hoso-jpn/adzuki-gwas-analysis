# crop-gwas-evidence

二倍体作物の公開GWAS summary statistics（GWAS要約統計量）について、
再現可能な検証・可視化・多重検定診断・関連シグナル整理・候補SNP優先順位付け・
レポート/監査成果物生成を行うPython workflow。
既存のDryad解析経路は**GWASを再実行せず**、既に公開されているsummary statisticsを
対象としたpost-hoc（事後）解析・整理・可視化・報告のためのツール群である。

現在、公開データで検証済みの実例はアズキ（*Vigna angularis*、Chien et al. 2025 / Dryad）のみ。

## できること / できないこと

**できること**（詳細は[機能一覧](docs/README.md#このリポジトリでできること)）

- manifestベースの入力契約とschema v1検証（`crop-gwas-validate`。全コマンドで必須）
- Manhattan / QQ / regional plot、region別top variant抽出
- Bonferroni・Benjamini-Hochberg FDR補正、lambda_GC（診断統計量）
- 6 GWAS datasetのbatch一括解析
- 物理距離に基づく関連シグナルの整理と、候補SNPのdownstream validation priority付け
- Markdownレポート（executive summary / technical report）と監査用成果物（checksum、manifest）の生成
- 追加のopt-in経路（参照ゲノム資産、周辺配列抽出、ARMS設計、個体別GWASなど）：
  [ドキュメント目次](docs/README.md#追加のopt-in経路)

**できないこと・主張しないこと**（詳細は[科学的な適用範囲と制約](docs/scope_and_data.md#科学的な適用範囲と制約)）

- Dryad解析経路でGWASを再実行しない。QTLの新規発見、causal variant（原因変異）の同定、
  育種マーカーの検証を主張しない。
- LD解析、fine-mapping、chainの自動生成、実際のwet-lab検証は含まれない。
- 関連シグナルは物理距離クラスタのみで、LD blockでもQTL区間でもない。
  lead variant・candidateはcausal variantでも検証済み育種マーカーでもない。
- Miyagi／Shumari（／Longxiaodou 4）の座標を直接比較・統合しない。
- 倍数体作物（dosage 0〜4以上など）は現時点では対象外。

## クイックスタート

Python 3.12とuvを使う（`requires-python = ">=3.12,<3.13"`）。

```bash
# 1. 依存関係（uv.lockで固定）
uv sync --locked

# 2. Dryadから取得した .assoc.txt を data/raw/ に置く（commitしない）
#    例: data/raw/mapped_to_Miyagi_water_permeability.maf_0.05.assoc.txt

# 3. 入力を検証する
uv run crop-gwas-validate --manifest manifest.toml --data-dir data/raw

# 4. 6データセットを一括解析する（出力はscratch directoryへ）
BATCH_OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze batch --output-dir "$BATCH_OUTPUT_DIR"
find "$BATCH_OUTPUT_DIR" -type f | sort
```

- 出力はすべて`--output-dir`で指定したdirectoryへ書き出される。tracked（Git管理下）の
  `plots/`/`results/`を`--output-dir`に直接指定しないこと。
- 検証に失敗した入力からは、plot・TSVのいずれも一切生成されない。
- 個別コマンド、オプション、`candidates`/`report`の実行例は[使い方](docs/usage.md)を参照。
- 旧コマンド名`adzuki-gwas-*`は非推奨の別名（[コマンド名の変更](docs/usage.md#コマンド名の変更旧名は非推奨)）。

## 入力と出力

| 区分 | 内容 |
|---|---|
| 入力 | Dryadの`.assoc.txt`（6 GWAS dataset、`data/raw/`）、[`manifest.toml`](manifest.toml)、region設定（[`config/`](config/)） |
| `crop-gwas-validate` | schema v1検証のみ（出力なし） |
| `manhattan` / `qq` / `regional` / `regions` / `top-variants` / `all` | Manhattan・QQ・regional plot PNG、`top_variants_by_region.tsv` |
| `diagnostics` | `statistical_diagnostics.tsv`、`significant_variants.tsv` |
| `batch` | `batch_summary.tsv` + データセット別directory（25ファイル。`--clustering-distance`指定時は43ファイル） |
| `candidates` | 上記2ファイル + `association_peaks.tsv`、`candidate_snps.tsv`、`candidate_ranking.tsv` |
| `report` | `executive_summary.md`、`analysis_report.md`、`artifacts/`、`reproducibility/` |

各subcommandは`crop-gwas-analyze <subcommand>`で実行する。`candidates`と
`batch`の候補抽出では`--clustering-distance`が必須で、default値は存在しない
（[理由](docs/candidates.md#--clustering-distanceにdefaultが無い理由)）。

## ドキュメント

| 文書 | 内容 |
|---|---|
| [使い方](docs/usage.md) | 全subcommand・オプション、legacy scripts、実データsmoke test |
| [対象データ・スコープ・入力契約](docs/scope_and_data.md) | 対象作物、6 GWAS dataset、科学的な適用範囲と制約 |
| [入力契約（英語）](docs/gwas_input_contract.md) | manifest・schema v1検証・生データの入手とchecksum検証 |
| [統計診断](docs/statistical_diagnostics.md) | Bonferroni、BH FDR、lambda_GCの定義と仮定 |
| [6データセット一括解析](docs/batch.md) | `batch`の処理単位・出力構成・transaction semantics |
| [候補SNP優先順位付け](docs/candidates.md) | クラスタリング規則、lead variant、priority、出力列 |
| [レポートと監査パッケージ](docs/report.md) | `report`の入力契約・出力構成・整合性検証 |
| [代表的な解析結果](docs/results_water_permeability.md) | Miyagi water permeabilityの図・表 |
| [ドキュメント目次](docs/README.md) | 上記と追加のopt-in経路の一覧 |

## 対象とステータス

- 対象は、遺伝型をALTアレルのdosage 0/1/2で表せる**二倍体作物**。
- 公開データで検証済みの実例はアズキのみ。同梱のmanifest・設定例・参照ゲノム
  （Miyagi／Shumari／Longxiaodou 4）はアズキ固有。他作物への適用は、その作物の
  入力契約と参照資産を用意し検証してから行う。
- 対象データはMiyagi・Shumariの2参照ゲノム × 3形質（water_permeability、red_seedcoat、
  mottled_black_seedcoat）の6 GWAS dataset。
  詳細は[解析対象データ](docs/scope_and_data.md#解析対象データ)。

## データ出典

| 項目 | 内容 |
|---|---|
| 論文 | Chien et al. 2025, *Science* 388: eads2871 |
| DOI | https://doi.org/10.1126/science.ads2871 |
| Dryad | https://datadryad.org/dataset/doi:10.5061/dryad.8w9ghx3xv |

## 関連リポジトリ

- [crop-variant-pipeline](https://github.com/hoso-jpn/crop-variant-pipeline)
- [crop-genomic-selection](https://github.com/hoso-jpn/crop-genomic-selection)

## 著者

**Hoso**
Plant Genetics x Bioinformatics x Physical AI

- GitHub: https://github.com/hoso-jpn
- Researchmap: https://researchmap.jp/hosokawa-yusuke

## ライセンス

MIT License（[LICENSE](LICENSE)）
