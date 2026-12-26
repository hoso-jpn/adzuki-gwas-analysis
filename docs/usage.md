# 使い方（CLI・legacy scripts・smoke test）

## クイックスタート

```bash
uv sync --locked
```

`pandas`/`numpy`/`matplotlib`/`scipy`は`pyproject.toml`/`uv.lock`にruntime依存として
宣言されており、別途condaなどの環境は不要。

生データはDryadからダウンロードし、`.assoc.txt`ファイルを`data/raw/`以下に配置する
（このリポジトリへはcommitしない。`.gitignore`参照）:

```
data/raw/mapped_to_Miyagi_water_permeability.maf_0.05.assoc.txt
```

検証（validation）は全コマンドで必須であり、省略できない。schema v1検証
（`validate_dataset()`、[Issue #1](https://github.com/hoso-jpn/crop-gwas-evidence/issues/1)/
[PR #2](https://github.com/hoso-jpn/crop-gwas-evidence/pull/2)）に失敗した入力からは、
plot・TSVのいずれも一切生成されない。範囲外・不正な行が黙って無視されることはない。

```bash
uv run crop-gwas-validate --manifest manifest.toml --data-dir data/raw
```

## コマンド名の変更（旧名は非推奨）

リポジトリ名の変更（`adzuki-gwas-analysis` → `crop-gwas-evidence`）に合わせて、
Pythonパッケージを`adzuki_gwas_analysis`から`crop_gwas_evidence`へ、
コマンドを以下のとおり改名した。

| 新コマンド | 旧コマンド（非推奨） |
| --- | --- |
| `crop-gwas-validate` | `adzuki-gwas-validate` |
| `crop-gwas-analyze` | `adzuki-gwas-analyze` |

既存スクリプトを壊さないため、旧コマンド名は同じ関数を呼ぶ別名として当面残す。
新しく書くスクリプトでは新コマンド名を使うこと。旧コマンド名は将来のリリースで削除する。
`python -m adzuki_gwas_analysis...`形式の旧モジュール名は残していないため、
`python -m crop_gwas_evidence...`へ置き換えること。

## CLI

`crop-gwas-analyze`（unified CLI）は以下のsubcommandを提供する。いずれも実行前に
schema v1検証を行い、検証に失敗した場合は出力を一切生成しない。

### 個別コマンド：`manhattan` / `qq` / `regional` / `regions` / `top-variants` / `all`

`manhattan`・`qq`・`regions`・`top-variants`はそれぞれ1種類の出力を`--output-dir`
（または`--output`で指定した直接のパス）へ書き出す。以下の例はいずれも
tracked（Git管理下）の`plots/`/`results/`へ直接書き込まない
（それらを再生成する経路は後述の[Legacy scripts](#legacy-scripts)を参照）:

```bash
INDIVIDUAL_OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze manhattan --output-dir "$INDIVIDUAL_OUTPUT_DIR"
uv run crop-gwas-analyze qq --output-dir "$INDIVIDUAL_OUTPUT_DIR"
uv run crop-gwas-analyze regions --output-dir "$INDIVIDUAL_OUTPUT_DIR"
uv run crop-gwas-analyze top-variants \
  --output "$INDIVIDUAL_OUTPUT_DIR/top_variants_by_region.tsv"

find "$INDIVIDUAL_OUTPUT_DIR" -maxdepth 1 -type f -print
```

`crop-gwas-analyze all`は**単一output directoryへまとめて書き出すbundleコマンド**で、
入力を1回検証したうえで以下を1回のpassで生成する。

- `<dataset_id>_manhattan.png`
- `<dataset_id>_qq.png`
- `--regions-config`に設定された各regionのregional plot PNG（`output_filename`で命名）
- `top_variants_by_region.tsv`

これはこのリポジトリにcommitされている`plots/`/`results/`のレイアウトを再現するコマンドでは
**ない**（それは[Legacy scripts](#legacy-scripts)の役割）。個別コマンドとは別のscratch
directoryを使うこと（同じdirectoryを再利用すると、`all`のbundle出力が個別コマンドの
出力を上書きしてしまう）:

```bash
BUNDLE_OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze all --output-dir "$BUNDLE_OUTPUT_DIR"
find "$BUNDLE_OUTPUT_DIR" -maxdepth 1 -type f -print
```

共通フラグ: `--manifest`（既定 `manifest.toml`）、`--data-dir`（既定 `data/raw`）、
`--dataset-id`（既定 `miyagi_water_permeability`）、`--regions-config`（既定
`config/water_permeability_regions.toml`）、`--threshold`（既定 `1e-5`。legacy
visualization thresholdであり、[統計診断](statistical_diagnostics.md)のBonferroni/BH-FDRとは無関係）。

**`--output-dir`に直接`plots`を指定した場合（`--regions-config`が既定のとき）:**
schema検証は他のコマンドと同様に必ず先行するが、tracked成果物との一致確認や上書き確認は
行われない。具体的には`all`または`regions`の場合、

- 5つのregional plot PNGは`config/water_permeability_regions.toml`のtracked
  ファイルと同名のため、その場で置き換わる、
- `all`の`<dataset_id>_manhattan.png`/`<dataset_id>_qq.png`は別名の新規ファイルとして
  追加される（tracked済みの`water_permeability_manhattan.png`/
  `water_permeability_qq.png`は変更されない）、
- `all`の`top_variants_by_region.tsv`は`plots/`直下に追加され、
  `results/water_permeability/top_variants_by_region.tsv`へは書き込まれない。

### `diagnostics`（統計診断）

Bonferroni補正・Benjamini-Hochberg FDR補正・lambda_GCを1データセットに対して計算する。
詳細は[統計診断](statistical_diagnostics.md)を参照。

```bash
DIAGNOSTICS_OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze diagnostics --output-dir "$DIAGNOSTICS_OUTPUT_DIR"
find "$DIAGNOSTICS_OUTPUT_DIR" -maxdepth 1 -type f -print
```

常に2ファイルを生成する: `statistical_diagnostics.tsv`（1行のsummary）と
`significant_variants.tsv`（Bonferroni∪BH discoveryの和集合。元の入力行順。0件でも
header-onlyで生成される）。`--alpha`（既定`0.05`）と`--fdr-level`（既定`0.05`）は
互いに独立、かつ前述の legacy `--threshold`とも独立。このsubcommandは
`manhattan`/`qq`/`regional`/`regions`/`top-variants`/`all`の出力を変更しない。

### `batch`（6データセット一括解析）

`manifest.toml`に登録された**全6データセット**を、その宣言順のままManhattan + QQ +
Bonferroni/BH-FDR/lambda_GC診断で一括処理する。詳細は
[6データセット一括解析](batch.md)を参照。

```bash
BATCH_OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze batch --output-dir "$BATCH_OUTPUT_DIR"
find "$BATCH_OUTPUT_DIR" -type f | sort
```

`--output-dir`は必須で、既に非空のdirectoryとして存在してはならない（batchは25ファイルを
all-or-nothingの単位でpublishする）。`--dataset-id`は無い（常に6データセットすべてを処理）。
`--alpha`/`--fdr-level`（既定いずれも`0.05`）と`--threshold`（既定`1e-5`、上述のlegacy
visualization線と同じ）は各データセットへ独立に適用される。`batch`はregional plotや
top-variant-by-region TSV（`miyagi_water_permeability`のpost-hoc regionに特化した機能）
は生成しない。

### `candidates`（候補SNP抽出）

1データセットの有意variant集合を物理距離でクラスタリングし、downstream validation
priorityを付与する。詳細は
[関連シグナルの整理と候補SNP優先順位付け](candidates.md)を参照。

```bash
CANDIDATES_OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze candidates \
    --output-dir "$CANDIDATES_OUTPUT_DIR" \
    --clustering-distance 50000
find "$CANDIDATES_OUTPUT_DIR" -maxdepth 1 -type f -print
```

`--clustering-distance`は必須引数で、**このリポジトリ内にsoftware defaultは存在しない**
（理由は[candidates.md](candidates.md#--clustering-distanceにdefaultが無い理由)を参照）。上記の`50000`（bp）はコマンド例のための**使用例であり、推奨値・LD block
サイズ・生物学的に検証済みのwindowではない**。

`candidates`は`diagnostics`と同様に自己完結的（1回のvalidate + 1回のload）で、
`statistical_diagnostics.tsv`/`significant_variants.tsv`/`association_peaks.tsv`/
`candidate_snps.tsv`/`candidate_ranking.tsv`の5ファイルを生成する。

`crop-gwas-analyze batch --clustering-distance N`を指定すると、同じ3つのcandidate
ファイルが6データセット各々のdirectoryへ追加生成される（合計43ファイル）。
**`--clustering-distance`を指定しない場合、`batch`の既存25ファイル出力・
`batch_summary.tsv`の`schema_version=1`は完全に不変**であり、候補抽出はopt-in。

### `report`（解析結果レポート・監査パッケージ）

candidate-enabledな`batch`出力を入力として、解析結果レポートと監査用成果物一式を
生成する。詳細は[解析結果レポートと監査パッケージ](report.md)を参照。

```bash
uv run crop-gwas-analyze report \
  --analysis-dir "$BATCH_OUTPUT_DIR" \
  --output-dir "$DELIVERY_DIR"
```

正式な入力契約は「`batch_summary.tsv`の`schema_version == 2`」（＝その`batch`実行が
明示的な`--clustering-distance`を指定していたこと）。`schema_version == 1`
（candidate未実行）の`batch`出力を渡すと、暗黙のclustering distanceを設定することなく
明示的に失敗する。`report`はGWASの再計算もcandidate rankingの再計算も行わない
——既存artifactのconsumer（消費者）である。

## Legacy scripts

以下は既存の後方互換ラッパーである。

| Script | 説明 | 入力 | 出力 |
|---|---|---|---|
| `01_manhattan_plot.py` | water permeability GWASのgenome-wide Manhattan plot | `data/raw/mapped_to_Miyagi_water_permeability.maf_0.05.assoc.txt` | `plots/water_permeability_manhattan.png` |
| `02_qq_plot.py` | GWAS品質管理用のQQ plot | （同上） | `plots/water_permeability_qq.png` |
| `03_regional_plot.py` | 指定したchromosome区間のregional association plot | GWAS summary statistics、chromosome、start/end position | Regional plot PNG |
| `04_extract_top_variants_by_region.py` | 設定済みの各可視化windowごとにtop variantを抽出 | GWAS summary statistics + `config/water_permeability_regions.toml` | `results/water_permeability/top_variants_by_region.tsv` |

これらのscriptは`src/crop_gwas_evidence/analysis/`の薄いラッパーであり、unified CLI
と同じ必須validationを実行し同じ出力を生成する。既存のcommand-line引数もそのまま。
これらのscriptは`miyagi_water_permeability`専用であり、6データセット全体には対応して
いない（6データセット対応は上記のunified CLIの`batch`/`candidates`/`report`を参照）。
`crop-gwas-analyze all`/`regions`（scratch directory向けのbundle command。前述）
とは異なり、これらのwrapperがtracked済みの`plots`/`results/water_permeability/`
artifactを既存の名前・配置のまま再生成するための正規の経路である。

この目的で実行する前にworking treeがcleanであることを確認し（`git status`）、実行後は
再生成された出力を無検討でcommitするのではなく、何が変わったかを確認すること——例えば
PNGについては`git diff --stat -- plots results`、
`results/water_permeability/top_variants_by_region.tsv`についてはbyte-for-byteの
`cmp`など:

```bash
python scripts/01_manhattan_plot.py
python scripts/02_qq_plot.py
python scripts/03_regional_plot.py \
  --input data/raw/mapped_to_Miyagi_water_permeability.maf_0.05.assoc.txt \
  --chrom Chr07 \
  --start 5000000 \
  --end 7000000 \
  --output plots/water_permeability_Chr07_5_7Mb_regional.png \
  --title "Water Permeability GWAS: Chr07 5-7 Mb"

python scripts/03_regional_plot.py \
  --input data/raw/mapped_to_Miyagi_water_permeability.maf_0.05.assoc.txt \
  --chrom Chr07 \
  --start 32000000 \
  --end 33500000 \
  --output plots/water_permeability_Chr07_32_33_5Mb_regional.png \
  --title "Water Permeability GWAS: Chr07 32.0-33.5 Mb"

python scripts/03_regional_plot.py \
  --input data/raw/mapped_to_Miyagi_water_permeability.maf_0.05.assoc.txt \
  --chrom Chr09 \
  --start 27000000 \
  --end 30000000 \
  --output plots/water_permeability_Chr09_27_30Mb_regional.png \
  --title "Water Permeability GWAS: Chr09 27-30 Mb"

python scripts/03_regional_plot.py \
  --input data/raw/mapped_to_Miyagi_water_permeability.maf_0.05.assoc.txt \
  --chrom Chr05 \
  --start 500000 \
  --end 1500000 \
  --output plots/water_permeability_Chr05_0_5_1_5Mb_regional.png \
  --title "Water Permeability GWAS: Chr05 0.5-1.5 Mb"

python scripts/03_regional_plot.py \
  --input data/raw/mapped_to_Miyagi_water_permeability.maf_0.05.assoc.txt \
  --chrom Chr11 \
  --start 7000000 \
  --end 17000000 \
  --output plots/water_permeability_Chr11_7_17Mb_regional.png \
  --title "Water Permeability GWAS: Chr11 7-17 Mb"

python scripts/04_extract_top_variants_by_region.py
```

## 開発者向け：実データでのsmoke test

`crop-gwas-analyze all`を実データの`data/raw/`ファイルに対してscratch directoryへ
出力してsmoke testし（`plots/`や`results/`へ直接出力しない）、tracked済みファイルと
比較する:

```bash
OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze all --output-dir "$OUTPUT_DIR"
find "$OUTPUT_DIR" -maxdepth 1 -type f -print
cmp "$OUTPUT_DIR/top_variants_by_region.tsv" \
    results/water_permeability/top_variants_by_region.tsv
```

`$OUTPUT_DIR`下のregional/Manhattan/QQのPNGは、tracked済みの`plots/`ファイルと目視で
比較する（寸法・内容）。本リポジトリはPNGのbyte-for-byte一致は主張せず、TSVの一致と
PNGの寸法・内容の一致のみを主張する。

これは正確性の確認であり、性能ベンチマークではない。本リポジトリの履歴（Issue/PR説明）
のどこかに記録されているwall-time・peak-memoryの数値は、その検証を実行した特定の
マシン上での実測値であり、1データセットずつ処理することでメモリに問題なく収まることを
確認するために記録したものに過ぎない——他の環境に対する性能保証・SLAでは決してない。

`batch`/`candidates`/`report`の6データセット全体に対する実データsmoke testについては、
それぞれ[6データセット一括解析](batch.md)、
[関連シグナルの整理と候補SNP優先順位付け](candidates.md)、
[解析結果レポートと監査パッケージ](report.md)の各節を参照。
