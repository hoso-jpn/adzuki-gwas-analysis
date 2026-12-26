# 6データセット一括解析

`crop-gwas-analyze batch`（[Issue #9](https://github.com/hoso-jpn/crop-gwas-evidence/issues/9)）
は、`manifest.toml`に登録された**全データセット**を、その
ファイル自身の宣言順のまま、1コマンドでManhattan + QQ + Bonferroni/BH-FDR/lambda_GC
診断まで処理する。これは本リポジトリが公開GWAS datasetごとに生成する標準的・監査可能な
成果物セットである。この上に候補SNP抽出（`--clustering-distance`によるopt-in。
[関連シグナルの整理と候補SNP優先順位付け](candidates.md)参照）
と顧客向けレポート生成（[顧客向けレポートと監査パッケージ](report.md)参照）が実装されている。
フランキングSNP抽出等は未実装のfollow-up。

## 1データセットにつきvalidation 1回・load 1回

6データセットそれぞれについて、`batch`はschema v1検証をちょうど1回、analysis用
DataFrameのloadをちょうど1回行い、そのDataFrameをManhattan plot・QQ plot・診断計算の
すべてで使い回す——同じファイルを2回目以降の成果物のために再検証・再loadすることはない
（`manhattan`/`qq`/`diagnostics`を個別に3回呼び出すとそうなってしまう）。2つ以上の
データセットのDataFrame・p-value配列・adjusted p-value配列が同時にメモリ上へ保持される
ことはない：各データセットの4ファイルが書き出された後は、そのデータセットの小さな結果
（スカラー値と出力相対パス）だけが次のデータセットの処理が始まる前まで残る。

## 各データセットは独立した多重検定family

[`diagnostics`](statistical_diagnostics.md)と全く同様に、各データセットのfamilyは**その1つの`dataset_id` ×
`pval` × そのファイル自身でschema v1検証を通過したvariant**であり、他の5つとは
独立に計算・記録される。`batch`の実行は6ファイルを結合せず、Miyagi/Shumariを結合せず、
3形質を結合せず、6データセットの行数合計を共通の補正familyとして扱わない。その合計
——`miyagi_water_permeability`（1,741,385）、`miyagi_red_seedcoat`（1,255,203）、
`miyagi_mottled_black_seedcoat`（1,255,203）、`shumari_water_permeability`
（1,471,837）、`shumari_red_seedcoat`（1,232,183）、`shumari_mottled_black_seedcoat`
（1,232,183）で**8,187,994**行——は`batch_summary.tsv`上、処理件数の単純合計としてのみ
報告され、いかなるBonferroni/BH計算の`m`としても使われない。Miyagi座標とShumari座標は
`batch`の出力のどこにおいても比較されない。

## plotタイトルはtrait・reference genomeを反映する

各データセットのManhattan/QQタイトルはmanifestの`trait`/`reference`フィールドから
組み立てられる（`dataset_id`の文字列分割ではない）。固定のtrait表示名は以下の通り。

| `trait` | 表示名 |
|---|---|
| `water_permeability` | Water Permeability |
| `red_seedcoat` | Red Seed Coat Color |
| `mottled_black_seedcoat` | Mottled Black Seed Coat Color |

例えば`miyagi_water_permeability`はManhattan plotに`Water Permeability GWAS
(Miyagi reference)`、QQ plotに`QQ Plot: Water Permeability GWAS (Miyagi reference)`
というタイトルを表示する。単体の`manhattan`/`qq`subcommandとlegacyな
`scripts/01`-`04`は、`batch`の影響を受けず既存の既定タイトルのまま。

## 出力構成とtransaction semantics

```text
<output-dir>/
├── batch_summary.tsv
├── miyagi_water_permeability/       (4ファイル: _manhattan.png, _qq.png, statistical_diagnostics.tsv, significant_variants.tsv)
├── miyagi_red_seedcoat/             (4ファイル)
├── miyagi_mottled_black_seedcoat/   (4ファイル)
├── shumari_water_permeability/      (4ファイル)
├── shumari_red_seedcoat/            (4ファイル)
└── shumari_mottled_black_seedcoat/  (4ファイル)
```

合計25ファイル（6 × 4 + 1）。`--clustering-distance`を指定した場合、各データセット
directoryに3ファイル追加され合計43ファイルとなる（`schema_version`は2に切り替わる。
詳細は[`batch`のopt-inスキーマ](candidates.md#batchのopt-inスキーマ)を参照）。全体は`--output-dir`と
同階層のstaging directoryへ一旦構築され、6データセットすべてと`batch_summary.tsv`が
成功して初めて所定の場所へ移動する。途中で失敗した場合（不正な
`--alpha`/`--fdr-level`/`--threshold`、validation失敗、行数不一致、plot/TSV書き込み
エラーなど）はstaging directoryを削除し`--output-dir`は変更されない——完成しているように
見える中途半端なbatchが残ることはない。

`batch_summary.tsv`は1データセット1行（manifest順）で、`statistical_diagnostics.tsv`と
同じ診断列に加え、`reference`、`trait`、`visualization_threshold`、4つのartifactパス
（`manhattan_path`、`qq_path`、`diagnostics_path`、`significant_variants_path`）を持つ
——常に`--output-dir`からの相対POSIXパスで、絶対パスやホスト固有のパスにはならない。

## 実データでのsmoke test：常にscratch directoryを使う

```bash
SMOKE_OUTPUT_DIR="$(mktemp -d)"
MPLBACKEND=Agg uv run crop-gwas-analyze batch --output-dir "$SMOKE_OUTPUT_DIR"
```

`--output-dir`を`plots/`や`results/`へ直接向けないこと。`batch`実行について記録される
wall-time/peak-RSSの数値は、それを計測したその1台のマシン上での参考値であり、他の環境
に対する性能保証・SLAではない。
