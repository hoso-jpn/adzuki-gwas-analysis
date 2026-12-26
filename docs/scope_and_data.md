# 対象データ・スコープ・入力契約

## 対象作物とスコープ

- 対象は、遺伝型をALTアレルのdosage 0/1/2で表せる**二倍体作物**である。
  この前提はツール名ではなく、README・本ドキュメントと各入力契約で明示する。
- 公開データで検証済みの実例は現在アズキ（*Vigna angularis*、Chien et al. 2025 / Dryad）のみ。
  同梱のmanifest・設定例・参照ゲノム（Miyagi／Shumari／Longxiaodou 4）はアズキ固有のものである。
  他作物への適用は、その作物の入力契約と参照資産を用意し検証してから行う。
- 倍数体作物（dosage 0〜4以上を持つ作物など）は現時点では対象外。

## 解析対象データ

| 項目 | 内容 |
|---|---|
| 論文 | Chien et al. 2025, *Science* 388: eads2871 |
| DOI | https://doi.org/10.1126/science.ads2871 |
| Dryad | https://datadryad.org/dataset/doi:10.5061/dryad.8w9ghx3xv |

対象は以下の6 GWAS dataset（2参照ゲノム × 3形質）。

```text
Miyagi
  - water_permeability（吸水性）
  - red_seedcoat（赤色種皮）
  - mottled_black_seedcoat（斑紋黒色種皮）

Shumari
  - water_permeability
  - red_seedcoat
  - mottled_black_seedcoat
```

**MiyagiとShumariは異なる参照ゲノム座標系である。** 両者の座標を直接比較・統合すること
（liftoverなしでの座標変換や、同一chromosome番号・position値を同一locusとして扱うこと）は
行わない。姉妹リポジトリ [crop-variant-pipeline](https://github.com/hoso-jpn/crop-variant-pipeline)
が用いるLongxiaodou 4を含めると、Miyagi / Shumari / Longxiaodou 4は互換性のない3つの座標系
であり、このリポジトリの6 GWAS datasetはLongxiaodou 4を使用していない。

## 科学的な適用範囲と制約

以下は既存のDryad summary解析経路の制約。個体別GWASのモデル制約は専用文書[量的形質GWAS v1](individual_gwas.md)を参照。

- **GWASを再実行していない。** 公開済みsummary statisticsのpost-hoc再解析・可視化のみ。
- `pval`は常にlikelihood-ratio-test（LRT）p-value（Dryadのデータ辞書による定義）。
  `p_wald`/`p_score`も検証対象だが、primary statisticとしては使用しない。
- Manhattan/regional plotの`1e-5`線は**legacy visualization threshold**であり、
  Bonferroni補正済み・genome-wide significanceのしきい値ではない。
- 関連シグナル（association signal）は**物理距離クラスタのみ**。LD block（連鎖不平衡ブロック）
  でも、独立に確立されたQTL区間でも、fine-mappingの結果でもない
  （個体別遺伝型が無いためLDを計算できない）。
- lead variantはcausal variant（原因変異）ではない。
- candidate（候補SNP）はcausal variant・検証済み育種マーカー（validated breeding marker）
  ではない。
- `priority_tier`はdownstream validation priority（検証優先度）であり、生物学的重要度
  ランキングでもcausal probability（原因である確率）でもない。
- BH-adjusted p-value（`pval_bh`）はStorey q-valueとは異なる推定量であり、そう呼ばない。
- lambda_GCは診断統計量に過ぎない。population stratification（集団構造）の有無、
  over-correction（過剰補正）、batch effect、polygenicity（多遺伝子性）のいずれかを
  lambda_GC単独から断定しない。

## 入力データ契約とmanifest

[Issue #1](https://github.com/hoso-jpn/crop-gwas-evidence/issues/1) /
[PR #2](https://github.com/hoso-jpn/crop-gwas-evidence/pull/2)で、machine-readableな
manifest（`manifest.toml`）とschema validator（`src/crop_gwas_evidence/`）が
追加された。上記Dryad datasetの6つのGWAS summary-statisticsファイル全て（3形質 × 2
参照ゲノム：Miyagi、Shumari）をカバーする。完全な契約——6データセットの一覧、
Miyagi/Shumari（およびLongxiaodou 4）が互換性のない座標系である理由、`pval`が本
リポジトリのprimary statisticとして採用されているlikelihood-ratio-test p-valueである
理由、生データの入手・checksum検証方法、validatorの実行方法——は
[`docs/gwas_input_contract.md`](gwas_input_contract.md)を参照。生データはこの
リポジトリへ一切commitされない。

[Issue #3](https://github.com/hoso-jpn/crop-gwas-evidence/issues/3)は
`miyagi_water_permeability`専用[legacy script](usage.md#legacy-scripts)をこのvalidator/loaderへ移行した
（他の5データセットへのlegacy script移行は行っていない。ただしunified CLIの
`batch`/`candidates`/`report`は6データセット全てに対応済み——
[CLI](usage.md#cli)節を参照）。

```bash
uv sync --locked
uv run crop-gwas-validate --manifest manifest.toml --data-dir data/raw
```
