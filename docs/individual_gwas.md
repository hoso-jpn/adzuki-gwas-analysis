# 個体別データによる量的形質 GWAS v1

Issue #15。公開 Dryad summary の再解析とは別の入口で、利用許可のある個体データを
入力する。CI の入力は一時ディレクトリに生成する合成データだけである。
実コホート、Miyagi/Shumari の実配列、Seedcore-01 の実機性能は未検証。

## 入力と実行

```bash
uv sync --locked
MPLBACKEND=Agg uv run python -m crop_gwas_evidence.individual_gwas \
  --genotypes cases/example/genotypes.tsv --phenotypes cases/example/phenotypes.tsv \
  --samples cases/example/samples.tsv --variants cases/example/variants.tsv \
  --config-path cases/example/run.toml --bundle-path cases/example/reference/reference_bundle.toml \
  --output-dir deliveries/example-gwas
```

TSV はUTF-8、IDは文字列。`001` と `1` は別ID、`NA` はsample IDとして有効。
行の位置ではなくIDで結合する。3つのsample ID集合は完全一致が必要で、黙って内結合しない。

| 入力 | 必須列・条件 |
|---|---|
| genotypes.tsv | `sample_id`、その後に各 `marker_id` の列。セルはリテラル `0`/`1`/`2`/`NA`（ALT dosage）。VCF直読、dosage確率、倍数性変更は未対応 |
| phenotypes.tsv | `sample_id,trait,value,unit`。個体（系統）ごとに1値、有限数、同一trait/unit。欠測や重複は拒否。系統平均・BLUEは`n_observations`列が必須（下記）。二値形質は `trait_type = "binary"` の場合のみリテラル `0`/`1`（下記） |
| samples.tsv | `sample_id,cohort_id` と指定した数値共変量。コホートは1つ。欠測を拒否 |
| variants.tsv | `marker_id,chr,pos,ref,alt,assembly_id`。1-based SNP、明示REF/ALTをFASTAで確認。重複変異・マーカー・別assemblyは拒否 |
| reference bundle | #12 の検証済みバンドル。dataset/reference/assembly/speciesが一致すること |

共変量は解析担当者が試験設計から指定する。カテゴリ変数は基準水準を除くダミー列を
事前に作る。切片は自動追加するため、全てのカテゴリ水準を追加して共線性を作らない。
反復測定、多環境のランダム効果、順序形質、G×E、空間補正はこのモデルの対象外。二値形質は後述の「二値形質（実験的）」節の経路のみ。
異なる試験を同一個体の独立観測として投入しない。試験計画からの自動モデル選択は行わない。
反復・多環境の試験は、事前に計算した系統平均またはBLUEを1系統1値として入力する（次節）。

## 系統平均・BLUEの入力（#42）

`observation_design = "line_mean"` を指定すると、`value` を反復・環境をまとめた1系統1値として
受け付ける。この場合、平均化の方法と由来を `[phenotype_summary]` 表で**すべて**宣言する。
1つでも欠けた設定、未知の項目、`[phenotype_summary]` の無い `line_mean` は拒否する。

```toml
observation_design = "line_mean"

[phenotype_summary]
averaging_method = "blue"            # "arithmetic_mean" または "blue"
summary_model = "value ~ line + environment + environment:block; line fixed"
software = "stage-1 software and version"
source_reference = "per-plot table identifier"
source_sha256 = "<per-plot元データのSHA-256（小文字64桁）>"
environments = ["2023-site-A", "2024-site-B"]
```

- phenotypes.tsv に `n_observations`（各系統の平均に使った観測数、正整数）列を必須とする。
- 既定の `one_observation_per_sample` で `n_observations` 列に1以外の値がある場合は、
  平均値を1観測と取り違えないよう拒否する。`[phenotype_summary]` も `line_mean` 以外では拒否する。
- 系統平均・BLUEは量的形質のみ。`trait_type = "binary"` と `line_mean` の組み合わせは拒否する。
- BLUPは受け付けない。BLUPは平均へ縮小済みで、GWASのLMMで再び縮小すると効果推定が偏るため。
- 宣言内容、環境数、`n_observations` の最小・最大・合計、反復数が等しいかは
  `model.json` の `phenotype_input` と `analysis_run.json` の `parameters.phenotype_input` に記録する。
  `source_sha256` は宣言値の記録であり、元データ自体はこの入口に渡さないため照合しない。
- 第1段階（平均・BLUE）の推定誤差はGWASへ伝播しない。反復数が系統間で異なっても
  残差を重み付けしない。いずれも `model.json` の `warnings` に記録する。
- 第1段階のモデル選択（環境・ブロックを固定/ランダムのどちらにするか等）は解析担当者が行い、
  このリポジトリは選択の妥当性を検証しない。

TOML設定例（`synthetic` は合成データの例であり、実データでは確認済み情報を入力する）：

```toml
schema_version = 1
dataset_id = "synthetic_trait"
cohort_id = "synthetic-cohort"
analysis_id = "analysis-1"
reference = "Synthetic"
assembly_id = "synthetic-v1"
species = "synthetic plant"
trait = "mass"
trait_unit = "g"
trait_coding = "untransformed mass"
trait_type = "quantitative"
genotype_encoding = "ALT_0_1_2"
design_note = "one observation per sample; numeric trial block covariate"
data_scope = "synthetic"
data_use_confirmed = true
permission_reference = "synthetic fixture"
transfer_method = "local generation"
retention_policy = "test duration"
deletion_policy = "temporary directory cleanup"
output_ownership = "synthetic fixture"
covariates = ["block_numeric"]
n_pcs = 0
min_maf = 0.05
max_marker_missing = 0.1
max_sample_missing = 0.1
max_samples = 1000
max_markers = 100000
max_genotype_cells = 5000000
clustering_distance = 10000
alpha = 0.05
fdr_level = 0.05
```

利用許可、転送、保管、削除、成果物帰属の確認記録を必須とする。文字列を入力したことは
その内容をシステムが法的に確認したことを意味しない。実際の保管・削除は運用側で行う。
設定には秘密情報そのものを記載しない。

## QC・モデル・検定

sample欠測率超過は実行を中止する。markerは観測コールからMAFと欠測率を計算し、
全欠測・単型・閾値違反を除外会計に残す。残存markerの欠測はそのコホートの平均ALT dosage
`2p`で補完する。2 marker未満、定数形質、共変量rank不足、残差自由度不足は中止する。

エンジンは `numpy-scipy-null-reml-lmm-v1`。依存パッケージは既存の `uv.lock` を使用する。
モデルは `y = Cb + xβ + u + e`、`u ~ N(0, σg² K)`、`e ~ N(0, σe² I)`。
`K = ZZ' / (2 Σ p(1-p))`、`Z = G - 2p` で全QC通過markerから作る。
指定数の上位kinship PCと、平均・標準偏差で標準化した指定共変量をCへ加える。
上限は密行列実装の受付制限であり、性能保証ではない。メモリは概ねO(nm+n²)、
計算はO(n³+n²m)。設定上限を上げる前に実機で測定する。

帰無モデルのREML profile objectiveを `log(σe²/σg²) ∈ [-12,12]` で数値最適化し、
共分散比を全markerで固定して一般化最小二乗を行う。p値は二側t検定、自由度は
`n - rank(C) - 1`。共変量と共線なmarkerは検定せず理由を残す。
境界解を `null_reml_boundary` に記録する。ランダムな処理・seedはない。

この検定は**共分散推定を固定する近似**であり、GEMMAのmarker別REML/LRTでも、EMMAX本体でもない。
全markerのKには検定markerも入り、proximal contaminationにより検出力を落とす可能性がある。
LOCOと事前固定の検証runnerは[検証経路](gwas_validation.md)を参照。
合成データでの外部エンジンとの照合と、そこで分かった弱めに出る傾向は
[外部エンジンとの突き合わせ](engine_comparison.md)を参照。
外部エンジンとの実コホート照合と較正の保証は未完了。正規性、等分散、試験設計、
境界解の妥当性は解析ごとに確認する。PC固有値が重複する場合は回転が一意でなく、
異なる数値ライブラリ・ハードウェア間のbitwise一致を保証しない。

## 二値形質（実験的、#41）

種皮色（例：red / mottled）のような0/1形質は、設定で次の2項目を明示した場合だけ受け付ける。
どちらかが無い、または `binary_method` を量的形質に付けた設定は拒否する。

```toml
trait_type = "binary"
binary_method = "pql_logistic_glmm_score"
trait_coding = "1 = mottled, 0 = red"   # 1が何を表すかを必ず書く
```

- phenotypes.tsv の `value` はリテラル `0`/`1` のみ（`1.0`、`TRUE` 等は拒否）。
  case（1）とcontrol（0）はそれぞれ10個体以上を要求する。1個体1観測のみで、
  `observation_design = "line_mean"` と `[phenotype_summary]` は拒否する（系統平均の0/1は定義できない）。
- エンジンは `numpy-scipy-pql-logistic-glmm-score-v1`。モデルは
  `logit P(y=1) = Cb + u`、`u ~ N(0, τK)`。Kと共変量・PCは量的形質と同じ方法で作る（global/LOCO）。
- 帰無モデルをpenalized quasi-likelihood（PQL）で当てはめ、τをaverage-information REMLで
  更新する（[GMMAT, Chen et al. 2016](https://doi.org/10.1016/j.ajhg.2016.02.012)の定式化）。
  各markerは帰無モデルを固定したscore検定 `T = g'(y − μ̂)`、`Var(T) = g'Pg`
  （`P` は作業共分散 `Σ = W⁻¹ + τK` のREML射影）で検定する。p値は1自由度χ²（正規近似）。
- effectは `T/Var(T)` の1-step log-odds近似、SEは `1/sqrt(Var(T))`。markerごとの最尤推定ではない。
  `normalized_summary.tsv` の効果尺度はlog-oddsで、1-dfスコア検定に基づき λGC を診断値として出す。
- 選択理由：既存の量的形質経路と同じ「帰無モデルを1回当てはめ、共分散を固定してmarkerを検定する」
  構造で、kinship・PC・共変量の補正をそのまま共有できる。線形混合モデルを0/1へ当てはめる方法より
  case/control比が偏ったときの較正が良いことが報告されている（Chen et al. 2016）。
- 合成データのテスト（`tests/test_logistic_mixed_model.py`）：2集団構造で、kinshipを無視した
  スコア検定はα=0.05で偽陽性率が10%超になる設定において、本法の偽陽性率が0.025〜0.075
  （α=0.01では0.025未満）に収まること、log-OR 1.3の植込み効果をp<1e-3で10反復中7回以上検出すること、
  τ=0の境界解で独立に計算したロジスティック回帰のscore検定と一致すること、内点解がREML
  scoreの停留点かつPQLの固定点であることを確認する。
- 制約：saddlepoint近似（[SAIGE, Zhou et al. 2018](https://doi.org/10.1038/s41588-018-0184-y)）は
  未実装で、case/control比が極端に偏り、minor allele countが小さいmarkerではtype I errorが
  増える可能性がある。markerごとのτ再推定、Firth補正、順序形質は未対応。実コホートや外部エンジン
  （GMMAT/SAIGE）との照合は未実施。`model.json` に `status = "experimental"` と警告を記録する。

背景となる分散成分法は [Kang et al. 2010](https://pubmed.ncbi.nlm.nih.gov/20208533/)、
relationship matrixの構成は [VanRaden 2008](https://pubmed.ncbi.nlm.nih.gov/18946147/) を参照。
これらの論文の性能は本実装の性能検証を代替しない。

## 出力・接続・検証

- `association_results.tsv`: エンジンのbeta、SE、pと元の-log10(p)、ALT方向、n。
- `normalized_summary.tsv`, `candidate_snps.tsv`: #20と同じ列契約。候補は#13のcontextへ接続可能。
- `sample_qc.tsv`, `marker_qc.tsv`, `excluded_rows.tsv`: 分母と除外理由。nは補完後の解析個体数、観測コール数はmarker QCに別記。
- `kinship.npy`, `sample_order.tsv`, `pc_scores.tsv`, `model.json`: 個体順、行列、PC、変換、エンジン条件。
- `manhattan.png`, `qq.png`, `statistical_diagnostics.json`, `analysis_report.md`: 独立した1 familyのBonferroni/BHと物理距離候補。λGCは診断値として出し、p値の補正には使わない。
  量的形質では、t検定の両側p値を自由度1のχ²値に換算して求める（中央値の比。`basis` に記録する）。検定統計量そのものがχ²に従うという意味ではない。
- `analysis_run.json`, `bundle_contract.json`: 入力hash・実装/環境・成果物hash。原データはコピーしない。

実行失敗時は完成品を出さず、既存の非空出力先は上書きしない。個体ID・kinship・測定値を含む
出力は非公開の作業領域で扱い、公開Gitに追加しない。既存6 datasetへ混合しない。
正のALT betaは形質値の増加であり、有利アレルや原因変異を意味しない。

テストはK=Iでの独立OLS比較、直接行列計算のGLS比較、誤入力拒否、64個体の植込み効果、
QC除外、補正・図・候補・来歴、同条件の結果再現を確認する。Seedcore-01測定と実験検証は含まない。
