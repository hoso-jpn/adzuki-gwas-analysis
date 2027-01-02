# 外部エンジンとの突き合わせ（#31）

個体別GWASの自作エンジン（`numpy-scipy-null-reml-lmm-v1`、量的形質）の計算を、独立した
外部のGWASツールと同じ入力で比べる経路。合格の基準は、実データで外部ツールを動かす前に
`config/engine_comparison_criteria.json` へ固定してある。

**現在の状態：合成データでの照合だけが済んでいる。実コホートでの照合は未実施。**
どの結果でも `commercial_status` は `not_validated` のままで、#31の受入完了を意味しない。

## 比べる相手

| ツール | 自作エンジンとの関係 | 期待する結果 |
|---|---|---|
| [FaST-LMM](https://github.com/fastlmm/FaST-LMM) 1.1.1（Apache-2.0） | 同じ推定方法。分散の比をmarkerなしのモデルで1回だけ推定し、全markerで固定する | 数値の一致（`null_fixed`） |
| [GEMMA](https://github.com/genetics-statistics/GEMMA) 0.98.5（GPL-3.0以降） | 違う推定方法。markerごとに分散の比を推定し直す | 順位、効果の向き、結論の一致（`per_marker`）。数値の一致は求めない |

どちらもこのパッケージの依存には入れない。別の環境か外部の実行ファイルとして動かす。
`scripts/external_engines/` の実行スクリプトは `crop_gwas_evidence` をimportせず、
欠測の補完とkinshipの計算も、そのスクリプトかツール自身が行う。
自作エンジンのkinshipを渡すと、kinshipの誤りが両方に入り、比べても見つからないためである。
例外は主成分で、`n_pcs` を使ったrunでは自作エンジンの主成分を共変量として渡す
（`request.json` の `principal_components` に記録する）。

## 手順

```bash
# 1. 量的形質の個体別GWASを通常どおり実行する（docs/individual_gwas.md）。出力を cases/example/run とする

# 2. 同じ入力を、ツールに依存しない形で書き出す
uv run python -m crop_gwas_evidence.engine_comparison prepare \
  --run-dir cases/example/run --genotypes cases/example/genotypes.tsv \
  --phenotypes cases/example/phenotypes.tsv --samples cases/example/samples.tsv \
  --variants cases/example/variants.tsv --output-dir cases/example/request

# 3. 外部ツールを動かす（GEMMAは別途導入した実行ファイルを使う）
uv run --script scripts/external_engines/run_fastlmm.py cases/example/request cases/example/fastlmm
uv run python scripts/external_engines/run_gemma.py cases/example/request cases/example/gemma

# 4. 固定した基準で判定する
uv run python -m crop_gwas_evidence.engine_comparison evaluate \
  --run-dir cases/example/run --request-dir cases/example/request \
  --engine-dir cases/example/fastlmm \
  --criteria-path config/engine_comparison_criteria.json --output-dir cases/example/vs-fastlmm
```

- `prepare` は、渡した入力がrunの計算に使われたものとSHA-256で一致しなければ止まる。
- `request` にはsample IDを書かないが、個体別の遺伝型と表現型は入る。Git管理下に置かない
  （`cases/` と `deliveries/` は `.gitignore` 済み）。
- kinshipはrunの `kinship_mode`（global／LOCO）に合わせる。
- 二値形質のrunは対象外で、`prepare` が拒否する。

## 判定

`engine_comparison.json` の `status`：

| status | 意味 |
|---|---|
| `passed` / `failed` | `null_fixed`。全markerの差が許容差に入った／入らなかった（[`gwas_validation compare`](gwas_validation.md#外部結果比較)による） |
| `concordant` / `discordant` | `per_marker`。下の基準をすべて満たした／満たさなかった |
| `inconclusive` | `per_marker`。基準は満たしたが、強いシグナルが1つも無く、向きと強さの基準を試せていない |

検定したmarkerが外部の結果に無い、runやrequestと対応しない、結果が書き換わっている場合は、
判定を出さずに失敗する。外部ツールが収束しなかったmarkerは `NA` として数え、`per_marker` でだけ、
基準の割合まで認める。

### 基準

| 対象 | 基準 |
|---|---|
| `null_fixed` | betaとSEの差が形質の標準偏差の1e-4以下、−log10(p)の差が1e-3以下 |
| `per_marker` | −log10(p)の相関が0.99以上。上位20件の重なりが8割以上。強いシグナル（−log10(p)が3以上）で効果の向きの不一致が0件。自作エンジンのほうが強く出る差が相対2%以下。自作エンジンだけがBonferroniで有意になるmarkerが0件。推定できなかったmarkerが1%以下 |

`per_marker` の強さの基準は片側である。分散の比をmarkerなしで固定すると、効果の大きいmarkerの
分散の一部が遺伝分散に入り、シグナルは弱めに出る。弱く出る側の差は不合格にせず、
`max_relative_neg_log10_pvalue_shortfall_among_strong_signals` と、GEMMAだけで有意になった
marker数として報告する。

基準値は18組の合成コホートを見て決めた。**実データの結果に合わせて変えない。** 変える必要が
出たときは、理由を記録し、変更後に別のデータで確かめ直す。

## 合成データでの確認（2027-01-02）

基準を固定したあと、`scripts/external_engines/make_synthetic_cohort.py` で新しく24組を作り
（seed 2001〜2024、60〜400 sample、1,200〜1,600 marker、global／LOCO、共変量1つ、主成分0または2、
関連なし・弱い効果・polygenic・大きい効果・遺伝率1の5形質）、判定した。

| 比べた相手 | 結果 |
|---|---|
| FaST-LMM 1.1.1 | 24組すべて `passed`。−log10(p)の差は最大3.7e-5。分散の比が探索範囲の端で止まらなかった組では最大3.2e-6 |
| GEMMA 0.98.5 | `concordant` 19組、`inconclusive` 4組、`discordant` 1組。強いシグナルで自作エンジンのほうが強く出たmarkerは0件 |

- `discordant` の1組は60 sampleで、相関が0.9898だった（基準は0.99）。基準は変えていない。
  少数sampleでは、2つの推定方法の差が大きくなる。
- 強いシグナルの−log10(p)は、GEMMAより最大43%小さかった。大きい効果があり、global kinshipを使った
  組で差が大きい。150 sampleの1組では、Bonferroniで有意なmarkerがGEMMAの11件に対して7件だった。
  **自作エンジンは強いシグナルを弱めに出し、GEMMAなら有意になるmarkerを有意としないことがある。**
- 合成データは3集団と隣接markerの連鎖だけを持つ単純な模型で、実際の育種集団の代わりにはならない。

## 言えること、言えないこと

- 言えること：上の条件の合成データで、量的形質の検定統計量の計算が、同じ推定方法の独立した実装と
  一致した。
- 言えないこと：実コホートでの一致、ほかの集団での第I種過誤や検出力、原因変異の同定、
  二値形質（`pql_logistic_glmm_score`）の計算の正しさ。二値形質はGMMATやSAIGEなど別のツールとの
  照合が要る。

CIは外部ツールを動かさない。`tests/fixtures/engine_comparison/` に置いた合成コホートと、それに対する
両ツールの実際の出力を読み、判定の動作と自作エンジンの数値の変化を検査する。
