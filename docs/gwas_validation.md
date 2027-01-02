# 個体別GWASの検証経路（#31）

実運用での利用承認とは別に、事前指定のsimulationと外部結果の比較を再現可能に実行する。
実コホート・実参照での照合は未実施。外部エンジン（FaST-LMM、GEMMA）とは合成データでのみ
照合した（[外部エンジンとの突き合わせ](engine_comparison.md)）。合成試験だけでは
`commercial_status=not_validated`を変更しない。

## LOCO

個体別GWASのrun TOMLに `kinship_mode = "loco"` を指定すると、検定する染色体上の
全QC通過マーカーを除いてKを作り、染色体別に帰無REML共分散を推定する。元のglobal動作は
既定値として維持する。除外後に多型マーカーが2つ未満なら停止し、globalへfallbackしない。
LOCO v1は `n_pcs=0` を必要とする。集団構造を無視してよいという意味ではなく、
必要な独立共変量と適用可否を解析計画で決定する。

`model.json.loco_models`に染色体、背景マーカー数、共分散比、境界解を記録する。
`kinship.npy`は従来互換のglobal Kで、LOCO検定に使ったKそのものではない。LOCO Kは
固定された入力/QC/染色体除外規則から再構成する。単一の`covariance_ratio`はLOCOではnull。
`ploidy=2`、`observation_design="one_observation_per_sample"`以外の宣言は拒否する。
反復区画/環境調整は別の表現型前処理契約を経由し、行を独立個体として追加しない。

## 事前固定simulation

```bash
MPLBACKEND=Agg uv run python -m crop_gwas_evidence.gwas_validation simulate \
  --plan-path config/calibration.example.json --output-dir /case/calibration
```

設定例の数値は実運用の判定基準ではない。用途に応じて評価前にseed、反復数、標本/マーカー数、
有意水準、帰無棄却率の95% Wilson上限と検出力下限の基準を固定する。
帰無、集団構造、局所効果、欠測、低頻度、遺伝分散0の境界シナリオに加え、
proximal contaminationを再現する`proximal_ld_null`/`proximal_ld_effect`を全件実施する。
前者6件はGaussian random effectを背景Kから生成する。proximal 2件では、検定染色体上の
マーカーを隣接アレルのコピーで連鎖させ（LD）、局所効果は検定マーカー自身ではなく
LD内の隣接マーカーに置き、polygenic効果は他染色体のマーカー効果の和として与える。
検定マーカーはタグにすぎないため、`proximal_ld_effect`では真の係数を定義せず、
効果bias/coverageは`null`とする。生の表現型をshuffleしない。

各反復の同じ表現型にglobal KとLOCO Kの両方を当てはめ、`replicates.tsv`の
`kinship_mode`列と`calibration.json`の`scenarios`（シナリオ×modeごと）に並べて記録する。
計画の`kinship_mode`は判定対象のmode（`declared_kinship_mode`）を宣言するだけで、
`simulation_criteria_met`はそのmodeの行だけから決まる。もう一方のmodeの結果は比較の
根拠として残すのみで、個体別GWASの既定値（global）を変更しない。

1反復につき事前指定した1マーカーを検定する。独立simulation反復を分母にして棄却率、
95% Wilson区間、効果bias、95%効果区間のcoverage、境界解の件数を保存する。
これはgenome-wide FWER、任意の試験設計、実集団の精度の検証ではない。
標的が単型などで検定できなかった反復は除外を報告し、そのシナリオを合格にしない。
CIの少数反復fixtureは処理/判定の回帰検査のみ。

## 外部結果比較

個体別GWASのrunを外部エンジンと比べるときは、入力の書き出し、許容差の事前固定、判定までを通す
[`engine_comparison`](engine_comparison.md)を使う。以下の`compare`は、その中でも使う
正規化済み結果どうしの比較である。

`gwas_validation compare --left normalized.tsv --right external-normalized.tsv
--plan-path comparison.json --output-dir /case/comparison`を使用する。
外部エンジン結果は既存`external_summary`で明示的に正規化してから渡す。
必須列はchr/pos/ref/alt/effect_allele/other_allele/beta/se/neg_log10_pvalue。
variant集合とeffect方向の不一致は拒否し、推測flipしない。

比較計画JSONはschema_version=1、両TSVのleft_sha256/right_sha256、
beta_atol/se_atol/logp_atolとleft_contract/right_contractを要求する。
各contractはdataset_id/assembly_id/input_genotypes_sha256/input_phenotypes_sha256/
covariates_sha256/model/covariance_strategy/test/effect_encoding/engine/version/license/data_scope
を非空文字列で宣言する。data_scopeはsynthetic/public/private。
エンジン名/version/license以外の条件が異なる場合は`not_comparable`となり、数値差だけを保存する。
同一engine名同士（version違いを含む）や同一ファイルの比較で数値が許容差内に一致した場合は
`not_independent`（再現性の確認であり独立照合ではない）、許容差を超えた場合は`failed`となる。
独立engineで許容差内に一致した場合のみ`passed`。

比較artifactの一致は外部エンジンの実行そのものの証明ではない。原runの入力hash・実行版・
モデル・アレル契約・ログを別途保存し、担当者が確認する。独立エンジン照合、実コホート/参照、
予定規模の資源測定、担当者reviewが揃うまでは#31の実運用への受入は未完了。
