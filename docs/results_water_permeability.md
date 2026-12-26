# 代表的な解析結果：Miyagi water permeability

以下はこのリポジトリにcommitされている代表的な図・表であり、`miyagi_water_permeability`
データセットを例としたものである。**一方、[CLI](usage.md#cli)（`batch`/`candidates`/`report`を
含む）自体は、manifestに登録された6 GWAS dataset全てのbatch解析に対応している** ——
以下の代表例は、ソフトウェアの対応範囲がwater permeabilityのみに限定されることを
意味しない。

## Manhattan plot

![Water permeability Manhattan plot](../plots/water_permeability_manhattan.png)

## QQ plot

![Water permeability QQ plot](../plots/water_permeability_qq.png)

## Region別top variant

> 注: 以下のregional windowはManhattan plotの目視確認に基づきpost-hoc（事後的）に
> 選定されたものであり、可視化目的のみに用いる。独立に確立されたQTL区間として
> 解釈しないこと。

| Region | Chr | Position | Beta | p-value |
|---|---|---|---|---|
| Chr07 5-7 Mb | Chr07 | 6,112,438 | 0.205 | 1.95e-14 |
| Chr05 0.5-1.5 Mb | Chr05 | 773,719 | 0.224 | 6.71e-13 |
| Chr11 7-17 Mb | Chr11 | 16,588,878 | 0.148 | 3.82e-10 |
| Chr07 32.0-33.5 Mb | Chr07 | 32,805,358 | 0.131 | 6.93e-09 |
| Chr09 27-30 Mb | Chr09 | 28,421,501 | 0.098 | 3.03e-08 |

注: Beta値は、元のGWAS summary statisticsに記録されているlinear mixed modelによる
effect size推定値である。表現型のスケール・厳密な解釈は元データセットの定義に従う。

## Regional plots

### Chr07: 5–7 Mb

![Chr07 5-7 Mb regional plot](../plots/water_permeability_Chr07_5_7Mb_regional.png)

### Chr07: 32.0–33.5 Mb

![Chr07 32.0-33.5 Mb regional plot](../plots/water_permeability_Chr07_32_33_5Mb_regional.png)

### Chr09: 27–30 Mb

![Chr09 27-30 Mb regional plot](../plots/water_permeability_Chr09_27_30Mb_regional.png)

### Chr05: 0.5–1.5 Mb

![Chr05 0.5-1.5 Mb regional plot](../plots/water_permeability_Chr05_0_5_1_5Mb_regional.png)

### Chr11: 7–17 Mb

![Chr11 7-17 Mb regional plot](../plots/water_permeability_Chr11_7_17Mb_regional.png)

## post-hoc visualization regionについて

上記5つのchromosome windowおよび
[`config/water_permeability_regions.toml`](../config/water_permeability_regions.toml)に
定義されているwindowは、genome-wide Manhattan plotの目視確認によりpost-hocに選ばれた
ものである。**独立に確立されたQTL区間ではなく**、**LD blockでもなく**、いかなる
linkage解析・fine-mapping解析の出力でもない——可視化上の便宜としてのみ扱うこと。

## `results/water_permeability/top_snps.tsv`について

このファイルの生成規則は**未確認**である。このリポジトリのGit履歴上、このファイルを
生成したスクリプトは存在せず、本ドキュメント・関連issueもその再構築・再生成を試みない。
scope外の、未解決の論点として引き続きトラッキングする。
