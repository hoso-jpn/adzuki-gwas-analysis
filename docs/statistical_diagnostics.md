# 統計診断

`crop-gwas-analyze diagnostics`（[Issue #7](https://github.com/hoso-jpn/crop-gwas-evidence/issues/7)）
は、検証済みの`pval`列に対してBonferroni family-wise error rate（FWER）補正、
Benjamini-Hochberg false discovery rate（FDR）補正、遺伝的インフレ係数（lambda_GC）を
計算する。これは**既に公開済みのGWAS summary statisticsに
対するpost-hoc診断であり、GWASの再実行ではない**。population structure、kinship、
batch effectの再補正も行わない。

## 多重検定のfamily定義

familyは「**1つの`dataset_id` × manifestが宣言する`pvalue_columns.primary`列
（`pval`） × その1ファイルでschema v1検証を通過した全variant**」に固定される。
6つのDryadファイルを結合しない、Miyagi/Shumariを結合しない、3形質を結合しない、
post-hoc visualization regionを独立familyとして扱わない、`p_wald`/`p_score`を
`pval`の代わりに使わない。実装はmanifestオブジェクトから補正対象列名を読み取り
（`"pval"`のハードコードではない）、実際にloadしたp-value数がschema v1検証で
実カウントされた行数と一致することを検証する（`manifest.toml`の`row_count`を
無条件に信用しない）。

## Bonferroni補正

family-wise alphaの既定値は`0.05`。しきい値は`alpha / m`（`m`はfamilyの検定数）で、
`p <= alpha / m`（同値として`min(p * m, 1.0) <= alpha`）を満たすvariantが有意となる。
これは**そのデータセット自身の多重検定family専用のしきい値**であり、universalな
genome-wide significanceのしきい値ではない。またSNP間のlinkage disequilibrium（LD）
による補正は行っていない（`m`はLD-prunedされたeffective test countではなく生の
variant数）ため、保守的（conservative）になり得る。

## Benjamini-Hochberg FDR補正

`scipy.stats.false_discovery_control(pvalues, method="bh")`で計算する。補正後p-value
列は`pval_bh`で、これはBH-adjusted p-valueであり、**Storey-style q-value（別の推定量）
ではない**——本リポジトリではq-valueと呼称しない。`bh_raw_p_cutoff`は棄却された
variantのうち最大の生`pval`値、discoveryが0件の場合は空欄。

**依存構造に関する条件:** 元のBenjamini & Hochberg (1995)のFDR保証は独立性の下で成立し、
Benjamini & Yekutieli (2001)がpositive regression dependency on a subset（PRDS）の
下へ拡張した——これは「任意の依存構造」よりも狭い特定の条件である。本データセットの
SNPはlinkage disequilibriumにより相関しており、本リポジトリは`pval`がPRDSを満たすことを
**証明していない**。任意の依存構造下でのFDR制御を主張せず、1995年（独立性）と2001年
（PRDS）の結果を混同せず、Benjamini-Yekutieli補正自体は実装していない。

## 遺伝的インフレ係数（lambda_GC）

```
chi2_values     = scipy.stats.chi2.isf(pvalues, df=1)
expected_median = scipy.stats.chi2.ppf(0.5, df=1)
lambda_gc       = median(chi2_values) / expected_median
```

小さいp-valueでのcatastrophic cancellationを避けるためsurvival function側（`isf`）を
使用し、`-2 * log(p)`による近似は使わず、`expected_median`を固定値へ丸めず、
`p == 1`は`chi2 == 0`へ対応させる。lambda_GCは**診断値としてのみ**報告される:
本リポジトリのどこにおいても検定統計量やp-valueをlambda_GCで除算せず、
genomic-control補正済みp-valueも生成しない。lambda_GC単独では、population
stratification・kinship・batch effectのいずれが inflation の原因であるかを
確定・除外できない——polygenicity（多遺伝子性）もGWASの検定統計量を膨張させ、
lambda_GC単独ではconfoundingと区別できない（Bulik-Sullivan et al. 2015,
"LD Score Regression Distinguishes Confounding from Polygenicity"）。この区別を
可能にするLD Score regressionは、本リポジトリが個体別遺伝型もLD referenceも
持たないためscope外。

**`df=1`という仮定の根拠（正確に記載する）:** Dryadのデータセットmetadataは本archiveの
GWASがGEMMAで実行されたことを示し、Dryadのデータ辞書は`pval`をlikelihood-ratio-test
（LRT）p-valueと定義し、GEMMAのunivariate linear mixed model（出力列が本データセットの
schemaと厳密に一致する）は各SNPについて単一のスカラー効果`beta`を`H0: beta = 0`対
`H1: beta != 0`で検定し、`df=1`はこの単一自由パラメータの検定定式化から導かれる。
**論文本文のMethods/Supplementary Methodsは未確認**（`science.org`は`403 Forbidden`を
返し、アクセス可能なpreprintも見つからなかった）。したがって`df=1`は確認済みの出力契約と
GEMMAのモデル文書に基づく明示的な解析上の仮定であり、論文自体を読んで確認された事実
ではない。`df=1`と矛盾する情報が後日見つかった場合、lambda_GCは再評価されなければ
ならない。

## 実測値はその計測を行った1台のマシンの参考値に過ぎない

`diagnostics`について記録されているwall-time・peak-RSSの数値（Issue #7のPR説明内など）は、
ある1台のLinux x86_64マシン上のある1時点での実測値であり、1データセットの計算がメモリに
問題なく収まることを確認するために記録したものに過ぎない。パフォーマンスベンチマークでは
なく、他の環境について何かを保証するものでもない。
