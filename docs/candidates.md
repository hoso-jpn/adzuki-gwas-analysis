# 関連シグナルの整理と候補SNP優先順位付け

[Issue #10](https://github.com/hoso-jpn/crop-gwas-evidence/issues/10)で追加された
`crop-gwas-analyze candidates`は、1データセット自身のBonferroni∪BH有意variant
（`diagnostics`/`batch`が`significant_variants.tsv`へ書き出すのと同じ集合）を物理距離で
"signal"へクラスタリングし、育種担当者がどの候補を先に確認すべきかを決定論的・監査可能な
順序で示す。これは**既に補正済みのsummary statisticsに対するpost-hocなconsumerであり、
新しい統計検定でも、linkage disequilibrium（LD）解析でも、GWAS再解析でもない**。

```bash
CANDIDATES_OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze candidates \
    --output-dir "$CANDIDATES_OUTPUT_DIR" \
    --clustering-distance 50000
find "$CANDIDATES_OUTPUT_DIR" -maxdepth 1 -type f -print
```

`candidates`は`diagnostics`と同様に自己完結的である：データセットの検証とloadをそれぞれ
1回行い、同じBonferroni/BH/lambda_GC診断を計算したうえで、`statistical_diagnostics.tsv`、
`significant_variants.tsv`、`association_peaks.tsv`、`candidate_snps.tsv`、
`candidate_ranking.tsv`の5ファイルを書き出す——常にその実行自身の`--alpha`/`--fdr-level`
と整合しており、別の（パラメータが異なるかもしれない）`diagnostics`実行の古いファイルを
読み返すことはない。

`crop-gwas-analyze batch --clustering-distance N`は、同じ3つのcandidateファイルを
6データセットそれぞれのdirectoryへ追加的に生成する（合計43ファイル）。**`batch`から
`--clustering-distance`を省略した場合、既存の25ファイル出力・`schema_version=1`は
完全に不変**——候補抽出はopt-inであり、他のsubcommandの既定動作を変更しない。

## 科学的な適用範囲——出力を解釈する前に必ず読むこと

本リポジトリには個体別遺伝型データが無いため、**ここでlinkage disequilibrium（LD）を
計算することはできない**。この制約を踏まえ、

- "signal"は**物理距離クラスタのみ**である——同一データセット・同一chromosome上で、
  `--clustering-distance`（bp）以内の間隔にある有意variantを連鎖的にマージしたもの
  （signal内の他のいずれかのvariantとの距離が基準であり、signal内の最初のvariantとの
  距離だけを見るわけではない）。これは**LD blockではなく**、**独立に確立されたQTL区間
  でもない**。
- signalの**lead variant**は、本リポジトリ自身の決定論的tie-break規則（後述）が最初に
  選ぶvariantに過ぎない。**causal variant（原因変異）であるとは主張しない**し、同じ
  signal内の他のvariantがそれの単なるproxyであるとも主張しない。
- `priority_tier`/`priority_reasons`は**downstream validation priority**（次に確認
  すべき優先順位）を表す——既に計算済みで説明可能な量（そのデータセット自身のBonferroni/
  BH有意フラグ）のみから構築される。これは**生物学的重要度ランキングでも**、**true
  positiveである確率でも**、**実験的に検証済みの育種マーカーでもない**。
- `dataset_id`/`reference`/`trait`は全出力行に保持される。signalが複数のchromosomeや
  複数のdatasetにまたがることはなく、Miyagi/Shumariの座標は`diagnostics`/`batch`と
  全く同様に、結合・比較・共同クラスタリングされることはない。

## `--clustering-distance`にdefaultが無い理由

本リポジトリ内には、科学的に正当化できるクラスタリングwindowのdefault値が存在しない。
既存の`config/*_regions.toml`のwindow
（[post-hoc visualization regionについて](results_water_permeability.md#post-hoc-visualization-regionについて)参照）は
Manhattan plotを目視して人間が選んだpost-hocな可視化windowであり、LDやQTL区間の推定値
ではない。また本リポジトリには個体別遺伝型が無いため、LDベースのwindowを導出すること
自体ができない。したがって`--clustering-distance`は`candidates`および（opt-inされた
場合の）`batch`の**両方で必須**であり、本リポジトリが暗黙に値を仮定することはない。
本リポジトリのドキュメントの例で使われる値（例：`50000`）はあくまで例示であり、推奨値ではない。

## クラスタリング規則

1データセットの有意variant集合を、chromosomeごと（自然な数値順——`Chr2`は`Chr10`より
前——であり辞書式順ではない）にグループ化し、position順に並べたうえで: 現在openな
signal内の最大positionとの間隔が`--clustering-distance`を超えた時点で新しいsignalを
開始する。これは**連鎖マージ（chained merge）**である——既にクラスタ済みの近傍との
距離が基準のため、一連のvariant群は端から端まで`--clustering-distance`を超えて広がり
得る。このルールは`association_peaks.tsv`の各行の`clustering_method`列にそのまま
記録され、本節を参照しなくてもファイル単体で自己記述的になっている。

## lead variantとtie-break

signalのlead variantは以下の順で決定される: (1) primaryの`pval`が最小、(2) 同値なら
`|beta|`（effect sizeの絶対値。schema v1が全行についてfiniteな実測値であることを
保証している）が最大、(3) さらに同値ならpositionが最小、(4) 完全に同値な場合
（例：同一位置のmulti-allelicレコードで`pval`と`|beta|`が共に同一）は入力
`.assoc.txt`ファイル内での出現順。これは既存の
[regional top variant選定](results_water_permeability.md#regional-plots)（`select_top_variant`。同値なら
純粋にfile出現順で決める、candidate優先順位付けの主張を伴わない関数）とは意図的に
異なる——ここでのlead variantは育種担当者に提示される見出し候補であるため、
偶然のfile順ではなくeffect sizeに基づくtie-breakを採用している。

いずれの場合も**lead variant ≠ causal variant**である。

## priority_tierとpriority_reasons

`priority_tier`はBonferroni-significantな候補で`1`、Benjamini-Hochberg FDRのみで
有意な候補で`2`——`diagnostics`が既に計算した2つのboolean flagのみから決まり、追加の
重み付け・スコア式・隠れたパラメータは無い。`candidate_rank`はデータセット全体の候補集団
を`priority_tier`優先、続いてlead variant選定と同じtie-breakで並べ替えたもの。
`priority_reasons`はセミコロン区切りの完全に説明可能なリスト（例：
`bonferroni_significant;lead_variant_of_signal;member_of_multi_variant_signal`）——
生物学的重要度の確率であるかのような単一の不透明なスコアではない。

`priority_tier`/`priority_reasons`は**downstream validation priority（検証優先度）**
であり、**生物学的重要度ランキングでもcausal probabilityでもvalidated markerランキング
でもない。**

## 出力ファイル

```text
<output-dir>/
├── statistical_diagnostics.tsv
├── significant_variants.tsv
├── association_peaks.tsv     (1 signal = 1行)
├── candidate_snps.tsv        (1有意variant = 1行、genome順)
└── candidate_ranking.tsv     (1有意variant = 1行、priority順)
```

`association_peaks.tsv`の列: `schema_version`, `dataset_id`, `reference`, `trait`,
`signal_id`, `chromosome`, `start`, `end`, `n_significant_variants`, `lead_pos`,
`lead_allele1`, `lead_allele0`, `lead_pval`, `lead_pval_bonferroni`, `lead_pval_bh`,
`clustering_method`, `clustering_distance`。

`candidate_snps.tsv`の列: `schema_version`, `dataset_id`, `reference`, `trait`,
`signal_id`, `chr`, `pos`, `allele1`, `allele0`, `af`, `beta`, `pval`,
`pval_bonferroni`, `pval_bh`, `bonferroni_significant`, `bh_significant`,
`is_lead_variant`。

`candidate_ranking.tsv`の列: `schema_version`, `dataset_id`, `reference`, `trait`,
`signal_id`, `chr`, `pos`, `allele1`, `allele0`, `candidate_rank`, `priority_tier`,
`priority_reasons`。

3ファイルとも常に生成される（データセットに有意variantが0件でもheader-onlyで生成され、
ファイル自体が省略されることはない）——`significant_variants.tsv`の既存の規約と同じ。

## `batch`のopt-inスキーマ

`run_batch(..., clustering_distance=None)`（既定）は、本リポジトリが従来から生成して
きたものと全く同じ25ファイルツリー・`batch_summary.tsv` `schema_version=1`を生成する。
`clustering_distance`を指定すると`batch_summary.tsv`は`schema_version=2`となり、
`clustering_distance`、`n_signals`、`n_candidates`、`association_peaks_path`、
`candidate_snps_path`、`candidate_ranking_path`列が追加される——いずれもデータセット
ごとに独立して計算・報告され、6データセット共通のranking集団として扱われることはない。

## このセクションで明示的にscope外のもの

参照ゲノム別の配列資産・座標契約、フランキング配列・周辺variant抽出、ARMSマーカー候補・
プライマー設計は、別の既にトラッキング済みのfollow-up issueである
（[関連リポジトリ](../README.md#関連リポジトリ)およびこのリポジトリのissue trackerを参照）——
**このセクションではいずれも実装していない。** この節の出力の上に構築される
顧客向けレポート生成は実装済みであり、
[顧客向けレポートと監査パッケージ](report.md)を参照。

## 実装上の不変条件（開発者向け）

- `analysis/candidates.py`は、`significant_variants.tsv`と同じ「既にload済みの有意variant集合」を
  インメモリで受け取るpure関数のみで構成する。raw `.assoc.txt`の再読込・再検証は行わない
  （validationとloadは呼び出し側の`candidates`/`batch`が1回だけ行う）。
- `clustering_distance`は関数・CLIのどちらにもdefault値を持たせない。`batch`で未指定の場合は
  候補抽出自体をskipし、既存の25ファイル出力と`batch_summary.tsv`の`schema_version=1`を変えない。
- 6データセット・Miyagi/Shumariを跨いだ候補の統合や共通rankingを追加しない。
