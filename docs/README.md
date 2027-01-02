# ドキュメント目次

## 基本の解析経路（公開Dryad summary statistics）

| 文書 | 内容 |
|---|---|
| [使い方](usage.md) | クイックスタート詳細、旧コマンド名、全subcommandとオプション、legacy scripts、実データsmoke test |
| [対象データ・スコープ・入力契約](scope_and_data.md) | 対象作物、6 GWAS dataset、科学的な適用範囲と制約、manifestと入力契約の概要 |
| [GWAS summary-statistics input contract](gwas_input_contract.md) | 入力契約・schema v1検証の完全な定義（英語） |
| [統計診断](statistical_diagnostics.md) | Bonferroni、Benjamini-Hochberg FDR、lambda_GCの定義と仮定 |
| [6データセット一括解析](batch.md) | `batch`の処理単位、多重検定family、出力構成とtransaction semantics |
| [関連シグナルの整理と候補SNP優先順位付け](candidates.md) | `candidates`のクラスタリング規則、lead variant、priority、出力列 |
| [レポートと監査パッケージ](report.md) | `report`の入力契約、出力構成、整合性検証、atomic publication |
| [代表的な解析結果](results_water_permeability.md) | Miyagi water permeabilityの図・表 |

## 追加のopt-in経路

[形質選抜の証拠](trait_utility.md)をassayの遺伝型判定性能と別の軸で管理する。
遺伝型判定の`population_validated`だけで、形質選抜の有効性を検証済みとしない。

[プライマー計算確認](primer_specificity.md)は、明示した検索規則での全参照amplicon確認と
任意のPrimer3熱力学確認を行う。計算確認を実験検証状態へ自動昇格しない。

[ARMS実験結果の取り込みと検証状態](assay_review.md)で、引き渡し、返却結果のQC、
call rate・一致率、担当者レビュー、設計版と再設計履歴を管理する。
測定前・合成データの候補は検証済みパネルとして出力しない。

[参照間の候補比較](cross_reference.md)では、確認済みchainとアレル検証を使用する。
対応資産がない場合は参照内の遺伝子注釈を行い、参照間比較は未評価とする。

利用許可のある個体データは[量的形質GWAS v1](individual_gwas.md)で解析できる。
個体別実行と、以下の計算済みsummaryの再解析を別の入口として区別する。
その計算は、事前に固定した基準で[外部エンジンと突き合わせ](engine_comparison.md)られる。
合成データでのみ実施済みで、実コホートでは未実施。

外部で計算済みのGWAS結果は[外部summary statistics入力 v1](external_summary.md)で扱う。
列名・アレル方向・単位・検定familyを明示し、既存Dryad契約とは別の入口を使う。

[ARMS計算候補の設計](arms_design.md)は検証済みの候補周辺配列から行う。
計算候補、実験検証済みマーカー、育種集団で検証済みのパネルを区別する。

[候補周辺配列・近傍変異の抽出](candidate_context.md)は、検証済みreference bundleを使い、
summaryとcohort VCFの情報源を分けて出力する。

参照配列を使う後続処理の入口は[参照ゲノム資産の契約 v1](reference_bundle.md)を参照。
成果物を残す解析には[解析生成時の来歴](analysis_provenance.md)の
`--record-provenance`／`--require-provenance`を使用する。
Miyagi／Shumari／Longxiaodou 4の実FASTA・注釈の取得済み／検証済みを意味しない。

## このリポジトリでできること

現在実装済みの主な機能は以下の通り。

- manifestベースの入力契約とschema検証（`crop-gwas-validate`）
- Manhattan plot / QQ plot
- 任意領域のregional plot、region設定に基づくtop variant抽出
- Bonferroni補正（family-wise error rate, FWER）
- Benjamini-Hochberg FDR補正（false discovery rate）
- 遺伝的インフレ係数 lambda_GC（診断統計量）
- 6 GWAS datasetのbatch一括解析
- 物理距離（physical-distance）に基づく関連シグナルの整理
- lead variantの決定論的選定
- downstream validation priority（候補SNPの検証優先順位付け）
- 解析結果のMarkdownレポート（executive summary / technical report）の生成
- 再現性・監査用成果物（checksum、machine-readable manifest）の生成

追加のopt-in経路（入力契約・適用範囲は上記の各リンクを参照）：

- 参照ゲノム別の配列資産・座標契約の整備
- 関連SNP周辺のフランキング配列抽出
- ARMSマーカー候補・プライマー設計
- 外部summary statisticsの正規化・QC・補正・候補抽出
- 外部から提供されたindividual-level genotype/phenotypeによる量的形質GWAS（null-REML共分散近似）

外部chainによる候補点の座標対応と参照内注釈は実装済み。
実験結果の受付と検証状態管理も実装済み。chainの自動生成、LD解析、fine-mapping、
実際のwet-lab検証は含まれない。
