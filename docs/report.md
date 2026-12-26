# 解析結果レポートと監査パッケージ

[Issue #11](https://github.com/hoso-jpn/crop-gwas-evidence/issues/11)で追加された
`crop-gwas-analyze report`は、**新しい解析ではなくconsumer（消費者）**である。既存の
candidate-enabledな`batch`出力を、非専門家向けの短いexecutive summary・詳細な
technical report・machine-readableな監査証跡を含む自己完結的なdelivery packageへ
変換する。`.assoc.txt`ファイルの再検証、Bonferroni/BH/lambda_GCの再計算、candidateの
再クラスタリングのいずれも行わない——`batch`が既に生成したartifactを読み取り、
整合性を確認し、再パッケージするだけである。

```bash
BATCH_OUTPUT_DIR="$(mktemp -d)"
uv run crop-gwas-analyze batch --output-dir "$BATCH_OUTPUT_DIR" --clustering-distance 50000

DELIVERY_DIR="$(mktemp -d)"
uv run crop-gwas-analyze report --analysis-dir "$BATCH_OUTPUT_DIR" --output-dir "$DELIVERY_DIR"
find "$DELIVERY_DIR" -maxdepth 2 -print | sort
```

## 正式な入力契約：candidate-enabledな`batch`出力のみ

`--analysis-dir`は、`batch_summary.tsv`が`schema_version=2`である`batch`出力
（＝その`batch`実行が明示的な`--clustering-distance`を指定していたこと。
[関連シグナルの整理と候補SNP優先順位付け](candidates.md)参照）
でなければならない。`schema_version=1`（candidate未実行）の`batch`出力は、暗黙の
clustering distanceを設定して処理を続行するのではなく、「rerun batch with an
explicit --clustering-distance」という具体的な行動を示すエラーで**明示的に拒否**
される——`report`は呼び出し側に代わってパラメータを勝手に発明しない。

## 出力構成

```text
<output-dir>/
├── executive_summary.md
├── analysis_report.md
├── artifacts/
│   ├── batch_summary.tsv
│   └── <dataset_id>/   (batchがそのデータセットについて書き出した7ファイルをそのままコピー)
└── reproducibility/
    ├── input_checksums.tsv       (dataset_id, reference, trait, source_sha256)
    ├── software_versions.json    (report生成環境のみ。詳細は後述)
    └── run_manifest.json         (パラメータ、データセットごとの件数、scientific scope、
                                    配布済み全ファイルのchecksum付き一覧)
```

明示的なallowlistに載ったderived artifactのファイル名のみがコピーされる——
ディレクトリの再帰コピーではなく、raw `.assoc.txt`ファイルも**含まれない**。
`executive_summary.md`/`analysis_report.md`内のすべての参照はdelivery package
ルートからの相対パスであり、パッケージを他のマシンへコピーしても自己完結したまま
参照が壊れない。

## 何も書き出す前に行うcross-artifact整合性検証

report内容を生成する前に、`report`は`batch_summary.tsv`と各データセットの
`statistical_diagnostics.tsv`/`significant_variants.tsv`/`association_peaks.tsv`/
`candidate_snps.tsv`/`candidate_ranking.tsv`を読み込み、それらが互いに矛盾していない
ことを確認する: `n_tests`/Bonferroni・BH discovery件数/lambda_GCが`batch_summary.tsv`
とそのデータセット自身のdiagnosticsファイルの間で一致すること、`n_signals`/
`n_candidates`が対応するファイルの行数と一致すること、各ファイルの`dataset_id`/
`reference`/`trait`がその行の値と一致すること、`candidate_rank`が密な`1..n`の連番で
あること、candidateが参照する`signal_id`が`association_peaks.tsv`に実在すること。
候補0件のデータセット（header-onlyファイル、`n_candidates=0`）は正常かつ完全に検証
された状態であり、エラーではない。何らかの不整合が見つかった場合はreport生成を出力なしで
中止する——`report`は自らのsource dataと黙って矛盾するreportを生成しない。

## `software_versions.json`が主張すること・主張しないこと

`report`が消費するbatch/candidate artifact自体は、それらを生成したsoftware
versionやGit commitを記録していない。したがって`software_versions.json`は
**report自身を生成している環境のみ**（`report_generation_environment`: Python
version、platform、本パッケージおよびruntime依存関係のversion、best-effortで検出した
ローカルのGit commit）を記録し、`analysis_generation_environment`には文字列
`"unavailable_from_source_artifacts"`を設定する——report生成環境を、不明な解析生成
環境の代わりとして扱うことは決してない。

## 機密性（confidentiality）とoffline実行

delivery packageには`os.environ`、hostname（`platform.node()`は呼び出さない）、
username、絶対ファイルシステムパスのいずれも含まれない。`report`のどこにおいても
ネットワークアクセス・外部サービス・LLM呼び出しは発生しない——report本文はすべて
固定のoffline文字列テンプレートから生成される。

## 科学的な適用範囲（統計診断・候補SNP優先順位付けと同一）

`report`は、[統計診断](statistical_diagnostics.md)と
[関連シグナルの整理と候補SNP優先順位付け](candidates.md)で
既に確立した制約を、再解釈するのではなくそのまま踏襲する: これは既に公開済みの
summary statisticsに対するpost-hoc再解析である（GWAS自体は再実行していない）。
association signalは物理距離クラスタのみであり、LD blockでも独立に確立されたQTL区間
でもない。lead variantとcandidateはcausal・validated breeding markerであるとは
主張しない。`priority_tier`は生物学的重要度ランキングではなくdownstream validation
priorityである。Miyagi/Shumariの座標、または2つ以上のデータセットのcandidateが、
1つの共通rankingへ結合されることはない。

## atomic publication

`batch`と同じstaging directory → `os.replace`のtransactionパターンを使用する
（安全性チェック自体は`analysis/output_safety.py`で共有）: package全体は
`--output-dir`と同階層のstaging directoryへ構築され、全ステップが成功して初めて
publishされる。何らかの失敗（不正な`--analysis-dir`、path safety違反、
cross-artifactの不整合、途中のI/Oエラー等）はstaging directoryを削除し、
`--output-dir`は変更されない。

## 実データでのsmoke test：常にscratch directoryを使う

```bash
SMOKE_ANALYSIS_DIR="$(mktemp -d)"
MPLBACKEND=Agg uv run crop-gwas-analyze batch \
    --output-dir "$SMOKE_ANALYSIS_DIR" --clustering-distance 50000

SMOKE_DELIVERY_DIR="$(mktemp -d)"
uv run crop-gwas-analyze report \
    --analysis-dir "$SMOKE_ANALYSIS_DIR" --output-dir "$SMOKE_DELIVERY_DIR"
```

`batch`の場合と同様、上記の`50000`はこのsmoke test自身の例示parameterであり、
推奨defaultではない——本リポジトリにdefaultは存在しない。いずれの`--output-dir`も
`plots/`や`results/`へ直接向けないこと。

## 実装上の不変条件（開発者向け）

- `analysis/report_validation.py`が唯一のゲートである。全artifactを読み取り専用で
  cross-checkし終えるまで、`analysis/report_content.py`（ファイルI/Oを持たないpure関数）を
  呼ばない。
- `batch_summary.tsv`が`schema_version=1`の入力は`ReportRequiresCandidateEnabledBatchError`で
  明示的に拒否する。暗黙のclustering distanceを補わない。
- delivery packageへのコピーは明示allowlist上のderived artifactsのみ。raw `.assoc.txt`の
  コピーやディレクトリ丸ごとのコピーをしない。
- 生成物に生成時刻を含めない（同じ入力から常に同一内容を再現する）。hostname
  （`platform.node()`）、`os.environ`のdump、絶対パスも含めない。
- `--record-provenance`付きで生成したbundleは`provenance.py`で検証し、元の解析環境を引き継ぐ。
  来歴の無い旧bundleでは`analysis_generation_environment`を
  `"unavailable_from_source_artifacts"`とし、report生成環境を解析環境として記録しない。
  来歴の検証を必須にする場合は`report --require-provenance`を使う（[解析生成時の来歴](analysis_provenance.md)）。
- output-dirの安全性チェックは`analysis/output_safety.py`を`batch`と共有する。
