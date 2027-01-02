# CLAUDE.md

crop-gwas-evidence: 二倍体作物GWASの証拠整理リポジトリ。中心は公開GWAS summary statistics
（Chien et al. 2025 / Dryad）の検証・再解析・可視化・候補整理・レポート生成で、opt-in経路として
参照ゲノム資産、候補周辺配列、ARMS assay設計・実験結果レビュー、プライマー計算確認
（`primer_specificity`）、許可済み個体データによる量的形質GWAS（`individual_gwas`）を持つ。
背景・データ出典・コマンドの正は docs/README.md（文書の目次）、docs/usage.md（全コマンド・オプション）、
docs/scope_and_data.md（対象データ・適用範囲）、docs/gwas_input_contract.md（入力契約）。
ここにはコードから自明でない規則・禁止事項・不変条件と、CIと同じ確認コマンドのみ置く。

## 環境（uv のみ）

- Python 3.12 固定（姉妹リポジトリとそろえる）。`requires-python = ">=3.12,<3.13"` なので3.11以前・3.13以降は依存解決自体が失敗する。
- 依存は uv.lock が正。環境構築は `uv sync --locked` のみ。
- `pip install` / `python -m venv` / `pytest` は使わない。テストは標準 unittest。
- 依存を変えるときは pyproject.toml と `uv lock` をセットで更新し、lockfile差分も必ずcommitする。

## 変更後に必ず実行する（CIと同一）

```bash
uv run ruff check src tests scripts
uv run ruff format --check src tests scripts
uv run mypy src
MPLBACKEND=Agg uv run python -m unittest discover -s tests -v
uv sync --locked --extra thermodynamics
uv run --extra thermodynamics python -m unittest tests.test_primer_specificity -v
git diff --check
```

- ruff の対象は `src tests scripts` の3つ。mypy は `src` のみ（strict）。`ruff format --check` を省略しない。
- matplotlib はヘッドレス実行のため `MPLBACKEND=Agg` を付ける。`src/crop_gwas_evidence/analysis/plotting.py`
  は意図的に `matplotlib.use()` を呼ばないので、この環境変数の指定を省略しない。
- `--extra thermodynamics` の2行は任意依存Primer3の熱力学計算の確認で、CIの
  `Locked optional Primer3 calculations` ステップと同じ。省略しない。
- テストは tests/fixtures/ の合成データのみを読む。data/raw/ が無くても全テストが通る設計。
  テストが raw データを要求し始めたら設計が壊れている。

## パッケージ構造の責務分離

- `src/crop_gwas_evidence/`（manifest / schema / validate / loader）: Dryad入力契約の
  検証層。`loader.py` はストリーミング専用で DataFrame を返さない。
- `src/crop_gwas_evidence/analysis/`: 検証済みデータに対する解析・プロット層。
  `analysis/loader.py` は検証成功後にのみ呼ばれる別のDataFrame loader。この2層分離は
  「validation後に1データセットずつ解析する」設計方針の基盤なので統合しない。呼び出し側も
  複数DataFrameを同時に保持しない（loader自体は複数回呼べるため、保証ではなく方針）。
- `scripts/01`-`04`: `analysis/` の薄いbackward-compatibleラッパー。tracked な
  `plots/`/`results/water_permeability/` の既存ファイル名・配置を再現する経路。
- `scripts/external_engines/`: 個体別GWASを照合する外部ツール（FaST-LMM、GEMMA）の実行スクリプト。
  `crop_gwas_evidence`をimportしない。import、自作kinshipの受け渡し、依存への追加をすると照合が
  独立でなくなる。`config/engine_comparison_criteria.json`は実データの結果に合わせて変えない。
  詳細は docs/engine_comparison.md。
- `crop-gwas-analyze` の `all`/`regions` は単一 `--output-dir` へまとめて書き出す bundle
  コマンドで、tracked成果物の再現コマンドではない（docs/usage.md）。実データで動作確認する
  ときは常に一時 output directory（`mktemp -d` 等）へ出力し、`plots/`/`results/` を直接指定しない。
- `batch`: 1データセットにつき validation 1回・DataFrame load 1回のみ。同じDataFrameから
  Manhattan/QQ/diagnosticsを作る（`analysis/pipeline.py`の`compute_diagnostics_result`）。
  6件のDataFrameやadjusted p-value配列を同時保持しない。staging → 一括publishで、途中失敗時は
  `--output-dir`を変更しない。詳細は docs/batch.md。
- `candidates`（`analysis/candidates.py`）: 読み込み済みの有意variant集合を消費するpure関数のみ。
  `clustering_distance`にdefault値を持たせない。`batch --clustering-distance`未指定時の
  25ファイル出力・`schema_version=1`を変えない。詳細と不変条件は docs/candidates.md。
- `report`（`analysis/report.py`）: `batch`成果物のconsumerで、GWAS・候補rankingを再計算しない。
  `report_validation.py`が唯一のゲート、`report_content.py`はI/Oなしのpure関数。
  report環境を解析環境と偽らない。生成時刻・hostname・`os.environ`・絶対パスを出力に含めない。
  詳細と不変条件は docs/report.md、来歴は docs/analysis_provenance.md。

## データ

- raw Dryad データ（data/raw/**, *.assoc.txt）は絶対にcommitしない。`git add -f` も禁止。
- .gitignore に `!tests/fixtures/*.assoc.txt` の例外があるため、raw ファイルを tests/fixtures/ に
  置くと除外が効かず追跡されてしまう。fixture は小さい合成データのみ。
- 6データセットを同時にメモリへ保持しない。解析は常に1データセットずつ処理する。
  複数データセット対応を求められても、ループ内で DataFrame を溜め込まない。
- tracked な plots/*.png と results/water_permeability/top_variants_by_region.tsv を
  不用意に上書きしない。再生成する場合は legacy wrapper を使い、実行前後で `git status`/
  `git diff` を確認してから commitする。
- results/water_permeability/top_snps.tsv の生成規則は未検証。これを生成したコードは
  git履歴上に存在しない。推測でこのファイルを変更・再生成しない。

## 統計・用語（表現の精度に注意する）

- `pval` は likelihood ratio test (LRT) p-value。`p_wald` / `p_score` も検証対象だが primary ではない。
- `1e-5`（`--threshold`）は legacy visualization threshold。Bonferroni補正や genome-wide
  significance と表現しない。`--threshold`は`crop-gwas-analyze diagnostics`の
  `--alpha`/`--fdr-level`とは無関係で、`diagnostics`が既存subcommandの挙動を変えることはない。
- multiple-testing familyは「1 dataset_id × manifest.pvalue_columns.primary × その
  ファイルでschema v1 validationを通過した全variant」に固定。6ファイル・Miyagi/Shumari・
  3形質・post-hoc regionを混ぜない。`m`はmanifestの`row_count`を無条件に使わず、実際に
  loadしたp-value数と一致することを確認する。
- BH-adjusted p-value(`pval_bh`)をStorey q-valueと呼ばない。BHの保証は独立検定または
  PRDS(positive regression dependency on a subset)下でのみ成立し、LDで相関するSNPに
  対して任意の依存構造での保証があるとは表現しない。
- λGCは診断値のみ。test statisticやp-valueをλGCで再補正しない。λGC単独で population
  stratification/kinship/batch effect/polygenicityの原因を断定しない。df=1の根拠は
  Dryad metadata・GEMMA univariate LMMのモデル記述であり、論文本文Methodsは未確認
  （docs/statistical_diagnostics.md参照）。
- `batch`は6データセットそれぞれを独立したfamilyとして扱う。合計8,187,994行という数字は
  処理件数の合計であり、6データセットを1つの補正対象（共通family）として扱った結果では
  ない。MiyagiとShumariの座標を比較・結合しない。
- config/water_permeability_regions.toml の窓は Manhattan plot を目視して事後に選んだ
  post-hoc visualization window。独立に定義されたQTL区間やLD blockであると断定しない。
- 既存Dryad経路は公開 summary statistics を可視化・再解析するだけで GWAS を再実行しない。
  "re-ran the GWAS" ではなく "re-analyzed / visualized published summary statistics" と書く。
- `individual_gwas` は許可済み個体データを必要とする別入口。量的形質のnull-REML共分散近似を
  明示し、GEMMA/EMMAX本体・実コホート検証済みとは記載しない。二値形質は`binary_method`明示時のみの
  実験的なPQLロジスティックGLMMスコア検定で、GMMAT/SAIGE本体とは記載しない。系統平均・BLUE
  （`line_mean`）は`[phenotype_summary]`必須の量的形質のみで、二値形質との併用は拒否する。
  `docs/individual_gwas.md`参照。
- Miyagi / Shumari / Longxiaodou 4（姉妹repo crop-variant-pipeline）は互換性のない3つの座標系。
  liftover なしで座標を比較・アノテーションしない。
- liftover・LD解析・kinship補正・genomic-selection学習に必要なデータ・処理を、
  このリポジトリが現在持つsummary statisticsだけで行えるものと混同しない。

## Git / GitHub 操作

- 1 Issue = 1 branch = 1 PR。作業前後に `git status` を確認する。
- stage は明示したpathだけを使う（例: `git add -- README.md`）。
  `git add .` / `git add -A` / `git add --all` は禁止。
- push、Issue/PR の作成・更新・close、merge、force系操作（force push, reset --hard,
  branch削除等）は、明示的なユーザー指示・承認がある場合のみ行う。

## Claude Code設定の限界

- `.claude/settings.json` の `permissions` は完全なセキュリティ境界ではない。
  Read deny はビルトインのファイル読み取りツールと、認識可能な一部のBashコマンド形にのみ
  best-effortで適用され、Python/Node等の任意サブプロセス経由の読み取りは防げない。
