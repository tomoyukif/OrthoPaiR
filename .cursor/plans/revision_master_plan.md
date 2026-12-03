# OrthoPaiR リビジョン計画（正本）

**作成日:** 2026-12-03  
**ブランチ:** `revise_reorg`  
**配置:** `.cursor/plans/revision_master_plan.md`  
**ステータス:** 本ドキュメントは OrthoPaiR リビジョン作業の **正本（single source of truth）** である。

旧 `aied` 由来の計画・進捗表・プラトー数値は正本にしない。参照は `./archive/` と git ブランチ `archive/aied-20260615`（tip `ebfd144`）に限る。

---

## 0. 一文の方針

**計画を白紙にし、ベンチ基準（運用 baseline ＋主張用評価）を先に整備してから、アルゴリズム改修と評価設計をやり直す。**

改修の北極星は「D1 BUSCO で競合に負けている箇所」だけではない。OrthoPaiR が主張する能力（pseudoortholog 分離とペア効率）を測れる軸で不足を見てから直す。

---

## 1. 決定ログ（凍結済み）

| 日付 | 決定 |
|------|------|
| 2026-11-25 | 白紙やり直し。`aied` 計画は非正本。運用順序: 計画リセット → D1 baseline → 競合基準線 → 評価ルール凍結 → 改修計画 |
| 2026-11-25 | 巨大成分の本格分割は D1 baseline **前に入れない**。完走用に `max_components` 等の粗いガードのみ可（条件を注記） |
| 2026-11-25 | 当面 lazyGas 先行（火木 13–17）。OrthoPaiR は同枠で日付指定 |
| 2026-12-03 | 論文の主主張は **Q1（pseudoortholog 分離）とペア効率の両方** |
| 2026-12-03 | Q1 の主軸は **Tier C（遺伝子樹）＋ Disputed pairs** |
| 2026-12-03 | Open OrthoBench は **とりあえず Supplementary**。実測スコアを見て Main 復帰を再検討可 |
| 2026-12-03 | **YGOB を評価セットに追加**（WGD／手動キュレーションの補助。植物ではない旨を Methods に明記） |
| 2026-12-03 | OrthoBench は公式 proteome に加え、**版固定の genome＋GFF を別途取得して座標付きで OrthoPaiR を実行可能**（ID マップ必須） |
| 2026-12-03 | 新正本の置き場所は本ファイル。今日の作業は文書＋git（アルゴリズム実装なし） |

---

## 2. 主張マップ

| ID | 主張 | 主軸 | 補助 | BUSCO の位置 |
|----|------|------|------|--------------|
| **Q1** | pseudoortholog を抑えられる／ラベルできる | Tier C ＋ Disputed（`pseudoortholog_suspect` 率など） | `block_oi` / `flag_pseudo`（実装後） | **使わない**（誤誘導しやすい） |
| **Q2** | 狭義と広義を分けられる | OrthoPaiR_strict vs broad の precision 差（要ラベル／列） | SOI 的ブロック監査 | 参考程度 |
| **効率** | 同等帯でペア数が抑制される | ペア数、pairs / BUSCO_TP、runtime | PW vs reorg | 運用比較の一部 |
| **Q3** | 多種で paralog を混ぜにくい | （植物）多種一貫性・holdout；YGOB | OrthoBench fission/fusion（Supp） | recall だけ見ない |

**改修計画の書き方:** (1) 主張用プローブで見える失敗モードを主因にする。(2) 運用 baseline の劣後は、主張用軸で「回収してよい」と分かったときだけ着手する。

---

## 3. 二層評価

### 3.1 層 A — 運用 baseline（安い軸）

目的: 現行 `revise_reorg` が回るか、OF／Sonic との粗い位置、巨大成分の挙動。

| 項目 | 内容 |
|------|------|
| データ | D1: Osat × Hvul / Atha / Mpol（開発セット。Main に使わない） |
| 指標 | BUSCO＋del proxy の recall/precision、ペア数、runtime |
| 競合 | OrthoFinder・SonicParanoid2 必須。他は1回試してダメなら除外記録 |
| ガード | `max_components` 等は測定用打ち切りとして明示。1to1 backbone 分割はここでは実装しない |

層 A の数値は **改修北極星にしない**。ログと表として残す。

### 3.2 層 B — 主張用プローブ（能力に紐づく軸）

目的: Q1／効率（および将来 Q2）を測る。層 A と並行または直後に最小構成で着手する。

| プローブ | 主張 | 内容 |
|----------|------|------|
| Disputed × Tier C | Q1 | Only_OF／Only_Sonic 等に樹ラベル。高 recall 側の suspect 率 |
| ペア効率表 | 効率 | 同 recall 帯でのペア数・runtime |
| YGOB | Q3／WGD 補助 | 酵母手動キュレーション。座標付き入力で OrthoPaiR 可。植物でないことを明記 |
| OrthoBench（Supp） | Q3 補助 | 下記 §3.3。スコア後に Main 再検討 |
| 植物 holdout（H） | 論文 primary 候補 | freeze 後1回。D/V と分離 |

### 3.3 Open OrthoBench（Supp）と座標付き実行

- 公式配布は **12 proteome のみ**（Ensembl 2020-03 取得。版は Emms & Kelly 2020 Suppl. Table S3）。
- 競合比較の fair 入力は公式 proteome。
- OrthoPaiR は **同じタンパク質集合**に、版固定の genome＋GFF を紐づけて座標付き実行してよい。
- **必須:** proteome ID ↔ GFF gene/transcript の対応を version-lock。壊れると `benchmark.py` が無意味。
- Bilateria 遠距離ではシンテニー効きは限定的 → Supp 扱いと整合。実測後に Main／読み方を再検討。

### 3.4 YGOB

- Yeast Gene Order Browser 由来の手動キュレーションを **評価セットに含める**。
- 役割: WGD／シンテニー文脈の ortholog 精度の補助（植物 holdout・Tier C を置き換えない）。
- OrthoPaiR はゲノム座標ありで実行する想定。入手手順・accession・ID 規則は評価ルール凍結時に manifest へ書く。

### 3.5 D / V / H（継承）

| 分割 | 用途 | 禁止 |
|------|------|------|
| **D** | 開発・チューニング・層 A/B パイロット | Main に流用しない |
| **V** | 手法選定・図の下書き | Holdout を見ない |
| **H** | 論文 Main の最終数値 | algorithm freeze 後 **1 回のみ** |

コンテナ／ツール版固定（`versions.lock`、SIF）は継承する。

---

## 4. 残す資産／正本から外すもの

### 4.1 残す

- D/V/H 分割の考え方
- コンテナ／ツール版固定
- 「BUSCO だけでは論文主張に足りない」という評価論（[`orthology_benchmark_methods_2021_2026.md`](./orthology_benchmark_methods_2021_2026.md)）
- 巨大成分メモ（現象の説明）— [`archive/reorg_giant_component_break_before_enumeration.md`](./archive/reorg_giant_component_break_before_enumeration.md)

### 4.2 正本から外す（archive／履歴のみ）

- A–G を「実装済」とする記述
- `aied` プラトー数値を baseline とする表
- `infer_bridge`／`graph_qc`／`OrthoPaiR_strict` 前提の ablation（現行 API に無い）
- 種名・ペア別しきい値のチューニングを製品コードに持ち込むこと

---

## 5. マイルストーン

| # | 内容 | 完了条件 | 層 |
|---|------|----------|----|
| **1** | 計画正本リセット | 本ファイルが正本。旧計画は archive。`archive/aied-20260615` 存在 | 文書 |
| **2** | D1 運用 baseline | 現行 API で PW＋素の reorg 完走。runtime・巨大成分挙動・ガード条件を記録 | A |
| **3** | 競合基準線＋主張用プローブ着手 | OF＋Sonic の実測を `compare_tools.csv` 系に。Disputed×Tier C の設計／パイロット開始 | A+B |
| **4** | 評価ルール凍結 | primary/secondary、成功基準、YGOB／OrthoBench の扱いを現行コード前提で freeze | B |
| **5** | 改修計画 | **層 B を主・層 A を従**に候補を選ぶ。種名・ペア別しきい値禁止。巨大成分分割の要否はここで決める | 計画 |

**非目標（当面）:** 原稿の本書き、`aied` の機械的復活、holdout を見て閾値を触ること、D1 baseline 前の本格巨大成分分割。

---

## 6. 作業ブランチと履歴

| 参照 | 意味 |
|------|------|
| `revise_reorg` | 現行作業ブランチ（クリーンな master 系＋本計画） |
| `archive/aied-20260615` → `ebfd144` | 旧試行錯誤の保存。実装の正にしない |
| `./archive/*.md` | `aied` 時代の設計・調査メモ（非正本） |

旧 publication protocol（[`publication_grade_benchmark_protocol.md`](./publication_grade_benchmark_protocol.md)）は手順の倉庫として残すが、**endpoints／成功基準の正はマイルストーン4で本方針に合わせて書き直すまで、本書の主張マップ・二層評価を優先する**。

---

## 7. 関連パス（リポジトリ外）

| 場所 | 役割 |
|------|------|
| `orthology/paper_benchmark_20260828/` | 論文ベンチキャンペーン |
| `orthology/prior/` | D1 開発ベンチ・Tier C・旧 revision cycle |
| `orthology/tools/` | Apptainer SIF・版固定 |
| Notion: OrthoPaiR & lazyGas 方針策定 | 方針採用・日程の作業メモ |

---

*本書は 2026-12-03 時点の決定に基づく。数値はマイルストーン2–3の手順で取り直し、endpoints の細部はマイルストーン4で freeze する。*
