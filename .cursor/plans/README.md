# `.cursor/plans/` — 何がどのファイルか

**進捗・方針の正は常に [`revision_master_plan.md`](./revision_master_plan.md)。**  
作業ブランチは **`revise_reorg`**。旧 `aied` 実装の保存先は git ブランチ `archive/aied-20260615`。

---

## まずこれを読む

| 目的 | ファイル |
|------|----------|
| **リビジョン計画の正本**（白紙やり直し・二層評価・決定ログ） | [`revision_master_plan.md`](./revision_master_plan.md) |
| ベンチマーク方法論の文献調査（背景） | [`orthology_benchmark_methods_2021_2026.md`](./orthology_benchmark_methods_2021_2026.md) |
| 旧 publication 手順書（倉庫；endpoints の正は正本→マイルストーン4） | [`publication_grade_benchmark_protocol.md`](./publication_grade_benchmark_protocol.md) |

```text
revision_master_plan.md
  ├─ 主張マップ（Q1 + ペア効率；Q1 主軸 = Tier C + Disputed）
  ├─ 層 A 運用 baseline（D1 BUSCO 等）→ 改修北極星にしない
  ├─ 層 B 主張用（Tier C/Disputed, YGOB, OrthoBench=Supp）
  └─ マイルストーン 1–5 → 改修は数値・プローブ後
```

---

## `archive/` — 非正本（aied 由来の設計・調査）

詳細・経緯の参照用。索引は [`archive/README.md`](./archive/README.md)。  
A–G「済み」、aied プラトー数値、bridge／graph_qc 前提 ablation は **進捗の根拠にしない**。

---

## メンテ方針

- 計画の変更はまず [`revision_master_plan.md`](./revision_master_plan.md) の決定ログに日付を足す。
- `archive/` へは原則追記しない。必要な内容は正本へ転載する。
- 実装と文書がずれたら正本のマイルストーン表を先に直す。
