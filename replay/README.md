# 有限信号の畳み込みを再現する

[技術メモ](PAPER.md)では、信号の端で使う延長規則と核の原点を定め、定義式で求めた値を SciPy の保存返値と同じ座標で比べる。五つの境界を比べるには [有限族の証明](proofs/FINITE.md)、わずかに非対称な核でどの係数が選ばれるかを調べるには [座標別の例](tables/witnesses.tsv) を参照されたい。

## 保存記録から七表を再生成する

Python 3.12 の標準ライブラリを使う。この README のあるディレクトリで、`regenerated` がまだ存在しない状態から実行する。入力データは同梱している。

```sh
set -eu
mkdir regenerated
python3 -B tables/rebuild.py --out regenerated
python3 -B tables/check.py --out regenerated --paper PAPER.md
```

最後のコマンドが終了値 0 を返せば、再生成した表の構造・値と指紋に加え、技術メモの15指標の値と単位も照合できている。別々の出力先で二度生成し、例題の出力も比較する手順は [表の README](tables/README.md) にある。再生に使った版と入力の範囲は [検証段階の付録](stages/VERIFICATION.md) で確認できる。

| 調べたいこと | 対応する表 |
|---|---|
| 技術メモの15指標 | [集計値](tables/metrics.tsv) |
| 二つの境界で全長出力が一致する入力数 | [境界の対](tables/mode-pairs.tsv) |
| 異なる原点を識別できる対と観測座標数 | [境界別の原点](tables/origin-by-mode.tsv) |
| 核の係数差が周期上で打ち消される条件 | [剰余ごとの和](tables/alias.tsv) |
| 係数選択と丸めが符号に及ぼす影響 | [周期入力の集計](tables/periodic.tsv) |
| 厳密和・係数選択後の和・保存返値 | [座標別の例](tables/witnesses.tsv) |
| 版と入力を固定した回帰検査の対象座標 | [固定セル](tables/fixed-coordinates.tsv) |

個々の式を使える仮定と境界例は [証明の案内](proofs/LIMITS.md)、数学と実装の原典は [参考文献](sources/REFERENCES.md) にまとめた。
