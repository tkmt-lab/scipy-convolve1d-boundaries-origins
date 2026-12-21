# 保存した測定から七表を再生成する

このディレクトリを丸ごとコピーし、コピーの中で次を実行する。Python 3 の標準ライブラリだけを使う。二つの空の出力先を作り、通常起動と最適化起動で表と数値例を比較する。

```sh
set -eu
mkdir run1 run2
python3 -B rebuild.py --out run1
python3 -B check.py --out run1
python3 -B examples.py > examples1.txt
python3 -OB rebuild.py --out run2
python3 -OB check.py --out run2
python3 -OB examples.py > examples2.txt
diff -r run1 run2
cmp examples1.txt examples2.txt
```

七つの TSV は UTF-8、タブ区切り、LF 終端。各出力先に、その場で計算した七表の指紋 `outputs.sha256` もできる。`check.py` は出力先の全項目と目録、列、キー、値域を調べ、同梱の観測・入力式から再計算した各値と照合する。終了値は正常で 0、検査に失敗したときは 1。本文も確かめる場合は `check.py` の同じ引数に `--paper` と Markdown ファイル名を加える。本文の指標表の形式と意味は下表の第一行を参照。

|出力|キー|比較する量|
|---|---|---|
|metrics.tsv|key|本文の指標ごとの整数。本文側には指標の名前、値、単位を載せる|
|mode-pairs.tsv|mode_a, mode_b|各境界対の全長出力が等しい入力数と異なる入力数|
|origin-by-mode.tsv|mode|各境界での合法原点対の識別と予定座標の延べ数|
|alias.tsv|id|核の各タップの差、周期剰余ごとの和、既知信号の各座標での厳密な応答差|
|periodic.tsv|key|周期族の入力数、経路別の座標数、定義和との差や丸めを生じた座標数|
|witnesses.tsv|version, case, i|核の向きと閾値ごとの定義和、選択後の厳密和、保存返値と差|
|fixed-coordinates.tsv|target_version, case_id, i, j|採用セルと丸め診断のベクトル・行列成分、各測定で保存された値|

整数、既約分数、binary64 の比較方法、各列の単位、分母および境界例は [七表の読み方](GUIDE.md) に記した。有限族の信号・核ラベルの展開、予定が空の呼出し、各座標の符号付き零の扱いは [有限族の資料](finite.md) を参照。今回の再生成では SciPy の新規呼出しは 0 件で、観測の欄には各版の保存値を使う。
